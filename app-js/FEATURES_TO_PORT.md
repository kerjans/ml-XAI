# WISP — Complete Feature Inventory (port specification)

This is the reference list of **everything the current Python + JS hybrid does**, written so
the JavaScript port can be implemented and checked against it without re-reading the Python.

Scope: the `WISP/` package, the `standardizer/` package, and the Tornado web app in
`WISP/app/`. Source file and function names are given for each item so behaviour can be
verified against the original.

Status markers used throughout:

- **[core]** — on the critical path; the app is meaningless without it.
- **[full]** — exists in the Python library but is *disabled* in the deployed web app.
- **[edge]** — behaviour that only shows up on unusual input, but is specified here because
  the port will hit it.

---

## 1. Pipeline overview

`WISP.WISP.WISP(working_dir, input_dir, ID_Column_Name, Smiles_Column_Name, Target_Column_Name,
model_available=None, use_GNN=True, fast_run=False, skip_aa=False)` — [WISP/WISP.py](WISP/WISP.py)

The deployed web app always calls it with `use_GNN=False, fast_run=True`, and `skip_aa` taken
from a checkbox ([WISP/app/app.py](WISP/app/app.py), `JobSubmissionHandler`).

Ordered stages:

1. Load CSV → rename ID column to `ID`
2. Detect task type (classification vs regression)
3. Standardize SMILES → `smiles_std`
4. Filter duplicates
5. Write `data.smi` (TSV: `smiles_std`, `ID`, target — no header)
6. Train or load a model
7. Compute atom attributions (+ optionally SHAP and RDKit attributions)
8. Render per-molecule heatmaps
9. Build the matched-molecular-pair (MMP) database
10. Predict on both members of every MMP
11. Resolve variable/constant atom indices per pair
12. Compute Δ-metrics, r², sign accuracy; render plots; split by train/test
13. Write result CSVs

---

## 2. Input handling

### 2.1 File formats [core]

`GuessColumnsHandler` / `JobSubmissionHandler` in [WISP/app/app.py](WISP/app/app.py).

- **CSV**, with delimiter sniffing in this order: `,` → `\t` → `;` (`resilient_read_csv`).
- **SDF**, detected by a line equal to `$$$` or `$$$$` (`_is_sdf_file`). Parsed with
  `PandasTools.LoadSDF`; SMILES derived from the parsed mol; rows that fail to parse are
  dropped; the `ROMol` column is discarded.
- Upload by drag-and-drop **or** file picker; read as UTF-8 text client-side
  ([WISP/app/ui.js](WISP/app/ui.js), `drop` / `fileSub`).

### 2.2 Column inference [core]

- `all_columns` — every column.
- `all_smiles_columns` — columns where ≥1 of 10 sampled values (`random_state=123`) parses as
  a mol with ≥1 atom (`_sniff_smiles_columns`).
- `all_float_columns` — columns where ≥1 of 10 sampled values casts to float
  (`_sniff_float_columns`).
- `smiles_col` default — last column whose **name** contains `smi` (case-insensitive).
- `target_col` default — last column with an int/float dtype.
- Job name is prefilled from the uploaded filename minus its extension (ui.js).

The three dropdowns (ID / SMILES / target) are populated from these lists; the ID list gets a
blank first entry and ID is optional.

### 2.3 Dataset size cap [core]

If the submitted frame exceeds **5000 rows**: drop rows whose SMILES won't parse, then sample
5000 with `random_state=123`.

### 2.4 Row identity

The web app discards the user's chosen ID column and assigns `ID = str(row_index)`, keeping
only `smiles`, `target`, `ID`. (The library path honours `ID_Column_Name`.)

---

## 3. Task-type detection [core]

`detect_binary_classification` — `data[target].nunique(dropna=False) == 2` → `classification`,
otherwise `regression`. NaN counts as a distinct value.

This single flag changes: which models are tried, the metrics reported, the heatmap colour
scale, and which plots are produced.

---

## 4. Standardization [core]

`standardizer/mol_standardizer.py`, class `Standardizer`. WISP constructs it with
`max_num_atoms=1000, max_num_tautomers=10, include_stereoinfo=False,
keep_largest_fragment=True, canonicalize_tautomers=True, normalize=True, sanitize_mol=True`.

Per SMILES, in order (`calculate_single` → `_my_standardizer`):

1. Parse; `None` → `SmilesParseException`, result `None`.
2. Reject if `GetNumAtoms() >= max_num_atoms` → `TooManyAtomsException`. **[edge]**
3. `rdMolStandardize.ChargeParent` (largest fragment + neutralize).
4. Isotope parent — `SetIsotope(0)` on every atom.
5. `RemoveStereochemistry` (because `include_stereoinfo=False`).
6. Canonical tautomer — `TautomerEnumerator` with `SetMaxTautomers(10)` and
   `SetRemoveSp3Stereo(False)`.
7. `SanitizeMol` → `RemoveHs` → `MetalDisconnector.Disconnect` → `ChargeParent` again →
   `Normalizer.normalize` → `Reionizer.reionize` → `AssignStereochemistry(force, cleanIt)`.
8. `MolToSmiles` → re-parse → `MolToSmiles` again (round-trip validation).

Failures return `(None, exception)` — i.e. a `None` in the `smiles_std` column. **[edge]**

### 4.1 Duplicate filtering [core]

`filter_duplicates(df, 'smiles_std', target)`:

- Rows with a unique `smiles_std` pass through untouched.
- Duplicate groups where **all** target values agree → keep the first row.
- Duplicate groups with **conflicting** targets → **drop every row in the group.**

---

## 5. Featurization [core]

All in [WISP/ml_helper.py](WISP/ml_helper.py). Every featurizer parses with `sanitize=False`
then calls `SanitizeMol` explicitly — the comment says this is "to keep the explicit
hydrogens". Unparseable input yields `None`, which is filtered downstream.

| Name in code | Definition | Width |
|---|---|---|
| `Morgan_Fingerprint 2048Bit 2rad` | `GetMorganGenerator(radius=2, fpSize=2048)` | 2048 |
| `MACCS_Fingerprint` | `AllChem.GetMACCSKeysFingerprint` | 167 |
| `RDK_Fingerprint` | `AllChem.RDKFingerprint(mol, maxPath=7)` | 2048 |
| `mordred` | **misnomer** — RDKit `MoleculeDescriptors.MolecularDescriptorCalculator` over all of `Chem.Descriptors.descList` | ~210 |

Notes:

- Fingerprints are stored as `np.array(list(bitstring))` — i.e. arrays of the **characters**
  `'0'`/`'1'`, not numbers. `get_features` then stacks them; `StandardScaler` coerces.
- `mordred` descriptors: non-finite values are replaced with `0` (`_clear_non_finite_values`).
- `get_descriptor_names()` returns `sorted(descList names)` and is what labels the
  feature-importance plot.

---

## 6. Model training

### 6.1 Train/test split [core]

`split_data` — `test = data.sample(n=round(len(data)/5), random_state=6)`; `train` = the rest.
A fixed-seed 80/20 split, *not* stratified.

### 6.2 Candidate models

**Regression, full** (`features_and_reg_model_types`): `MLPRegressor`, `BayesianRidge`,
`Lasso`, `GradientBoostingRegressor`, `LinearRegression`, `RandomForestRegressor`, `SVR`,
`GaussianProcessRegressor(kernel=Matern())` — over features Morgan, RDK, MACCS. **[full]**

**Regression, `fast_run`** (what the web app uses): features `['RDK_Fingerprint', 'mordred']`,
models `[HistGradientBoostingRegressor]`. **[core]**

**Classification, full**: `MLPClassifier`, `GradientBoostingClassifier`,
`RandomForestClassifier`, `SVC`, `GaussianProcessClassifier`. **[full]**

**Classification, actual behaviour** — `get_and_train_class_model` **ignores the candidate
list entirely** and always trains `Pipeline([StandardScaler, ProbabilisticRandomForest(random_state=42)])`
on Morgan 2048/r2. The regression search machinery is not used for classification at all. **[core]**

`ProbabilisticRandomForest` wraps `RandomForestClassifier` so that `.predict()` returns
`predict_proba()[:, 1]` (the positive-class probability) and `.predict_classes()` returns hard
labels. This matters: every downstream attribution treats the model output as continuous.

### 6.3 Hyperparameter search [full for regression]

`hp_search_helper`:

- `HalvingRandomSearchCV` over `Pipeline([StandardScaler, model])`,
  `cv=KFold(5, shuffle=True, random_state=42)`, `random_state=42`, `refit=True`.
- Scoring: `f1` for classifiers, `r2` for regressors.
- A per-model `PARAM_GRID` is hard-coded in the function (see source for exact grids).
- Then a **second, manual** 5-fold loop refits `best_estimator_` on each fold and averages
  four metrics.

Reported metrics per (model × feature):

- `r2` — squared Pearson correlation, `np.corrcoef(y, ŷ)[0,1]**2`
- `R2` — `1 − RMSE_z² / RMSE_n²` (residual vs. variance-around-mean)
- `MAE`, `RMSE`

### 6.4 Model selection [core]

`get_best_reg_model` picks the row with **minimum MAE**. The full results table is written to
`Grid-Search.csv` with columns `Feature, Model_Type, Model, r2, R2, MAE, RMSE`.

### 6.5 Final fit and evaluation [core]

- Regression (`train_and_evaluate_reg_model`): refit on the whole training set, predict the
  test set, report `r2, R2, MAE, RMSE, max_error, MSE`, write a parity plot
  `20-80-split-true-pred.png` with the r² in the legend, pickle to `model.pkl`.
- Classification: threshold probabilities at `0.5`; report accuracy, weighted precision,
  weighted recall, weighted F1, confusion matrix; write the confusion matrix to
  `20-80-split-true-pred.png` (**same filename** as the regression parity plot); pickle to
  `model.pkl`.

### 6.6 Graph neural network [full]

[WISP/chemprop.py](WISP/chemprop.py) — `SklChemprop`, a Chemprop 2.2 D-MPNN wrapper
(`BondMessagePassing` + `MeanAggregation` + `RegressionFFN`, target standardization with
unscale transform, batch norm, MAE metric, 50 epochs, CPU, `deterministic=True`, seed 6,
`ModelCheckpoint` on `val_loss`). `train_GNN` runs 5-fold CV then refits on everything.
Regression only. **Disabled in the web app (`use_GNN=False`).**

### 6.7 Feature importance [core]

Only models trained on the descriptor (`mordred`) block can be interpreted this way.

- Regression — `_save_feature_importance_plot`: among grid-search rows whose feature contains
  `mordred`, take `sort_values("R2").iloc[0]`, run
  `permutation_importance(n_repeats=10, random_state=0)`.
- Classification — `_train_interp_model_and_save_plot`: train a *separate*
  `Pipeline([StandardScaler, HistGradientBoostingClassifier(random_state=42)])` on `mordred`
  purely for interpretation, then permutation importance.

Both print the top 10 and write a **seaborn violin plot of the top-10 importance
distributions** to `feature_imp.svg`.

---

## 7. Attribution methods

Three methods, each producing one float per atom, each normalized the same way.

### 7.1 Normalization [core]

`normalize_atom_attributions` — concatenate every molecule's attribution array, take
`np.nanstd` of the whole dataset, divide every value by it. A single global scalar, so the
colour scale is comparable across molecules.

### 7.2 Atom attributions (mutation-based) — the primary method [core]

[WISP/atom_attributor_vec.py](WISP/atom_attributor_vec.py), `attribute_atoms`.

- `ORGANIC_ATOM_SYMBOLS = ['H','B','C','N','O','F','Si','P','S','Cl','Br','I']` (12).
- For every atom index, for every symbol ≠ the atom's current symbol: copy to `RWMol`,
  `SetAtomicNum`, `SanitizeMol`, emit `MolToSmiles(isomericSmiles=True)`. Mutations that fail
  sanitization are skipped (yielded as `''` and filtered).
- Batch-predict the originals **and** all mutants in one pass.
- `attribution[atom] = mean(y_original − y_mutant)` over that atom's valid mutants.
- Processed in chunks of 256 molecules.
- `skip_aa=True` short-circuits this to a zero vector per molecule.

Cost model: ≈ `n_atoms × 11` predictions per molecule. This dominates runtime.

Column: `Atom Attributions`, plot colour `#10384f`.

### 7.3 SHAP attributions [full]

[WISP/SHAP_MORGAN_attributor.py](WISP/SHAP_MORGAN_attributor.py). Runs only when
**not** `fast_run`, the task is **regression**, and `"Morgan"` appears in the feature
function's source (`inspect.getsource`).

- Explainer chosen by model class (`pick_shap_explainer`): `TreeExplainer` for
  `GradientBoostingRegressor`/`RandomForestRegressor`; `KernelExplainer` for
  `MLPRegressor`/`SVR`/`GaussianProcessRegressor`; `LinearExplainer` for
  `BayesianRidge`/`Lasso`/`LinearRegression`.
- SHAP values are computed on **scaler-transformed** features.
- `weights_morgan` maps per-bit SHAP values onto atoms using the Morgan **bit-info map**
  (`AdditionalOutput().CollectBitInfoMap()`): for each `(atom, radius)` that set a bit,
  radius 0 → the central atom; radius 1 → central + immediate neighbours; radius 2 → central +
  neighbours + second-shell neighbours (excluding the central atom). Contributions accumulate.

Column: `SHAP Attributions`, colour `#9C0D38`.

### 7.4 RDKit attributions (fingerprint-ablation) [full]

[WISP/RDKit_attributor.py](WISP/RDKit_attributor.py). Runs only when **not** `fast_run`.
Uses `SimilarityMaps.GetAtomicWeightsForModel`, i.e. per atom: recompute the fingerprint with
that atom's contribution removed and take `pred(full) − pred(ablated)`.

- Morgan feature → `SimilarityMaps.GetMorganFingerprint`
- RDK feature → `SimilarityMaps.GetRDKFingerprint(..., maxPath=7)`

Column: `RDKit Attributions`, colour `#758ECD`.

### 7.5 Unused / experimental attributors

Present in the tree but not wired into `WISP()`; worth knowing about before deciding scope:

- [WISP/atom_attributor.py](WISP/atom_attributor.py) — the non-vectorized version of 7.2.
- [WISP/dropout_attributor.py](WISP/dropout_attributor.py) — random atom-dropout masks.
- [WISP/path_attributor.py](WISP/path_attributor.py) — deletion along atom paths.
- [WISP/smiles_attributor.py](WISP/smiles_attributor.py) — SMILES-token-level mutations.
- [WISP/main.py](WISP/main.py) — a **SELFIES**-mutation attributor (`get_attributions_df`)
  with its own token→atom remapping; used by [WISP/example.py](WISP/example.py), not by the app.

---

## 8. Heatmaps [core]

`generate_heatmap` in [WISP/plotting_helper.py](WISP/plotting_helper.py), one PNG per
(molecule × attribution method).

- NaN attributions → 0.
- Colour scale: `vmax = 70th percentile of (per-molecule max |attribution|)` for regression;
  a fixed `vmax = 0.7` for classification. `vmin = -vmax`.
- Weights are clipped into `[vmin, vmax]`.
- Diverging colormap `#10384f` (negative) → white → `#9C0D38` (positive).
- `GetSimilarityMapFromWeightsWithScale` additionally **rescales the two endpoint colours
  per molecule** by `this_min/overall_min` and `this_max/overall_max` (clamped to `[0,1]`) and
  blends toward white. This deliberately keeps one shared colour reference frame across all
  molecules — it works around [rdkit#7937](https://github.com/rdkit/rdkit/issues/7937).
- Canvas: `MolDraw2DCairo(300, 300)`.
- Molecules with `< 2` atoms are skipped and return `None`. **[edge]**
- Outputs: `HeatMaps/<ID>_<method>.png` plus one shared horizontal colourbar
  `HeatMaps/<method>_Legend.png`.

---

## 9. Matched molecular pairs

### 9.1 Generation [core]

`create_MMP_database` in [WISP/create_MMPs.py](WISP/create_MMPs.py) shells out to the
**`mmpdb` CLI** (an external Python tool — there is no JS equivalent):

```
mmpdb fragment --num-cuts 1 data.smi -o fragments.fragdb
mmpdb index --max-variable-ratio 0.2 fragments.fragdb -o Index.csv --out csv
```

`Index.csv` is read as headerless TSV into
`smiles_1, smiles_2, ID_1, ID_2, transformation, constant`.

- `--num-cuts 1` → single-cut fragmentation only (one variable part, one constant part).
- `--max-variable-ratio 0.2` → the variable part may be at most 20% of the molecule.

### 9.2 Pair selection [core]

- `constant_atom_count = count_atoms_in_smarts(constant)`.
- Sort by `ID_1, ID_2, constant_atom_count` (count descending), then
  `drop_duplicates(['ID_1','ID_2'], keep='first')` → **one pair per molecule pair, the one with
  the largest constant part** (equivalently the smallest transformation).
- Attach `<col>_1` / `<col>_2` for every attribution column and the target, mapped by ID.

Output: `MMPs_with_attributions.csv`.

### 9.3 Predictions on pairs [core]

`add_predictions` — featurize `smiles_1` and `smiles_2`, drop rows where either featurization
is NaN, predict both → `predictions_1`, `predictions_2`.

### 9.4 Variable / constant atom indices [core]

`get_unmatched_atom_indices_fragments` in [WISP/get_indices.py](WISP/get_indices.py):

- Strip attachment-point labels `[*:n]` from the constant SMARTS, split on `.` into fragments.
- For each fragment, `GetSubstructMatches`. If there are **≥2 matches**, prefer the match with
  **exactly one bond to atoms outside the match** (the correct attachment topology); otherwise
  take the first match. **[edge]** — if no match has exactly one external bond, `best_match`
  stays `None` and `set.update(None)` raises.
- `unmatched = all atom indices − matched` → the **variable** part.
- `get_unselected_atom_indices` gives the complement → the **constant** part.
- `get_neighbors` expands an index set by one bond (used by the paper-reproduction notebook
  for locality analysis).

---

## 10. WISP metrics and plots [core]

`get_r2_and_summed_data_attributions` and friends in
[WISP/plotting_helper.py](WISP/plotting_helper.py). Per attribution method:

| Quantity | Definition |
|---|---|
| `delta_prediction` | `predictions_1 − predictions_2` |
| `sum_<attr>_N` | sum of all atom attributions of molecule N (NaN→0) |
| `delta_sum_<attr>` | whole-molecule Δ attribution |
| `delta_sum_fragment_contributions_<attr>` | Δ of attributions summed over **variable** atoms only |
| `delta_sum_const_contributions_<attr>` | Δ of attributions summed over **constant** atoms only |
| `delta_target` | `target_1 − target_2` (experimental Δ) |
| `r2_whole_mol` | `corrcoef(delta_prediction, delta_sum)²` |
| `r2_fragment` | `corrcoef(delta_prediction, delta_sum_fragment)²` |
| r² vs reference | `corrcoef(delta_target, delta_sum)²` |

**MMP accuracy** (`MMP_accuracy` in WISP.py) — binary agreement of signs:
`accuracy_score(delta_prediction > 0, column > 0)`, reported for both `delta_sum_` and
`delta_sum_fragment_contributions_`. This is the headline "does the explanation point the right
way" number.

**Train/test split of pairs** (`split_MMPs_by_set`) — a pair is in `test_set` only if **both**
molecules are in the test split, and in `train_set` only if **both** are in the train split.
Mixed pairs are silently dropped.

### 10.1 Plot inventory

Per attribution method, per split (`Training Set` / `Test Set`, appended to the filename):

| File | Meaning |
|---|---|
| `PREDvsCONTRIBUTIONSwhole<method>.png` | Δpredictions vs Δattributions (whole molecule) |
| `PREDvsCONTRIBUTIONSfragment<method>.png` | Δpredictions vs Δattributions (variable part) |
| `EXPvsCONTRIBUTIONSwhole<method>.png` | Δreference vs Δattributions (whole molecule) |
| `<method>_histogram_<header>.png` | histogram (30 bins) of Δ constant-part attributions, std in the legend |
| `20-80-split-true-pred.png` | test-set parity plot, or confusion matrix for classification |
| `feature_imp.svg` | top-10 permutation importance violin plot |

Scatter plots are drawn by `plot_2D` (r² in the legend, 300 dpi, optional unity line).

### 10.2 Output CSVs

`Attribution_Data.csv`, `MMPs_with_attributions.csv`, `Complete_Data.csv`,
`Complete_Data_Training.csv`, `Complete_Data_Test.csv`, plus `Grid-Search.csv` and `data.smi`.

### 10.3 Known failure mode **[edge]**

On small datasets the test-set MMP group can be **empty**, and `np.corrcoef` on an empty series
raises `ZeroDivisionError` inside `plot_MMP_correlations`. Reproduced here with 60 molecules
from `examples/delaney-processed.csv`. The port must guard empty / single-row groups (and
zero-variance groups, where r² is undefined) instead of crashing.

---

## 11. Web application

### 11.1 Routes [WISP/app/app.py](WISP/app/app.py)

| Route | Purpose |
|---|---|
| `/` | landing page (responsive SVG) |
| `/login` | image CAPTCHA, sets a signed `user` cookie |
| `/terms_of_use`, `/about` | static text |
| `/wisp` | the app shell (`site.html`), auth required |
| `/GuessColumnsHandler` | column inference on the uploaded text |
| `/JobSubmission` | create a job, run WISP in a process pool |
| `/JobStatus` | status + `out.log` / `err.log` |
| `/WispOverviewPage` | all `*.png` in the job dir, base64 |
| `/HeatMaps` | paginated heatmap PNGs + legend |
| `/MMPOverview` | MMP rows as JSON for the D3 chart |
| `/ModelPerfOverview` | `Grid-Search.csv` as a styled HTML table |
| `/FeatureImportance` | `feature_imp.svg` as inline SVG |
| `/static/(.*)` | static files |

Server details that **disappear** in a client-side port: CAPTCHA login and signed cookies,
`ProcessPoolExecutor(max_workers=4)`, per-job `working_dir` on disk, optional TLS with a
fallback to plain HTTP on port 80.

### 11.2 Job model [core]

- `job_id = "<YYYY_MM_DD_HH_MM_SS>__<uuid4hex>"`.
- Per-job directory holding `metadata.json` (`smiles`, `target`, `job_name`, `job_id`,
  `status`), `input_<job_id>.csv`, `out.log`, `err.log`, and all artifacts.
- **The job list lives in the browser's `localStorage`** (`ui.js`: `addJob`, `renderJobs`) —
  deduped and reverse-sorted. The server has no job index; it only answers per-ID queries.
- Status is `running` → `done`, but the UI overrides it to **`failed` whenever `err.log` is
  non-empty**.
- Per job: a "log" button and an "err" button open the captured output in a modal overlay; the
  err button is styled active/inactive depending on whether there is any stderr.
- "Refresh Job List" re-polls every job. There is no automatic polling.

### 11.3 Tabs [core]

Tab → container mapping is duplicated between `site.html` and `ui.js` (`contents` object):

| Tab | Content |
|---|---|
| **Jobs** | job list + refresh |
| **Models** | `Grid-Search.csv` → HTML table of `Model_Type, Feature, r2, MAE, RMSE`, values to 2 dp, model class name stripped of its `(...)` args, sorted by MAE |
| **MMP Overview** | D3 ridgeline plot (see 11.4) |
| **Atom Contributions** | paginated heatmap gallery — `PAGE_SIZE = 16`, 4 columns, prev/next, "page n / N", shared colourbar legend. Re-fetches on tab activation. |
| **Feature Importance** | `feature_imp.svg` injected inline |
| **Evaluation** | `20-80-split-true-pred.png` |
| **WISP** | two headline panels: *"How well can we explain predictions?"* = `PREDvsCONTRIBUTIONSfragmentAtom Attributions_Training_Set.png`; *"How well can we explain reality?"* = `EXPvsCONTRIBUTIONSwholeAtom Attributions_Test_Set.png` |

### 11.4 MMP overview chart [core]

`renderMMPOverview` in [WISP/app/ui.js](WISP/app/ui.js) — **already D3 + RDKit.js**, so it
ports almost unchanged.

- Server sends one row per MMP: `MMP_rule` (the transformation), `target_diff`
  (**`target_2 − target_1`** — note the opposite sign convention to `delta_target` in §10),
  `smiles_1`, `smiles_2`.
- Group by rule; **ridgeline / joyplot**: Gaussian KDE, bandwidth `0.25`, evaluated on
  `x.ticks(100)`, drawn as `d3.area` with `curveBasis`, rows sorted by group mean, alternating
  fills `#2452baff` / `#a2bff4ff`, row height 20 px, SVG height computed from group count.
- Every individual pair is also drawn as a jittered black circle (`r=3`, opacity 0.6) with a
  bespoke "jitter only if within 5 px of an existing point" routine.
- Hover: grow the point to `r=6` red and show a tooltip containing `target_diff` plus **both
  molecules rendered live by RDKit.js** (`RDKit.get_mol(smiles).get_svg()`) with a `=>` arrow.
- There is a `filter_top` flag (currently `false`) to keep only the top/bottom 10 rules.
- Falls back to hard-coded toy data when called with no data (on page load).

### 11.5 Shell and styling

- Collapsible left sidebar with two states (`left-column-ext` / `left-column-min`), toggled by
  `.collapsible` buttons; initialized by clicking the first one.
- Upload drop zone, job-name input, three column dropdowns, "Skip Atom Attributions"
  checkbox, submit button (disabled + dimmed while a submit is in flight).
- ℹ️ tooltips on every input.
- `.zoomable` images, modal overlay for logs, 399 lines of CSS in
  [WISP/app/style.css](WISP/app/style.css).
- Landing page picks between desktop and mobile SVG by media query, with hover styling and a
  clickable "try it out" region ([WISP/app/landing_page.html](WISP/app/landing_page.html)).
- Favicon, logo (light + dark), `howto.pdf` / `howto.svg`.

---

## 12. Library-level entry points worth preserving

From the notebooks ([notebooks/](notebooks/)):

- **Bring your own model** — `model_available=True` loads `model.pkl` from the working dir and
  *interactively prompts* for the name of a feature function resolved out of
  `globals()`. Users monkey-patch custom featurizers into the WISP namespace
  (`wisp.get_mbtr_desc = ...`). A JS port needs a deliberate replacement for this
  (plugin/registry), since `input()` + `globals()` has no browser analogue.
- **Standalone atom attributor** — `attribute_atoms` + `generate_heatmap` on a single SMILES,
  no MMPs, no training (`notebooks/examples_atom_attributor.ipynb`).
- **Reproduce-Paper** — compares model attributions against **Crippen logP atomic
  contributions** (`rdMolDescriptors._CalcCrippenContribs`) as ground truth, plus a locality
  analysis that expands variable atoms by neighbour shells.

---

## 13. Bundled datasets

`datasets/` — `ames.csv` (classification), `crippen.csv`, `logP.csv`, `sol.csv`, `fxa.csv`,
`lcap.csv`, `qm8_subset.csv`. `examples/` — `BBBP.csv`, `delaney-processed.csv`, `simple.csv`.
These are the natural parity-test fixtures for the port.
