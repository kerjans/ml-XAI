# WISP — Workflow for Interpretability Scoring using matched molecular Pairs

<p align="center">
    <img src="WISP_subtitle.png" alt="WISP" width="400"/>
</p>
<br>

WISP enables the quantitative evaluation of explainability methods applied to machine learning models in chemistry. The workflow and real-world applications are published in *Digital Discovery*:

* [When machine learning models learn chemistry I: quantifying explainability with matched molecular pairs](https://doi.org/10.1039/D5DD00398A) (*Digital Discovery*, 2026, **5**, 571–582; [ChemRxiv preprint](https://doi.org/10.26434/chemrxiv-2025-d57kp))
* [When machine learning models learn chemistry II: applying WISP to real-world examples](https://doi.org/10.1039/D5DD00399G) (*Digital Discovery*, 2026, **5**, 583–591; [ChemRxiv preprint](https://doi.org/10.26434/chemrxiv-2025-zdqgr))

## WISP-WEB (`app-js/`) — Active Browser Application

> **WISP-WEB lives in [`app-js/`](app-js/).** It is a self-contained, zero-build
> JavaScript application that runs **100% locally in your browser** — no backend
> server, no Python, no data uploaded (just static files hosted on GitHub Pages
> or served locally) — using vendored RDKit.js (WebAssembly), Web Workers,
> D3 visualizations, a ported `mmpdb` engine, histogram gradient boosting / random
> forests, a chemprop-style D-MPNN, and on-demand atom attributions.

**Try out WISP in your browser — no installation required:**

<p align="center">
    <a href="https://jmwoll.github.io/ml-XAI/app-js/index.html" target="_blank">
        <img src="Web-screenshot.png" alt="WISP-WEB" width="400"/>
    </a>
</p>

<p align="center">
    <a href="https://jmwoll.github.io/ml-XAI/app-js/index.html" target="_blank"><strong>Launch the WISP Web App</strong></a>
</p>

To run WISP-WEB locally (or deploy as static files, e.g. via GitHub Pages):

```bash
cd app-js
make serve   # serves http://localhost:8000/ with caching disabled
```

See [`app-js/README.md`](app-js/README.md) for architecture, vendored licences, and the browser unit/parity test suites.

---

## Python WISP (Legacy — Published Reference Implementation)

The Python package in [`WISP/`](WISP/) is the reference implementation used for the two published papers and remains here for reproducibility.

### Requirements for the Python Version
* python=3.11.11
* scikit-learn==1.6.1
* chemprop==2.2.0
* torch==2.7.1
* mmpdb==2.1
* rdkit==2024.9.6
* shap==0.47.2

### Installation

WISP is directly installable from GitHub:

```bash
pip install git+https://github.com/jmwoll/ml-XAI.git
```

Or, if you want to clone the repository for development or paper reproduction:

```bash
git clone https://github.com/jmwoll/ml-XAI.git
cd ml-XAI
pip install -e .
git checkout code-paper-version-1
```

### Usage

We have provided different [notebooks](https://github.com/kerjans/ml-XAI/tree/main/notebooks) to:
* [Reproduce the publications](https://github.com/kerjans/ml-XAI/blob/main/notebooks/Reproduce-Paper.ipynb)
* See how [WISP is being used](https://github.com/kerjans/ml-XAI/blob/main/notebooks/examples_wisp.ipynb) and
* Explore how the [atom attributor is used](https://github.com/kerjans/ml-XAI/blob/main/notebooks/examples_atom_attributor.ipynb) as a standalone tool.

In general, you can execute WISP by simply plugging in your dataset of interest:
```python
wisp = WISP('working-dir-path',
     'dataset-path',
     'ID-column-name',
     'smiles-column-name', 
     'property-of-interest-column-name',
     model_available=None)
```

## Citations

Please acknowledge this work by citing the following papers if you use WISP or WISP-WEB:

[When machine learning models learn chemistry I: quantifying explainability with matched molecular pairs](https://doi.org/10.1039/D5DD00398A):
```bibtex
@article{janssen2026wisp1,
  title   = {When machine learning models learn chemistry I: quantifying explainability with matched molecular pairs},
  author  = {Janssen, Kerrin and Wollschl{\"a}ger, Jan M. and Proppe, Jonny and G{\"o}ller, Andreas H.},
  journal = {Digital Discovery},
  year    = {2026},
  volume  = {5},
  number  = {2},
  pages   = {571--582},
  doi     = {10.1039/D5DD00398A}
}
```

[When machine learning models learn chemistry II: applying WISP to real-world examples](https://doi.org/10.1039/D5DD00399G):
```bibtex
@article{janssen2026wisp2,
  title   = {When machine learning models learn chemistry II: applying WISP to real-world examples},
  author  = {Janssen, Kerrin and Wollschl{\"a}ger, Jan M. and Proppe, Jonny and G{\"o}ller, Andreas H.},
  journal = {Digital Discovery},
  year    = {2026},
  volume  = {5},
  number  = {2},
  pages   = {583--591},
  doi     = {10.1039/D5DD00399G}
}
```

## License

This project is licensed under the [MIT License](LICENSE).


