"""Generate the descriptor parity fixture.

Computes every descriptor in RDKit's `Descriptors.descList` for a slice of
standardized molecules, so app-js/tests/descriptor-parity.html can check the
JavaScript implementations value by value.

Molecules are WISP-standardized first, matching what the pipeline actually
feeds the featurizer.

Run from the repository root with the `wisp` environment:

    PYTHONPATH=$PWD python app-js/tests/fixtures/make_descriptor_reference.py
"""

import json
import math
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

from rdkit.Chem import Descriptors

from standardizer.mol_standardizer import Standardizer

# Paths are resolved from this file, not from the working directory, so the
# script runs the same from the repository root or from app-js/.
HERE = Path(__file__).resolve().parent
APP_JS = HERE.parent.parent
REPO_ROOT = APP_JS.parent
SOURCE = REPO_ROOT / "examples/delaney-processed.csv"

# Recorded in the fixture metadata. Relative to the repository, never the
# absolute path: the fixtures are committed, and an absolute path would
# bake one machine's home directory into them and change on every run
# from a different checkout.
SOURCE_LABEL = SOURCE.relative_to(REPO_ROOT).as_posix()
N_MOLECULES = 120
OUTPUT = HERE / "descriptors_delaney.json"

# A few awkward shapes on top of the dataset slice: a salt, a charged species,
# an aromatic heterocycle, a tiny molecule and one with no ring at all.
EXTRA = [
    "CCO",
    "c1ccccc1",
    "CC(=O)Oc1ccccc1C(=O)O",
    "c1ccc2[nH]ccc2c1",
    "C[N+](C)(C)CC([O-])=O",
    "CC(=O)[O-].[Na+]",
    "O=S(=O)(N)c1ccc(Cl)cc1",
    "C",
]


def main() -> None:
    std = Standardizer(
        max_num_atoms=1000,
        max_num_tautomers=10,
        include_stereoinfo=False,
        keep_largest_fragment=True,
        canonicalize_tautomers=True,
        normalize=True,
        sanitize_mol=True,
    )

    smiles_list = []
    for smiles in EXTRA:
        clean, _ = std(smiles)
        if clean:
            smiles_list.append(clean)

    frame = pd.read_csv(SOURCE).head(N_MOLECULES)
    for raw in frame["smiles"]:
        clean, _ = std(str(raw).strip())
        if clean and clean not in smiles_list:
            smiles_list.append(clean)

    names = sorted(d[0] for d in Descriptors.descList)
    funcs = dict(Descriptors.descList)

    records = []
    for smiles in smiles_list:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        values = {}
        for name in names:
            try:
                value = funcs[name](mol)
            except Exception:
                value = None
            if value is None or (isinstance(value, float) and not math.isfinite(value)):
                values[name] = None
            else:
                values[name] = float(value)
        records.append({"smiles": smiles, "values": values})

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(
        json.dumps(
            {
                "source": f"{SOURCE_LABEL} (first {N_MOLECULES}) plus hand-picked cases",
                "rdkit_descriptor_count": len(names),
                "names": names,
                "records": records,
            }
        )
    )
    print(f"wrote {OUTPUT}")
    print(f"  {len(records)} molecules x {len(names)} descriptors")


if __name__ == "__main__":
    main()
