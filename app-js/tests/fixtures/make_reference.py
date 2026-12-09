"""Regenerate the standardization parity fixture.

Produces standardized_delaney.json: for each input SMILES, what the Python
Standardizer makes of it, both with and without canonical tautomerization.
The JavaScript port does not implement the tautomer step, so the
`python_no_tautomer` column is the like-for-like comparison and the `python`
column shows the size of the gap.

Run from the repository root, with the `wisp` environment active:

    PYTHONPATH=$PWD python app-js/tests/fixtures/make_reference.py

Then open http://localhost:8000/app-js/tests/parity.html to compare.
"""

import json
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import pandas as pd
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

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
SMILES_COLUMN = "smiles"
N_MOLECULES = 200
OUTPUT = HERE / "standardized_delaney.json"

# Exactly the configuration WISP.py constructs.
COMMON = dict(
    max_num_atoms=1000,
    max_num_tautomers=10,
    include_stereoinfo=False,
    keep_largest_fragment=True,
    normalize=True,
    sanitize_mol=True,
)


def main() -> None:
    full = Standardizer(canonicalize_tautomers=True, **COMMON)
    no_tautomer = Standardizer(canonicalize_tautomers=False, **COMMON)

    frame = pd.read_csv(SOURCE).head(N_MOLECULES)

    records = []
    for raw in frame[SMILES_COLUMN]:
        smiles = str(raw).strip()
        records.append(
            {
                "input": smiles,
                "python": full(smiles)[0],
                "python_no_tautomer": no_tautomer(smiles)[0],
            }
        )

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(
        json.dumps(
            {
                "source": f"{SOURCE_LABEL} (first {N_MOLECULES})",
                "config": ", ".join(f"{k}={v}" for k, v in sorted(COMMON.items())),
                "records": records,
            },
            indent=1,
        )
    )

    standardized = sum(1 for r in records if r["python"])
    identical = sum(1 for r in records if r["python"] == r["python_no_tautomer"])
    print(f"wrote {OUTPUT}")
    print(f"  {len(records)} molecules, {standardized} standardized")
    print(f"  {identical} identical with and without tautomerization")


if __name__ == "__main__":
    main()
