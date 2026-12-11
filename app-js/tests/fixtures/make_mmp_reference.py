"""Regenerate the matched-molecular-pair parity fixture.

Runs the real mmpdb 2.1 CLI exactly as WISP/create_MMPs.py does:

    mmpdb fragment --num-cuts 1 <input>.smi -o fragments.fragdb
    mmpdb index --max-variable-ratio 0.2 fragments.fragdb -o Index.csv --out csv

and stores the input molecules together with the resulting pairs, so
app-js/tests/mmp-parity.html can check mmpdb.js against them.

Molecules are standardized first, with WISP's own settings, so the fixture
matches what mmpdb actually sees in the pipeline: in particular
include_stereoinfo=False means every input is achiral, which is what lets the
JavaScript port skip mmpdb's chiral enumeration.

Run from the repository root, with the `wisp` environment active and its bin
directory on PATH (the mmpdb CLI is invoked as a subprocess):

    PATH="$HOME/micromamba/envs/wisp/bin:$PATH" PYTHONPATH=$PWD \
        python app-js/tests/fixtures/make_mmp_reference.py
"""

import json
import subprocess
import tempfile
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
N_MOLECULES = 400
MAX_VARIABLE_RATIO = "0.2"
OUTPUT = HERE / "mmp_delaney.json"

# A handful of hand-picked cases on top of the dataset slice: a plain
# substituent swap, an aryl halide series, and an amine series. These make
# failures easy to read when the dataset slice is too noisy to debug.
EXTRA = [
    ("x1", "CCOc1ccccc1"),
    ("x2", "CCOc1ccc(C)cc1"),
    ("x3", "CCOc1ccc(Cl)cc1"),
    ("x4", "CNc1ccccc1"),
    ("x5", "CCNc1ccccc1"),
    ("x6", "c1ccccc1"),
    ("x7", "Cc1ccccc1"),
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

    records = []
    for ident, smiles in EXTRA:
        clean, _ = std(smiles)
        if clean:
            records.append({"id": ident, "smiles": clean})

    frame = pd.read_csv(SOURCE).head(N_MOLECULES)
    for i, raw in enumerate(frame[SMILES_COLUMN]):
        clean, _ = std(str(raw).strip())
        if clean:
            records.append({"id": f"d{i}", "smiles": clean})

    # mmpdb needs unique ids and unique structures.
    seen = set()
    unique = []
    for record in records:
        if record["smiles"] in seen:
            continue
        seen.add(record["smiles"])
        unique.append(record)
    records = unique

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        smi = tmp / "input.smi"
        smi.write_text("".join(f"{r['smiles']}\t{r['id']}\n" for r in records))

        subprocess.run(
            ["mmpdb", "fragment", "--num-cuts", "1", str(smi), "-o", str(tmp / "f.fragdb")],
            check=True,
            capture_output=True,
        )
        subprocess.run(
            [
                "mmpdb", "index",
                "--max-variable-ratio", MAX_VARIABLE_RATIO,
                str(tmp / "f.fragdb"),
                "-o", str(tmp / "index.csv"),
                "--out", "csv",
            ],
            check=True,
            capture_output=True,
        )

        rows = []
        text = (tmp / "index.csv").read_text()
        for line in text.splitlines():
            if not line.strip():
                continue
            fields = line.split("\t")
            if len(fields) < 6:
                continue
            rows.append(
                {
                    "smiles1": fields[0],
                    "smiles2": fields[1],
                    "id1": fields[2],
                    "id2": fields[3],
                    "transformation": fields[4],
                    "constant": fields[5],
                }
            )

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(
        json.dumps(
            {
                "source": f"{SOURCE_LABEL} (first {N_MOLECULES}) plus hand-picked cases",
                "command": (
                    "mmpdb fragment --num-cuts 1 | "
                    f"mmpdb index --max-variable-ratio {MAX_VARIABLE_RATIO} --out csv"
                ),
                "mmpdb_version": "2.1",
                "records": records,
                "pairs": rows,
            },
            indent=1,
        )
    )
    print(f"wrote {OUTPUT}")
    print(f"  {len(records)} molecules -> {len(rows)} pairs")


if __name__ == "__main__":
    main()
