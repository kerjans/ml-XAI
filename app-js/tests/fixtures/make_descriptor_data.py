"""Generate app-js/src/shared/descriptor_data.js from the installed RDKit.

The JavaScript descriptor implementations need the same tables RDKit uses:
the 85 fragment SMARTS, the ordered Crippen atom-contribution patterns, the
VSA bin boundaries, Bondi radii and a few per-element constants. Those live in
RDKit's data files and C++ tables, so they are extracted here rather than
retyped — retyping 110 SMARTS patterns by hand is exactly how silent errors
get in.

Run from the repository root with the `wisp` environment:

    cd app-js && make descriptor_data
"""

import inspect
import json
import os
import re
from pathlib import Path

from rdkit import RDConfig
from rdkit.Chem import Crippen, GetPeriodicTable, MolSurf
from rdkit.Chem.EState import EState_VSA

# Paths are resolved from this file, not from the working directory, so the
# script runs the same from the repository root or from app-js/.
HERE = Path(__file__).resolve().parent
APP_JS = HERE.parent.parent
REPO_ROOT = APP_JS.parent
OUTPUT = APP_JS / "src/shared/descriptor_data.js"

# Elements worth carrying constants for: the organic set plus common
# heteroatoms and metals that turn up in drug-like data.
ELEMENTS = [
    1, 3, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 16, 17, 19, 20, 24, 25, 26, 27,
    28, 29, 30, 33, 34, 35, 42, 44, 45, 46, 47, 48, 50, 51, 52, 53, 56, 78,
    79, 80, 81, 82, 83,
]


def fragment_patterns():
    path = os.path.join(RDConfig.RDDataDir, "FragmentDescriptors.csv")
    out = []
    for line in open(path):
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        name = parts[0].replace("=", "_").replace("-", "_")
        out.append([name, parts[2].strip()])
    return out


def crippen_patterns():
    """The Crippen patterns, flattened into assignment order.

    _pyGetAtomContribs walks `_patternOrder` and, within each label, the file
    order; the first pattern to match an atom as its *first* atom wins.
    """
    # The module-level tables are populated lazily, so load them explicitly.
    order, patts = Crippen._ReadPatts(Crippen.defaultPatternFileName)
    out = []
    for label in order:
        for entry in patts[label]:
            sma, _patt, logp, mr = entry
            out.append([sma, float(logp), float(mr)])
    return out


def vsa_bins():
    src = inspect.getsource(MolSurf)

    def grab(name, occurrence=0):
        found = re.findall(re.escape(name) + r"\s*=\s*\[([^\]]*)\]", src)
        return [float(x) for x in found[occurrence].split(",") if x.strip()]

    return {
        "slogp": grab("logpBins"),
        # mrBins appears twice; the second is the one SMR_VSA_ uses.
        "smr": grab("mrBins", -1),
        "peoe": grab("chgBins"),
        "estate": list(EState_VSA.estateBins),
        "vsaEState": list(EState_VSA.vsaBins),
    }


def element_constants():
    pt = GetPeriodicTable()
    rb0, outer, weight, exact, valence = {}, {}, {}, {}, {}
    for z in ELEMENTS:
        rb0[z] = round(pt.GetRb0(z), 6)
        outer[z] = pt.GetNOuterElecs(z)
        weight[z] = round(pt.GetAtomicWeight(z), 6)
        exact[z] = round(pt.GetMostCommonIsotopeMass(z), 6)
        valence[z] = pt.GetDefaultValence(z)
    return {"rb0": rb0, "nOuterElecs": outer, "weight": weight,
            "exactMass": exact, "defaultValence": valence}


def bond_scale_facts():
    src = inspect.getsource(MolSurf)
    m = re.search(r"bondScaleFacts\s*=\s*\[([^\]]*)\]", src)
    return [float(x) for x in m.group(1).split(",")]


def main() -> None:
    data = {
        "fragments": fragment_patterns(),
        "crippen": crippen_patterns(),
        "bins": vsa_bins(),
        "elements": element_constants(),
        "bondScaleFacts": bond_scale_facts(),
    }

    body = json.dumps(data, indent=1, sort_keys=False)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(
        "/*\n"
        " * descriptor_data.js — tables extracted from RDKit.\n"
        " *\n"
        " * GENERATED FILE. Do not edit by hand; regenerate with\n"
        " *   cd app-js && make descriptor_data\n"
        " *\n"
        " * Contents:\n"
        " *   fragments       85 [name, SMARTS] pairs from FragmentDescriptors.csv,\n"
        " *                   counted with unique substructure matches\n"
        " *   crippen         the Crippen atom-contribution patterns, already in\n"
        " *                   assignment order: the first pattern to match an atom as\n"
        " *                   its first atom wins\n"
        " *   bins            VSA bin boundaries for SlogP, SMR, PEOE, EState and\n"
        " *                   VSA_EState\n"
        " *   elements        Bondi radii (Rb0), outer-shell electrons, atomic and\n"
        " *                   most-common-isotope masses, default valences\n"
        " *   bondScaleFacts  Labute ASA bond shortening, indexed by bond type;\n"
        " *                   aromatic bonds use index 0\n"
        " */\n"
        "(function (scope) {\n"
        '    "use strict";\n'
        "    const WISP = (scope.WISP = scope.WISP || {});\n"
        "    WISP.descriptorData = " + body + ";\n"
        "})(self);\n"
    )

    print(f"wrote {OUTPUT}")
    print(f"  {len(data['fragments'])} fragment patterns")
    print(f"  {len(data['crippen'])} Crippen patterns")
    print(f"  bins: " + ", ".join(f"{k}={len(v)}" for k, v in data["bins"].items()))
    print(f"  {len(ELEMENTS)} elements")


if __name__ == "__main__":
    main()
