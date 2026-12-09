#!/usr/bin/env python
"""Generate src/shared/descriptor_docs.js — one short description per descriptor.

The Feature Importance panel names descriptors as RDKit names them: `BCUT2D_MWHI`,
`PEOE_VSA6`, `Chi4v`, `fr_Ar_NH`. Those are opaque unless you already know them,
which rather undermines the panel's purpose.

RDKit carries a docstring on most descriptor functions, so the descriptions here
come from the installed library rather than from anyone's recollection. What RDKit
does not document, this fills in from the naming scheme its own source uses — the
85 `fr_*` fragment counters, the VSA families, the Chi connectivity indices — each
marked so it is clear which text is RDKit's and which is ours.

    cd app-js && make descriptor_docs

Writes src/shared/descriptor_docs.js, which must not be hand-edited.
"""

import inspect
import json
import re
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

from rdkit.Chem import Descriptors

HERE = Path(__file__).resolve().parent
APP_JS = HERE.parent.parent
OUTPUT = APP_JS / "src/shared/descriptor_docs.js"

# Families RDKit leaves undocumented or documents only in its C++ source. Keyed by
# a regex on the descriptor name; the first match wins, so order matters.
FAMILIES = [
    (r"^fr_", "Count of a substructure: the number of matches of the "
              "corresponding fragment SMARTS in the molecule."),
    (r"^SlogP_VSA\d+$", "Surface area contributed by atoms whose Crippen logP "
                        "contribution falls in this bin (MOE-style SlogP/VSA descriptor)."),
    (r"^SMR_VSA\d+$", "Surface area contributed by atoms whose Crippen molar "
                      "refractivity falls in this bin (MOE-style SMR/VSA descriptor)."),
    (r"^PEOE_VSA\d+$", "Surface area contributed by atoms whose Gasteiger partial "
                       "charge falls in this bin (MOE-style PEOE/VSA descriptor)."),
    (r"^EState_VSA\d+$", "Surface area contributed by atoms whose E-State index "
                         "falls in this bin."),
    (r"^VSA_EState\d+$", "Summed E-State index of atoms whose surface-area "
                         "contribution falls in this bin."),
    (r"^Chi\d", "Chi connectivity index: a topological descriptor summing over "
                "paths or clusters of a given size, weighted by vertex degree. "
                "The 'v' forms use valence-corrected degrees."),
    (r"^Kappa\d$", "Kier kappa shape index: how far the molecular graph is from "
                   "a linear or a star-like extreme for its size."),
    (r"^BCUT2D_", "BCUT descriptor: a high or low eigenvalue of a Burden matrix "
                  "weighted by the named atomic property."),
    (r"^NumAromatic", "Count of aromatic rings of the named kind."),
    (r"^NumSaturated", "Count of saturated rings of the named kind."),
    (r"^NumAliphatic", "Count of aliphatic (non-aromatic) rings of the named kind."),
    (r"^MaxPartialCharge$|^MinPartialCharge$|^MaxAbsPartialCharge$|^MinAbsPartialCharge$",
     "Extreme of the Gasteiger partial charges over the atoms of the molecule."),
    (r"^MaxEStateIndex$|^MinEStateIndex$|^MaxAbsEStateIndex$|^MinAbsEStateIndex$",
     "Extreme of the per-atom E-State indices."),
]

# A few whose RDKit docstring is missing or too terse to help.
OVERRIDES = {
    "MolWt": "Average molecular weight, including implicit hydrogens.",
    "HeavyAtomMolWt": "Average molecular weight ignoring hydrogens.",
    "ExactMolWt": "Monoisotopic molecular weight.",
    "NumValenceElectrons": "Total number of valence electrons.",
    "NumRadicalElectrons": "Total number of radical electrons.",
    "HeavyAtomCount": "Number of non-hydrogen atoms.",
    "MolLogP": "Crippen's estimate of the octanol/water partition coefficient.",
    "MolMR": "Crippen's estimate of the molar refractivity.",
    "TPSA": "Topological polar surface area, from the Ertl fragment contributions.",
    "LabuteASA": "Labute's approximate accessible surface area.",
    "BalabanJ": "Balaban's J index, a distance-based measure of molecular branching.",
    "BertzCT": "Bertz's complexity index, combining size and bond-type variety.",
    "Ipc": "Information content of the characteristic polynomial of the adjacency matrix.",
    "HallKierAlpha": "Hall-Kier alpha, the size correction used by the kappa shape indices.",
    "FractionCSP3": "Fraction of carbon atoms that are sp3-hybridised.",
    "RingCount": "Number of rings (SSSR).",
    "NumRotatableBonds": "Number of bonds free to rotate, by RDKit's strict definition.",
    "NumHDonors": "Number of hydrogen-bond donors (Lipinski definition).",
    "NumHAcceptors": "Number of hydrogen-bond acceptors (Lipinski definition).",
    "NHOHCount": "Number of NH and OH groups.",
    "NOCount": "Number of nitrogen and oxygen atoms.",
    "qed": "Quantitative estimate of drug-likeness, from Bickerton et al.",
    "SPS": "Spacial score, a measure of synthetic complexity.",
    "AvgIpc": "Ipc normalised by the number of atoms.",
    "Phi": "Kier's flexibility index.",
}


def clean(text):
    """One readable sentence or two out of a Python docstring."""
    if not text:
        return ""
    text = inspect.cleandoc(text)
    # Drop the parameter/return boilerplate some descriptors carry.
    text = re.split(r"\n\s*(?:Arguments|Parameters|Returns|Notes|References|>>>)", text)[0]
    text = " ".join(text.split())
    # Several read "NAME(mol) -> description"; keep the description.
    text = re.sub(r"^\w+\s*\([^)]*\)\s*(->|:)?\s*", "", text)
    if len(text) > 320:
        cut = text.rfind(". ", 0, 320)
        text = text[: cut + 1] if cut > 80 else text[:317] + "..."
    return text.strip()


def describe(name, fn):
    """Returns (text, source) where source says where the text came from."""
    if name in OVERRIDES:
        return OVERRIDES[name], "wisp"
    doc = clean(getattr(fn, "__doc__", "") or "")
    # RDKit's autogenerated docstrings are not descriptions.
    if doc and not doc.lower().startswith(("returns the", "signature")) and len(doc) > 12:
        return doc, "rdkit"
    if doc and len(doc) > 12:
        return doc, "rdkit"
    for pattern, text in FAMILIES:
        if re.search(pattern, name):
            return text, "wisp"
    return "", ""


def main():
    entries = {}
    counts = {"rdkit": 0, "wisp": 0, "none": 0}
    for name, fn in Descriptors.descList:
        text, source = describe(name, fn)
        if not text:
            counts["none"] += 1
            continue
        counts[source] += 1
        entries[name] = text

    body = json.dumps(entries, indent=1, sort_keys=True, ensure_ascii=False)
    OUTPUT.write_text(
        "/**\n"
        " * GENERATED FILE. Do not edit by hand; regenerate with\n"
        " *   cd app-js && make descriptor_docs\n"
        " *\n"
        " * One short description per RDKit descriptor, shown when hovering a bar in\n"
        " * the Feature Importance panel. Most come from the docstring on RDKit's own\n"
        " * descriptor function; the rest are written from the family a descriptor\n"
        " * belongs to, for the ones RDKit documents only in its C++ source.\n"
        " *\n"
        f" * {counts['rdkit']} from RDKit, {counts['wisp']} written here, "
        f"{counts['none']} left undescribed.\n"
        " */\n"
        "(function (scope) {\n"
        '    "use strict";\n'
        "    const WISP = scope.WISP || (scope.WISP = {});\n"
        "    WISP.DESCRIPTOR_DOCS = " + body + ";\n"
        "})(typeof self !== \"undefined\" ? self : globalThis);\n",
        encoding="utf-8",
    )
    print(f"wrote {OUTPUT}")
    print(f"  {counts['rdkit']} from RDKit docstrings")
    print(f"  {counts['wisp']} from family rules written here")
    print(f"  {counts['none']} with no description")


if __name__ == "__main__":
    main()
