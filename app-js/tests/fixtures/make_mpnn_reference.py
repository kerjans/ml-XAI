#!/usr/bin/env python
"""Reference values for the D-MPNN port, taken from chemprop itself.

Training cannot be compared run-for-run — PyTorch's RNG is not reproducible in
a browser, so the two will never initialise to the same weights. What *can* be
compared, and is what actually pins the architecture, is this: give both
implementations the same weights and the same molecules, and the forward pass
must agree.

So this dumps three things:

  * every atom and bond feature vector chemprop's featurizer produces, so the
    port's featurisation can be checked element by element — including the
    hybridization and conjugation flags the JS side has to infer, since
    RDKit.js does not expose them;
  * the weights of a freshly built MPNN;
  * that model's output for each molecule.

    cd app-js && make mpnn_reference

Writes mpnn_reference.json next to this script.
"""

import json
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
import torch
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

from chemprop import data, featurizers, models, nn

HERE = Path(__file__).resolve().parent
APP_JS = HERE.parent.parent
REPO_ROOT = APP_JS.parent
OUTPUT = HERE / "mpnn_reference.json"

SOURCE = REPO_ROOT / "examples/delaney-processed.csv"
SMILES_COLUMN = "smiles"
N_MOLECULES = 40
SEED = 6

# The reference network is narrow on purpose. What is under test is the
# architecture — the message recursion, the reverse-edge subtraction, the
# readout, the batch norm — and none of that depends on the width. At
# chemprop's default 300 the weights alone make a 7.5 MB fixture to commit and
# re-download; at 16 it is a hundredth of that and tests exactly as much.
D_H = 16

# A few awkward shapes on top of the dataset sample: charged, hypervalent,
# aromatic heterocycles, a quaternary nitrogen — the cases where perceiving
# hybridization or conjugation without RDKit is most likely to go wrong.
EXTRA = [
    "c1ccccc1",
    "C[N+](C)(C)C",
    "CS(=O)(=O)O",
    "O=[N+]([O-])c1ccccc1",
    "c1ccc2[nH]ccc2c1",
    "C1=CC=CS1",
    "OP(=O)(O)O",
    "N#Cc1ccncc1",
    "[Na+].[Cl-]",
    "FC(F)(F)S(=O)(=O)N",
]


def main():
    import pandas as pd

    df = pd.read_csv(SOURCE)
    smiles = list(df[SMILES_COLUMN].head(N_MOLECULES)) + EXTRA
    smiles = [s for s in smiles if Chem.MolFromSmiles(s) is not None]

    featurizer = featurizers.SimpleMoleculeMolGraphFeaturizer()

    # --- per-molecule features, so the JS featuriser can be diffed exactly
    molecules = []
    for smi in smiles:
        mol = Chem.MolFromSmiles(smi)
        mg = featurizer(mol)
        atoms = []
        for atom in mol.GetAtoms():
            atoms.append(
                {
                    "z": atom.GetAtomicNum(),
                    "totalDegree": atom.GetTotalDegree(),
                    "charge": atom.GetFormalCharge(),
                    "chiralTag": int(atom.GetChiralTag()),
                    "totalNumHs": atom.GetTotalNumHs(),
                    "hybridization": str(atom.GetHybridization()),
                    "aromatic": bool(atom.GetIsAromatic()),
                    "mass": float(atom.GetMass()),
                }
            )
        bonds = []
        for bond in mol.GetBonds():
            bonds.append(
                {
                    "a": bond.GetBeginAtomIdx(),
                    "b": bond.GetEndAtomIdx(),
                    "order": str(bond.GetBondType()),
                    "conjugated": bool(bond.GetIsConjugated()),
                    "inRing": bool(bond.IsInRing()),
                    "stereo": int(bond.GetStereo()),
                }
            )
        molecules.append(
            {
                "smiles": smi,
                "atoms": atoms,
                "bonds": bonds,
                "V": [[float(x) for x in row] for row in mg.V],
                "E": [[float(x) for x in row] for row in mg.E],
                "edge_index": [[int(x) for x in row] for row in mg.edge_index],
                "rev_edge_index": [int(x) for x in mg.rev_edge_index],
            }
        )

    # --- a model with known weights, and what it predicts
    torch.manual_seed(SEED)
    mp = nn.BondMessagePassing(d_h=D_H)
    agg = nn.MeanAggregation()
    ffn = nn.RegressionFFN(input_dim=D_H, hidden_dim=D_H)
    mpnn = models.MPNN(mp, agg, ffn, batch_norm=True)
    mpnn.eval()

    weights = {
        "W_i": mpnn.message_passing.W_i.weight.detach().numpy(),
        "W_h": mpnn.message_passing.W_h.weight.detach().numpy(),
        "W_o": mpnn.message_passing.W_o.weight.detach().numpy(),
        "b_o": mpnn.message_passing.W_o.bias.detach().numpy(),
        "W1": mpnn.predictor.ffn[0][0].weight.detach().numpy(),
        "b1": mpnn.predictor.ffn[0][0].bias.detach().numpy(),
        "W2": mpnn.predictor.ffn[1][2].weight.detach().numpy(),
        "b2": mpnn.predictor.ffn[1][2].bias.detach().numpy(),
        "bn_gamma": mpnn.bn.weight.detach().numpy(),
        "bn_beta": mpnn.bn.bias.detach().numpy(),
        "bn_mean": mpnn.bn.running_mean.detach().numpy(),
        "bn_var": mpnn.bn.running_var.detach().numpy(),
    }

    # Batch-norm starts as an identity (mean 0, var 1), which would hide a
    # mistake in the port's batch-norm entirely. Give it something to do.
    gen = torch.Generator().manual_seed(SEED)
    with torch.no_grad():
        mpnn.bn.running_mean.copy_(torch.randn(D_H, generator=gen) * 0.3)
        mpnn.bn.running_var.copy_(torch.rand(D_H, generator=gen) + 0.5)
        mpnn.bn.weight.copy_(torch.randn(D_H, generator=gen) * 0.2 + 1.0)
        mpnn.bn.bias.copy_(torch.randn(D_H, generator=gen) * 0.1)
    weights["bn_gamma"] = mpnn.bn.weight.detach().numpy()
    weights["bn_beta"] = mpnn.bn.bias.detach().numpy()
    weights["bn_mean"] = mpnn.bn.running_mean.detach().numpy()
    weights["bn_var"] = mpnn.bn.running_var.detach().numpy()

    datapoints = [data.MoleculeDatapoint.from_smi(s) for s in smiles]
    dset = data.MoleculeDataset(datapoints, featurizer)
    loader = data.build_dataloader(dset, batch_size=len(smiles), shuffle=False)

    preds = []
    with torch.inference_mode():
        for batch in loader:
            out = mpnn(batch.bmg, batch.V_d, batch.X_d)
            preds.extend(out.flatten().tolist())

    out = {
        "chemprop_version": __import__("chemprop").__version__,
        "seed": SEED,
        "d_h": D_H,
        "atom_fdim": featurizer.atom_fdim,
        "bond_fdim": featurizer.bond_fdim,
        "molecules": molecules,
        "weights": {k: [float(x) for x in v.flatten()] for k, v in weights.items()},
        "weight_shapes": {k: list(v.shape) for k, v in weights.items()},
        "predictions": [float(p) for p in preds],
    }

    OUTPUT.write_text(json.dumps(out))
    print(f"wrote {OUTPUT}")
    print(f"  {len(molecules)} molecules, atom_fdim {out['atom_fdim']}, bond_fdim {out['bond_fdim']}")
    print(f"  predictions range {min(out['predictions']):.4f} .. {max(out['predictions']):.4f}")
    print(f"  size {OUTPUT.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
