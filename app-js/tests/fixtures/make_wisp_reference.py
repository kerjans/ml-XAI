#!/usr/bin/env python
"""Reference values for the WISP Δ-attribution analytics.

Builds a synthetic set of matched pairs — random attributions, predictions,
targets and atom-index splits — and runs the *real* Python functions over it,
so the JS port can be checked against the code it is a port of rather than
against my reading of it.

Synthetic input is the right choice here. The arithmetic is what is being
tested, and random values exercise the awkward cases (negative deltas, ties at
exactly zero, pairs that straddle the train/test split) far better than a
handful of real molecules would.

    python app-js/tests/fixtures/make_wisp_reference.py

Writes wisp_reference.json next to this script.
"""

import json
import os
import sys

import numpy as np
import pandas as pd

# Paths are resolved from this file, so the script runs the same from the
# repository root or from app-js/.
HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, REPO_ROOT)

from sklearn.metrics import accuracy_score

from WISP.plotting_helper import (
    get_r2_and_summed_data_attributions,
    get_r2_and_summed_data_attributions_const,
)

N_PAIRS = 120
SEED = 20251209


def build_frame(rng):
    """One row per pair, with everything the analytics functions read."""
    rows = []
    for i in range(N_PAIRS):
        n1 = int(rng.integers(5, 20))
        n2 = int(rng.integers(5, 20))

        attr1 = rng.normal(0, 1, n1)
        attr2 = rng.normal(0, 1, n2)

        # A NaN here and there: replace_nan_with_zero is part of what is being
        # tested, and real attribution runs do produce them.
        if i % 17 == 0:
            attr1[0] = np.nan
        if i % 23 == 0:
            attr2[-1] = np.nan

        # The variable part is a contiguous slice, as a real fragment tends to
        # be; the constant part is everything else.
        v1_start = int(rng.integers(0, max(1, n1 - 3)))
        v1 = list(range(v1_start, min(n1, v1_start + int(rng.integers(1, 4)))))
        v2_start = int(rng.integers(0, max(1, n2 - 3)))
        v2 = list(range(v2_start, min(n2, v2_start + int(rng.integers(1, 4)))))

        # Tie the predictions to the attributions, loosely. Pure noise would
        # give r2 near zero everywhere, and a broken correlation would score
        # just as well as a correct one; this way the reference carries real
        # signal (r2 around 0.5-0.8) and a mistake shows up.
        pred1 = float(np.nansum(attr1) * 0.4 + rng.normal(0, 1.0))
        pred2 = float(np.nansum(attr2) * 0.4 + rng.normal(0, 1.0))

        rows.append(
            {
                "id1": f"m{i}a",
                "id2": f"m{i}b",
                "Atom Attributions_1": list(attr1),
                "Atom Attributions_2": list(attr2),
                "predictions_1": pred1,
                "predictions_2": pred2,
                # The experimental value tracks the prediction, but only partly:
                # that gap is exactly what WISP is built to measure.
                "target_1": float(pred1 + rng.normal(0, 1.5)),
                "target_2": float(pred2 + rng.normal(0, 1.5)),
                "unmatched_atom_index_1": v1,
                "unmatched_atom_index_2": v2,
                "const_indices_1": [j for j in range(n1) if j not in v1],
                "const_indices_2": [j for j in range(n2) if j not in v2],
                # Three-way split so "mixed" pairs, which Python drops, occur.
                "set_1": ["train", "test", "train"][i % 3],
                "set_2": ["train", "test", "test"][i % 3],
            }
        )
    return pd.DataFrame(rows)


def metrics_for(df, label):
    """Run Python's own analytics over one group of pairs."""
    if df.empty:
        return {"label": label, "nPairs": 0}

    df = df.copy().reset_index(drop=True)

    r2_whole, r2_fragment, df = get_r2_and_summed_data_attributions(
        df,
        "predictions_1",
        "predictions_2",
        "Atom Attributions_1",
        "Atom Attributions_2",
        "Atom Attributions",
        "unmatched_atom_index_1",
        "unmatched_atom_index_2",
    )

    r2_const, df = get_r2_and_summed_data_attributions_const(
        df,
        "predictions_1",
        "predictions_2",
        "Atom Attributions_1",
        "Atom Attributions_2",
        "Atom Attributions",
        "const_indices_1",
        "const_indices_2",
    )

    df["delta_target"] = df["target_1"] - df["target_2"]
    r2_target = np.corrcoef(df["delta_target"], df["delta_sum_Atom Attributions"])[0, 1] ** 2

    def accuracy(col):
        y_true = (df["delta_prediction"] > 0).astype(int)
        y_pred = (df[col] > 0).astype(int)
        return float(accuracy_score(y_true, y_pred))

    const = df["delta_sum_const_contributions_Atom Attributions"]
    counts, edges = np.histogram(const, bins=30)

    return {
        "label": label,
        "nPairs": int(len(df)),
        "r2": {
            "predictionWhole": float(r2_whole),
            "predictionFragment": float(r2_fragment),
            "predictionConstant": float(r2_const),
            "targetWhole": float(r2_target),
        },
        "accuracy": {
            "whole": accuracy("delta_sum_Atom Attributions"),
            "fragment": accuracy("delta_sum_fragment_contributions_Atom Attributions"),
        },
        "constant": {
            "std": float(np.std(const)),
            "mean": float(np.mean(const)),
            "histogram": {"counts": [int(c) for c in counts], "binEdges": [float(e) for e in edges]},
        },
        "deltas": {
            "prediction": [float(v) for v in df["delta_prediction"]],
            "whole": [float(v) for v in df["delta_sum_Atom Attributions"]],
            "fragment": [float(v) for v in df["delta_sum_fragment_contributions_Atom Attributions"]],
            "constant": [float(v) for v in const],
        },
    }


def main():
    rng = np.random.default_rng(SEED)
    df = build_frame(rng)

    train = df[(df["set_1"] == "train") & (df["set_2"] == "train")]
    test = df[(df["set_1"] == "test") & (df["set_2"] == "test")]

    out = {
        "seed": SEED,
        "pairs": [
            {
                "id1": r["id1"],
                "id2": r["id2"],
                "attributions1": [None if np.isnan(v) else float(v) for v in r["Atom Attributions_1"]],
                "attributions2": [None if np.isnan(v) else float(v) for v in r["Atom Attributions_2"]],
                "prediction1": r["predictions_1"],
                "prediction2": r["predictions_2"],
                "target1": r["target_1"],
                "target2": r["target_2"],
                "variable1": r["unmatched_atom_index_1"],
                "variable2": r["unmatched_atom_index_2"],
                "constant1": r["const_indices_1"],
                "constant2": r["const_indices_2"],
                "set1": r["set_1"],
                "set2": r["set_2"],
            }
            for _, r in df.iterrows()
        ],
        "training": metrics_for(train, "training"),
        "test": metrics_for(test, "test"),
        "all": metrics_for(df, "all"),
    }

    path = os.path.join(HERE, "wisp_reference.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"wrote {path}")
    print(f"  pairs: {len(out['pairs'])}  training: {out['training']['nPairs']}  test: {out['test']['nPairs']}")
    for key in ("training", "test", "all"):
        m = out[key]
        print(
            f"  {key:9s} r2(whole)={m['r2']['predictionWhole']:.4f} "
            f"r2(frag)={m['r2']['predictionFragment']:.4f} "
            f"acc(whole)={m['accuracy']['whole']:.4f} "
            f"const_sd={m['constant']['std']:.4f}"
        )


if __name__ == "__main__":
    main()
