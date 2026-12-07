"""Score a published benchmark with HERD and compare against the paper.

The benchmark is the iBPA set of bacterial protective antigens (131 positives,
115 negatives) assembled by Zai et al. (2025); the sequences are theirs, cite
their paper if you use them. The reference scores in data/ are HERD's own
output on that set, as reported in the paper.

Two ways to run it.

From the bundled embeddings, which is instant and needs no GPU:

    python examples/reproduce_ibpa.py

From sequences, which is how you would score your own proteins and which
downloads ESM-2 the first time:

    python examples/reproduce_ibpa.py --fasta my_proteins.fasta

iBPA is a human-relevant set, so the integrated model is read through its
Homo sapiens head. For your own proteins, pass --host.
"""

import argparse
import os
from pathlib import Path

os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent / "data"

# Table 4 of the paper, at the native threshold of 0.5.
PUBLISHED = {
    "integrated": {"precision": 0.832, "recall": 0.756, "f1": 0.792,
                   "mcc": 0.581, "auprc": 0.865},
    "individual": {"precision": 0.786, "recall": 0.786, "f1": 0.786,
                   "mcc": 0.543},
}
RANKING = {"share of antigens in the top 20%": 93.9,
           "depth at precision 0.90 (%)": 29.3}
THRESHOLD = 0.5

# float32 on other hardware and another Keras agrees to about 1e-4, and the
# paper rounds to three decimals. The ranking figures are percentages.
TOL = 1.5e-3
TOL_PCT = 0.6


def metrics(y, scores, auprc=True):
    from sklearn.metrics import (
        average_precision_score, f1_score, matthews_corrcoef,
        precision_score, recall_score,
    )
    pred = (scores >= THRESHOLD).astype(int)
    out = {"precision": precision_score(y, pred),
           "recall": recall_score(y, pred),
           "f1": f1_score(y, pred),
           "mcc": matthews_corrcoef(y, pred)}
    if auprc:
        out["auprc"] = average_precision_score(y, scores)
    return out


def ranking(y, scores):
    order = np.argsort(-scores)
    ys = y[order]
    n = len(ys)
    cum = np.cumsum(ys) / np.arange(1, n + 1)
    return {"share of antigens in the top 20%":
            100.0 * ys[:int(round(0.20 * n))].mean(),
            "depth at precision 0.90 (%)":
            100.0 * (np.flatnonzero(cum >= 0.90).max() + 1) / n}


def report(title, got, published, tol=TOL):
    print(f"\n{title}")
    print(f"  {'':<34}{'here':>9}{'paper':>9}")
    ok = True
    for key, want in published.items():
        good = abs(got[key] - want) < tol
        ok &= good
        print(f"  {key:<34}{got[key]:>9.4f}{want:>9.3f}"
              f"{'' if good else '   <-- differs'}")
    return ok


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fasta", type=Path,
                    help="score sequences instead of the bundled embeddings")
    ap.add_argument("--host", default="Homo_sapiens",
                    help="which species head to read (default Homo_sapiens)")
    args = ap.parse_args()

    from herd import models

    if args.fasta:
        from herd import predict_fasta
        print(f"scoring {args.fasta} for {args.host}; "
              f"ESM-2 is downloaded on first use")
        df = predict_fasta(str(args.fasta), host=args.host,
                           model="integrated")
        print(df.to_string(index=False))
        return 0

    z = np.load(DATA / "ibpa_embeddings.npz", allow_pickle=True)
    ids = [str(i) for i in z["ids"]]
    ref = pd.read_csv(DATA / "ibpa_reference_scores.csv").set_index("id")
    y = ref.loc[ids, "y_true"].to_numpy(dtype=int)

    print(f"iBPA: {len(y)} proteins, {int(y.sum())} positives / "
          f"{int((y == 0).sum())} negatives, read through the "
          f"{args.host} head")

    integrated = models.score_integrated(z["X"], args.host)
    individual = models.score_individual(z["X"], args.host)

    delta = np.abs(integrated - ref.loc[ids, "score"].to_numpy(float)).max()
    print(f"\nlargest difference from the scores reported in the paper: "
          f"{delta:.2e}")

    ok = delta < 1e-3
    ok &= report("HERD (integrated)", metrics(y, integrated),
                 PUBLISHED["integrated"])
    ok &= report("HERD (individual, human model)",
                 metrics(y, individual, auprc=False),
                 PUBLISHED["individual"])
    ok &= report("Ranking", ranking(y, integrated), RANKING, TOL_PCT)

    print("\n" + ("everything matches" if ok else "something differs"))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
