# Examples

## `reproduce_ibpa.py`

Scores a published benchmark and prints the result next to the figures in the
paper, so you can check that your installation gives the same numbers.

```bash
pip install -e ".[examples]"
python examples/reproduce_ibpa.py
```

The `examples` extra is scikit-learn, which the metrics here use. The package
itself does not need it.

Takes a few seconds and needs no GPU: `data/ibpa_embeddings.npz` holds the
ESM-2 embeddings already computed, which is what the model takes as input.

```
iBPA: 246 proteins, 131 positives / 115 negatives, read through the Homo_sapiens head

largest difference from the scores reported in the paper: 4.11e-04

HERD (integrated)
                                         here    paper
  precision                            0.8319    0.832
  recall                               0.7557    0.756
  f1                                   0.7920    0.792
  mcc                                  0.5809    0.581
  auprc                                0.8650    0.865
```

Scores are float32 and were produced on different hardware, so expect
agreement to about `1e-4` rather than to machine precision.

To score your own proteins instead, which is the normal way to use HERD and
which downloads ESM-2 the first time:

```bash
python examples/reproduce_ibpa.py --fasta my_proteins.fasta --host Bos_taurus
```

## The benchmark

The iBPA set of bacterial protective antigens was assembled by Zai et al.
(2025); the sequences are theirs, and their paper is the one to cite for the
set itself. `data/ibpa_reference_scores.csv` is HERD's own output on it, as
reported in our paper.
