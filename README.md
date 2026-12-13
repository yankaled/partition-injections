# Two injections for partitions with parts separated by parity

[Manuscript](injections.pdf) · [LaTeX](injections.tex) · [Report a correction](https://github.com/yankaled/partition-injections/issues/new)

A partition writes an integer as a sum of positive integers, ignoring order. Here every part of one parity must be smaller than every part of the other parity. Either class may be empty.

The two maps preserve the sum and send distinct inputs to distinct outputs. The last column lists all sizes at which the two counts agree.

| Input | Output | Equal counts |
| --- | --- | --- |
| Even parts below distinct odd parts | Distinct even parts below odd parts | 0, 1, 4 |
| Even parts below odd parts | Odd parts below distinct even parts | 0, 1, 2, 4 |

## Construction

[Fan and Xia, §4](https://arxiv.org/pdf/2511.22808#page=11) ask for combinatorial proofs of their comparisons (1.2) and (1.3). The first map removes an odd staircase and pairs square weights with triangular numbers. The second encodes the number of odd parts by ranking sums of a square and a triangular number. Section 5 works through size 20.

## Reproduction

The forward and inverse tests cover 85,421 inputs for the first map and 247,329 for the second. The index lemma uses an exact calculation for indices 0 through 1,023. The general argument appears in the paper.

Run from the repository root with Python 3.11 or later and assertions enabled.

```sh
python3 check.py 60
python3 inverse.py
```

Build with a current TeX Live installation and latexmk.

```sh
latexmk -pdf -halt-on-error injections.tex
```

## Acknowledgment and citation

This work was developed with assistance from OpenAI Codex (GPT-6.3 Astra). Corrections are welcome.

[*Two injections for partitions with parts separated by parity*](https://github.com/yankaled/partition-injections/tree/v1.0.0). Research manuscript, version 1.0.0, 13 December 2026.
