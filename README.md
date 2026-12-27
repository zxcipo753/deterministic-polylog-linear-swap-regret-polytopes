# Constant Linear Swap Regret in Polyhedral Self-Play with Bounded-Height Feedback

Peiwei Wu and Qian Peng  
December 27, 2026  
Corresponding author: Peiwei Wu (wupeiwei@zxcipo753.org)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Finite rational examples](verify.py)

## Result

Players have compact rational polytopes given by inequalities and normalized multi-affine losses. They start together, know their indices and a common size bound, and see their own full-information loss vectors at current rational plays to requested precision. They deliberately convey information through played strategies. Every such round counts.

* With a known polynomial bit bound on rational vertex feedback differences, cumulative regret against a single affine self-map on any time interval, working memory and worst-case bit work per round are polynomial in the description size alone.
* With general polynomial-time precision access, prefix regret, storage and work per round are polynomial in description size and the logarithm of the horizon.

The construction is deterministic and horizon-free. The bounds concern self-play. They do not cover anonymous play, adversarial opponents, a signaling ban or pure-outcome samples. The precision obstruction in Section 7 assumes that precision must be paid for in the current round.

## Reading guide

Theorem 2 constructs private step plans. Section 2 shows how to execute them using a common finite counter and local residues. Sections 3–6 prove Theorem 2, including the prescribed-mass LP, private interpolation, ordered switches and the protocol for reusing earlier plans.

The comparison is with [Pollatos and Marchesi](https://arxiv.org/abs/2611.33081) under the indexed interpretation of uncoupled updates. The local search builds on [Farina and Pipis](https://papers.neurips.cc/paper_files/paper/2024/hash/07e5845260f6f1e22c9b4e1471493056-Abstract-Conference.html).

## Reproduction

Use a current TeX Live installation with pdfLaTeX, Latin Modern, AMS packages, geometry, booktabs, microtype and hyperref. The bibliography is inline. Run from the manuscript directory.

```sh
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
python3 verify.py
```

The script uses only the Python standard library and requires assertions enabled. Tested with Python 3.13.5. The final line begins with PASS upon success.

## What is checked

* `purification`, `master_example` and `safe_grid` test interval-map fixed points, vertex replacement, a small basic allocation and rational separation.
* `curve_tests`, `noisy_interpolation` and `hybrids` test rational reconstruction, explicit feasible pairs under noise, ordered switches, two discovery passes and cleared bivariate interpolation.
* `LocalSchedule`, `finite_schedule` and `all_windows` test local comparisons on overlapping private lists, large counter jumps and the three-player plan of Section 6.3. For the example a 7,680-round period returns to the initial state with nonpositive drift for all 12 extreme individual deviations. Two periods cover the maximum window gain, including windows crossing a period boundary.
* `oracle_check` tests selected hidden-sign instances. Other routines illustrate auxiliary determinant, sensitivity, segment-test, relay and classical binary discrepancy calculations. These auxiliary constructions are separate from the final scheduling and ordered-switch proofs.

These are finite checks. The script does not implement general noisy LP recovery, ellipsoid search, or the entire distributed protocol. The arbitrary-dimensional results and bit bounds are analytic.
