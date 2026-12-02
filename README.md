# filtered-collocation-rational-order — verification code and data

Supporting code and data for:

> B. A. ALSawaf, "Stability and A Posteriori Error Bounds for Filtered
> Collocation of Caputo and Abel–Volterra Equations of Rational Order."

This repository is referenced from the manuscript's **Data availability
statement**. It is archived on Zenodo with a permanent DOI:
[10.5281/zenodo.24723492](https://doi.org/10.5281/zenodo.24723492).

## What is, and is not, reproduced here

Please read this section before relying on anything in this repository.
The manuscript's Section 5.3 describes two logically separate things:
(1) a rigorous **a posteriori certificate** built from a ball-arithmetic
enclosure of the Mittag-Leffler function, applied to the Chebyshev
coefficients produced by (2) a **VP-filtered Chebyshev–Lobatto
collocation solver** for the underlying fractional-order Volterra
equation.

**What this repository contains and independently verifies:**

- `src/mittag_leffler_ball.py` — a from-scratch, rigorous ball-arithmetic
  (Arb, via `python-flint`) implementation of the one-parameter
  Mittag-Leffler series $E_\alpha(z) = \sum_j z^j/\Gamma(\alpha j + 1)$,
  following exactly the algorithm described in the manuscript's "Algorithm"
  (Section 5.3, steps 5–6): a decreasing-ratio stopping criterion and a
  rigorous symmetric tail bound once the term is below $2^{-400}$ and the
  term ratio is at most $1/2$.
- `tests/test_table4.py` and `scripts/verify_table4.py` — these
  independently **recompute all 15 rows of Table 4** (both constants,
  $E_\alpha(|\lambda| 2^\alpha)$ of Theorem 5.1(a) and
  $2-E_\alpha(\lambda 2^\alpha)$ of Theorem 5.1(b), for every
  (problem, $\alpha$, $\lambda$) triple) and confirm they match the
  published values. Running `python scripts/verify_table4.py` reproduces
  every number in Table 4 in a few seconds, with a true, machine-checked
  ball enclosure around each one (not just a floating-point estimate).
- `data/table1_*.csv` through `data/table7_*.csv` — the exact numerical
  entries of Tables 1–7 of the manuscript, transcribed literally as
  structured data, for readers who want the raw numbers without
  re-typesetting the PDF.

**What is explicitly *not* reconstructed here, and why:** the
VP-filtered Chebyshev–Lobatto collocation solver itself (the code that
assembles the operator $\mathcal{K}_n$, solves the linear system, and
produces the nodal/Chebyshev coefficients $\widehat{u}_r$ behind Tables
1, 2, 3 and 6) is **not** included. That production code was not shared
with whoever prepared this repository, and it was deliberately not
reverse-engineered from the paper's mathematical description alone:
doing so without the original source risks silently producing a
numerically *different* implementation while appearing to "reproduce"
the paper, which would be worse than not reproducing it at all. If you
are the corresponding author and have the original solver, replacing
this paragraph and adding that code here (with its own tests against
Tables 1, 2, 3 and 6) would close this gap; see "Status and how to
extend this repository" below.

## Repository layout

```
src/mittag_leffler_ball.py   Rigorous Mittag-Leffler ball enclosure (Arb)
tests/test_table4.py         pytest suite reproducing Table 4
scripts/verify_table4.py     Stand-alone script, same checks, human-readable output
data/table*_*.csv            Literal transcription of Tables 1-7 of the manuscript
requirements.txt             python-flint, mpmath, pytest
```

## Reproducing the certificate numbers (Table 4)

```bash
pip install -r requirements.txt
python scripts/verify_table4.py        # human-readable comparison table
python -m pytest tests/ -v             # same checks as automated tests
```

Both report, for every row of Table 4, the independently recomputed
value side by side with the published value, and exit non-zero if any
row disagrees beyond the published rounding (2–3 significant figures).

## Why ball (interval) arithmetic, and the one bug this caught

The Mittag-Leffler series for a negative argument is an alternating
series whose intermediate partial sums can be many orders of magnitude
larger than the final answer (tens of digits of cancellation for the
$|\lambda| = 3$ rows of Table 4). An earlier draft of
`mittag_leffler_ball.py` built the series argument `z` under the
*ambient* (default, 53-bit) Arb precision and only raised the working
precision for the summation itself; because the 53-bit input already
carried a latent rounding error, the final enclosure for exactly the
rows with the most cancellation came out meaninglessly wide. The fix
(construct every intermediate quantity under the full 2400-bit working
precision from the start — see `_z_at_precision` in
`src/mittag_leffler_ball.py`) is called out explicitly in the code and
is the kind of error that only ball arithmetic — as opposed to plain
floating point, which would have silently returned a wrong-looking-fine
but incorrect double — surfaces as an unmistakably too-wide interval
rather than a plausible but wrong number.

## Status and how to extend this repository

This repository was created to satisfy the manuscript's Data
Availability Statement with a real, independently-verifiable artifact
rather than a placeholder. Its current scope is intentionally narrow
and stated above. Natural extensions, if the corresponding author
chooses to add them:

- The VP-filtered Chebyshev–Lobatto collocation solver itself (Tables
  1, 2, 3, 6), with its own unit tests.
- The graded L1 scheme used for Table 7.
- The 165-run full certificate pipeline (Section 5.3, steps 1–4), which
  additionally needs the Chebyshev coefficients of the computed
  solution $\widehat{u}_r$ as input to the residual-bound aggregation;
  `mittag_leffler_ball.py` already supplies the one piece of pipeline
  pipeline (step 5–6) that does not depend on those coefficients.

## License

The code in this repository is released under the MIT License (see
`LICENSE`). The data files (`data/*.csv`) are a literal transcription of
published tables and are provided for convenience; the manuscript
itself is copyright its author and publisher.

## Citation

If you use this code, please cite the manuscript:

> B. A. ALSawaf, "Stability and A Posteriori Error Bounds for Filtered
> Collocation of Caputo and Abel–Volterra Equations of Rational Order,"
> Zenodo, 2026. https://doi.org/10.5281/zenodo.24726400

and, for this repository, the Zenodo record:
[10.5281/zenodo.24723492](https://doi.org/10.5281/zenodo.24723492).
