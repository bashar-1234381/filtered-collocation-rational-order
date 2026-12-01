"""
Independent reproduction of every numerical entry in Table 4 of:

    B. A. ALSawaf, "Stability and A Posteriori Error Bounds for Filtered
    Collocation of Caputo and Abel-Volterra Equations of Rational Order."

Table 4 lists, for each of 15 (problem, alpha, lambda) combinations, two
constants:

  * E_alpha(|lambda| * 2^alpha)         -- Theorem 5.1(a)
  * 2 - E_alpha(lambda * 2^alpha)       -- Theorem 5.1(b)

Both constants depend only on (alpha, lambda), not on the problem label,
so there are 9 distinct (alpha, lambda) pairs across the 15 rows and this
file tests all 9 of each.

Run with:  python -m pytest tests/test_table4.py -v
"""
import sys
from pathlib import Path
from fractions import Fraction

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from mittag_leffler_ball import (
    E_alpha_abs_lambda_2_alpha,
    two_minus_E_alpha_lambda_2_alpha,
)

# (alpha, lambda, published value, relative tolerance for the comparison)
# Published values are read off Table 4 of the manuscript, which rounds to
# 2-3 significant figures (or scientific notation for large magnitudes);
# the tolerance accounts for that rounding, not for any slack in our own
# enclosure (which carries its own, far tighter, rigorous ball radius --
# see the assertions on ball radius below).
TABLE4_PART_A = [
    # alpha,        lambda, published E_alpha(|lambda| 2^alpha)
    (Fraction(1, 3), 0.5, 2.65),
    (Fraction(2, 3), 0.5, 2.81),
    (Fraction(3, 4), 0.5, 2.80),
    (Fraction(1, 3), 2, 2.67e7),
    (Fraction(2, 3), 2, 429),
    (Fraction(3, 4), 2, 206),
    (Fraction(1, 3), 3, 8.49e23),
    (Fraction(2, 3), 3, 4.89e4),
    (Fraction(3, 4), 3, 7640),
]

TABLE4_PART_B = [
    # alpha,        lambda, published 2 - E_alpha(lambda 2^alpha)
    (Fraction(1, 3), -0.5, 1.428),
    (Fraction(2, 3), -0.5, 1.527),
    (Fraction(3, 4), -0.5, 1.553),
    (Fraction(1, 3), -2, 1.762),
    (Fraction(2, 3), -2, 1.863),
    (Fraction(3, 4), -2, 1.890),
    (Fraction(1, 3), -3, 1.830),
    (Fraction(2, 3), -3, 1.912),
    (Fraction(3, 4), -3, 1.933),
]

# Table 4 values are given to 2-3 significant figures (3 for the "1.xxx"
# values, fewer for the large-magnitude ones); 1% relative tolerance is
# comfortably inside that rounding.
PUBLISHED_ROUNDING_TOLERANCE = 0.01


def test_theorem_5_1_a_matches_table4():
    for alpha, lam, published in TABLE4_PART_A:
        ball = E_alpha_abs_lambda_2_alpha(alpha, lam)
        mid = float(ball.mid())
        rel_err = abs(mid - published) / published
        assert rel_err < PUBLISHED_ROUNDING_TOLERANCE, (
            f"alpha={alpha}, lambda={lam}: computed {mid} vs published {published} "
            f"(rel. err {rel_err:.2e})"
        )
        # The enclosure itself must be rigorous and tight (far tighter than
        # the published-rounding tolerance above): this is a correctness
        # check on OUR ball, not a repeat of the comparison with the paper.
        rel_radius = float(ball.rad()) / abs(mid) if mid != 0 else float(ball.rad())
        assert rel_radius < 1e-6, (
            f"alpha={alpha}, lambda={lam}: enclosure too wide, relative radius {rel_radius:.3e}"
        )


def test_theorem_5_1_b_matches_table4():
    for alpha, lam, published in TABLE4_PART_B:
        ball = two_minus_E_alpha_lambda_2_alpha(alpha, lam)
        mid = float(ball.mid())
        rel_err = abs(mid - published) / published
        assert rel_err < PUBLISHED_ROUNDING_TOLERANCE, (
            f"alpha={alpha}, lambda={lam}: computed {mid} vs published {published} "
            f"(rel. err {rel_err:.2e})"
        )
        rel_radius = float(ball.rad()) / abs(mid) if mid != 0 else float(ball.rad())
        assert rel_radius < 1e-6, (
            f"alpha={alpha}, lambda={lam}: enclosure too wide, relative radius {rel_radius:.3e}"
        )


if __name__ == "__main__":
    # Allow running as a plain script (no pytest) for a quick manual check.
    test_theorem_5_1_a_matches_table4()
    test_theorem_5_1_b_matches_table4()
    print("All Table 4 constants reproduced within published rounding.")
