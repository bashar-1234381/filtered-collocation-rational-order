"""
Rigorous ball-arithmetic enclosure of the one-parameter Mittag-Leffler
function E_alpha(z) = sum_{j=0}^infty z^j / Gamma(alpha*j + 1), for
rational alpha in (0, 2) and real z, following exactly the algorithm
described in Section 5.3 ("Algorithm", steps 5-6) of:

    B. A. ALSawaf, "Stability and A Posteriori Error Bounds for Filtered
    Collocation of Caputo and Abel-Volterra Equations of Rational Order."

This module reproduces, independently, the two scalar constants of
Table 4 of that paper:

    E_alpha(|lambda| * 2^alpha)          (Theorem 5.1(a))
    2 - E_alpha(lambda * 2^alpha)         (Theorem 5.1(b))

for every (problem, alpha, lambda) triple listed in Table 4, and is
unit-tested against the published values in tests/test_table4.py.

HONESTY NOTE (read before relying on this file for anything beyond
Table 4): this module reconstructs the Mittag-Leffler enclosure
exactly as the algorithm is described in the manuscript's prose. It
does NOT reconstruct the manuscript's full VP-filtered collocation
solver (the code that produces the solved nodal coefficients u_r
behind Tables 1, 2, 3 and 6) -- that production code was not shared
with the author of this upload and was not reverse-engineered here,
because doing so from the paper's description alone, without the
original source, could silently introduce an inconsistent
implementation. See README.md, section "What is, and is not,
reproduced here" for the full, explicit scope statement.

Dependencies: python-flint (Arb bindings). Working precision and
truncation parameters match the paper: 2400 bits, truncation index
J = 200 (used as a cap; the series in practice terminates earlier
via the tail criterion below, exactly as the paper's step 5
describes).
"""
from __future__ import annotations

from fractions import Fraction
from flint import ctx, arb


# Working precision in bits, as stated in the manuscript (Section 5.3,
# "Algorithm"): "balls ... at a working precision of 2400 bits".
WORKING_PRECISION_BITS = 2400

# Truncation index cap J. The manuscript states a nominal value of 200 for
# the problem instances it tunes the algorithm to (where z is at most of
# order 2^alpha * 3). For the larger |lambda| * 2^alpha values appearing in
# Table 4 (up to |lambda| = 3), the term magnitude peaks around j ~ 150-200
# before decaying (consistent with the manuscript's own J = 200), so this
# cap is raised modestly as a safety margin rather than left exactly at the
# manuscript's nominal value.
TRUNCATION_INDEX_CAP = 2000

# Tail-bound threshold: once the term is below 2^-400 (and the ratio
# of successive terms is <= 1/2), the paper bounds the tail by twice
# the last computed term and adds it as a symmetric radius.
TAIL_TERM_THRESHOLD_EXPONENT = -400


def mittag_leffler_ball(alpha: Fraction, z, prec_bits: int = WORKING_PRECISION_BITS,
                         j_cap: int = TRUNCATION_INDEX_CAP):
    """Rigorous ball enclosure of E_alpha(z).

    Parameters
    ----------
    alpha : Fraction
        Rational order, 0 < alpha < 2 (the paper only needs alpha in
        {1/3, 2/3, 3/4}, but the series and the termwise monotonicity
        argument used to justify the tail bound hold whenever alpha > 0).
    z : real number (float, int, Fraction, or arb)
        Argument of the Mittag-Leffler function.
    prec_bits : int
        Working precision, in bits, for the underlying Arb balls.
    j_cap : int
        Hard cap on the number of series terms (safety net only; the
        tail criterion below almost always stops far earlier).

    Returns
    -------
    flint.arb
        A ball whose midpoint is the partial sum up to the term where
        the tail criterion fires, and whose radius is >= the true
        tail, so the returned ball is guaranteed to contain E_alpha(z).

    Raises
    ------
    RuntimeError
        If the tail criterion does not fire within j_cap terms (this
        does not happen for the parameter ranges used in the paper,
        but is checked rather than silently truncated).
    """
    old_prec = ctx.prec
    try:
        ctx.prec = prec_bits
        alpha_b = arb(alpha.numerator) / arb(alpha.denominator)
        z_b = arb(z)

        total = arb(0)
        term = arb(1)  # j = 0 term: z^0 / Gamma(1) = 1
        j = 0
        half = arb(1) / 2
        threshold = arb(2) ** TAIL_TERM_THRESHOLD_EXPONENT

        while j <= j_cap:
            total += term
            # Ratio |t_{j+1}/t_j| = |z| * Gamma(alpha*j+1)/Gamma(alpha*j+alpha+1),
            # which the paper proves is decreasing in j (since
            # Gamma(x)/Gamma(x+alpha) is decreasing: the digamma function
            # psi is increasing). We recompute it directly rather than
            # relying on monotonicity to decide when to stop; monotonicity
            # only justifies that, once small, it stays small.
            gx = alpha_b * j + 1
            ratio = abs(z_b) * flint_gamma(gx) / flint_gamma(gx + alpha_b)

            term_abs = abs(term)
            if term_abs < threshold and ratio <= half:
                tail_bound = 2 * term_abs
                result = total
                result = result + arb(0, tail_bound)  # add symmetric radius
                return result

            # Next term: t_{j+1} = t_j * z / (Gamma(alpha*(j+1)+1)/Gamma(alpha*j+1))
            #           = t_j * z * Gamma(alpha*j+1)/Gamma(alpha*(j+1)+1)
            term = term * z_b * flint_gamma(gx) / flint_gamma(gx + alpha_b)
            j += 1

        raise RuntimeError(
            f"Mittag-Leffler series for alpha={alpha}, z={z} did not satisfy "
            f"the tail criterion within {j_cap} terms; increase j_cap."
        )
    finally:
        ctx.prec = old_prec


def flint_gamma(x: arb) -> arb:
    """Thin wrapper so the intent (Gamma function) is named at call sites."""
    return x.gamma()


def _z_at_precision(alpha: Fraction, lam, prec_bits: int, take_abs: bool):
    """Construct lam * 2^alpha (or |lam| * 2^alpha) AT the working precision.

    This helper exists to avoid a specific, easy-to-make bug: an arb value
    built under the *ambient* (often default, 53-bit) precision keeps that
    coarse precision baked into its internal representation even if the
    working precision is raised afterwards for later operations. Since the
    Mittag-Leffler series for a negative argument is an alternating series
    with genuine (if modest, ~20-30 decimal digit) cancellation, an input
    `z` built at only 53 bits is not accurate enough, and the final ball's
    radius reflects that latent error rather than any true precision
    shortfall of the series method itself.
    """
    old_prec = ctx.prec
    try:
        ctx.prec = prec_bits
        two_alpha = arb(2) ** (arb(alpha.numerator) / arb(alpha.denominator))
        lam_b = arb(lam)
        if take_abs:
            lam_b = abs(lam_b)
        return lam_b * two_alpha
    finally:
        ctx.prec = old_prec


def E_alpha_abs_lambda_2_alpha(alpha: Fraction, lam, prec_bits: int = WORKING_PRECISION_BITS):
    """Theorem 5.1(a) constant: E_alpha(|lambda| * 2^alpha)."""
    z = _z_at_precision(alpha, lam, prec_bits, take_abs=True)
    return mittag_leffler_ball(alpha, z, prec_bits=prec_bits)


def two_minus_E_alpha_lambda_2_alpha(alpha: Fraction, lam, prec_bits: int = WORKING_PRECISION_BITS):
    """Theorem 5.1(b) constant: 2 - E_alpha(lambda * 2^alpha)."""
    z = _z_at_precision(alpha, lam, prec_bits, take_abs=False)
    old_prec = ctx.prec
    try:
        ctx.prec = prec_bits
        return 2 - mittag_leffler_ball(alpha, z, prec_bits=prec_bits)
    finally:
        ctx.prec = old_prec
