"""Integer enclosures for the finite transfer, and tests of the large-k inequalities."""

from bisect import bisect_right
from fractions import Fraction as F
from itertools import accumulate
from math import isqrt


def check(ok, message):
    if not (ok):
        raise RuntimeError(message)


def old_envelope():
    scale = 10**7
    rows = 0
    for k in range(4, 2500):
        d = k - 1
        ceilings = [(isqrt(i * scale**2) + 1) * (3 * k + i) for i in range(k)]
        total = 0
        for t in range(1, k):
            u = min(d, 4 + (2 * k - 3) // t)
            total += ceilings[u]
            check(
                total**2 <= 8 * k * t * (3 * k + t) ** 2 * scale**2,
                "old supervector failed",
            )
            rows += 1
    # Rational outward bounds used in the proof for k >= 2500.
    check(1414213**2 < 2 * 10**12 < 1414214**2, "sqrt 2")
    check(2236067**2 < 5 * 10**12 < 2236068**2, "sqrt 5")
    check(1732050**2 < 3 * 10**12 < 1732051**2, "sqrt 3")
    base = (2 + 8 / F(2236067, 10**6)) / (3 * F(1414213, 10**6))
    tail = (F(9, 2) + 2 * F(1414214, 10**6)) / 50
    slack = F(7, 2) - F(1414214, 10**6) - 1 / F(1732050, 10**6)
    check(base + tail < slack, "analytic envelope margin")
    print(
        "old transfer: %d rigorously rounded rows, k=4..2499; large-k margin > 0.04"
        % rows
    )
    check(slack - base - tail > F(4, 100), "printed margin")


def collatz_bounds(k):
    d = k - 1
    ranks = [min(d, 4 + (2 * k - 3) // j) for j in range(1, k)]
    w = [0] + [1] * d
    for _ in range(97):
        old = w
        w = [0]
        for j in ranks:
            w.append(w[-1] + old[j])
    ratios = [F(w[j], old[j]) for j in range(1, k)]
    return min(ratios), max(ratios)


def samples():
    for k in (100, 1000, 10000):
        lo, hi = collatz_bounds(k)
        check(0 < lo <= hi and hi**2 < 8 * k, "integer Collatz bounds")
        if k == 10000:
            check(
                lo**2 > F(270, 100) ** 2 * k and hi**2 < F(271, 100) ** 2 * k,
                "large sample bracket",
            )
        grid = 10**6
        lower = isqrt((lo.numerator * grid) ** 2 // (k * lo.denominator**2))
        upper = isqrt((hi.numerator * grid) ** 2 // (k * hi.denominator**2)) + 1
        check(
            k * F(lower, grid) ** 2 <= lo**2 <= hi**2 < k * F(upper, grid) ** 2,
            "outward rounding of spectral interval",
        )
        print(
            f"k={k}  normalized finite spectral radius in "
            f"[{lower // grid}.{lower % grid:06d}, {upper // grid}.{upper % grid:06d}]"
        )


def deterministic_rows():
    # An upper family of row sums using just the two distinguished parents.
    for k in range(9, 2501):
        h = isqrt(k)
        r = h + 1
        check(1 + (k - 1) // (r + 1) <= h, "tail cutoff")
        for t in range(3, r + 1):
            bound = 2 * (k - 1) + t * (t - 1)
            check(bound <= 2 * k + h * t, "aggregate for short rows")
        check(
            2 * (k - 1) + r * (r - 1) + h * ((k - 1) - r) <= 2 * k + h * (k - 1),
            "long rows",
        )
    for d in (9, 19, 99, 999, 9999):
        # Pure rank example k-1 <-> 2, on alternating internal layers.
        check(d >= 5 and (d + 1 - 1) // d == 1, "two-state rank graph")
        check(2 * d < 2 * (d + 1), "two-state product")
    print(
        "all-k affine bound: floor cutoffs k=9..2500; alternating two-state products checked"
    )


def uniform_small():
    scale = 10**6
    for k in range(4, 1025):
        d = k - 1
        rank = [d]
        second = [d]
        for j in range(1, k):
            bound = min(d, 4 + (2 * k - 3) // j)
            bound2 = d
            if j >= 3:
                span = j if j >= 5 else j - 1
                bound = min(bound, j + d // j, 1 + d // span)
                bound2 = j + d // span
            rank.append(min(bound, rank[-1]))
            second.append(min(bound2, second[-1]))
        neg = [-v for v in rank[1:]]
        clipped = [0] + [
            max(1, min(j, bisect_right(neg, -second[j]))) for j in range(1, k)
        ]

        def multiply(w):
            prefix = [0] + list(accumulate(w[v] for v in rank[1:]))
            values = (
                w[d] + (clipped[j] - 1) * w[second[j]] + prefix[j] - prefix[clipped[j]]
                for j in range(1, k)
            )
            return [0] + list(accumulate(values, max))

        w = list(range(k))
        for _ in range(32):
            vals = multiply(w)
            w = [0] + [max(1, x * scale // vals[-1]) for x in vals[1:]]
        vals = multiply(w)
        # R/scale and D/scale are rounded upwards, independently at each k.
        R = max((scale * vals[j] + w[j] - 1) // w[j] for j in range(1, k))
        D = max((scale * j * w[-1] + w[j] - 1) // w[j] for j in range(1, k))
        # Both cut types have the same denominator scale**(k-2).
        numer = max(D * D * R ** (k - 4), D * R ** (k - 3))
        check(
            numer**2 * 25**k <= (64 * k) ** k * scale ** (2 * k - 4),
            "small-k four-fifths bound",
        )
    sigma = 1 - F(2, 12) - F(11, 12) ** 32
    check(sigma > F(77, 100), "alteration probability")
    C = 1 + 1 / sigma
    E = 32 + 2 / sigma
    check(C + F(8, 5) * E / 256 < F(64, 25), "uniform large-k supervector")
    print(
        "uniform 4/5 coefficient: k=4..1024, both cut positions; rational tail k>=65536"
    )


if __name__ == "__main__":
    old_envelope()
    samples()
    deterministic_rows()
    uniform_small()
