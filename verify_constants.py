"""Integer certificates for layered path bounds. Standard library, Python 3.8+."""
from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction
from itertools import accumulate, combinations, permutations, product
from math import factorial, isqrt

getcontext().prec = 65
D = Decimal


def check(condition, message):
    if not (condition):
        raise RuntimeError(message)


def dec(x):
    x = Fraction(x)
    return D(x.numerator) / D(x.denominator)


def root(x, k):
    return (dec(x).ln() / k).exp()


def abstract_examples():
    for k, expected in zip(range(4, 9), (9, 64, 625, 7776, 117649)):
        d = k - 1
        cut = (k - 2) // 2
        layers = [range(1) if i == cut else range(d) for i in range(k - 1)]
        codes = set()
        for path in product(*layers):
            colors = tuple((v - u) % d for u, v in zip(path, path[1:]))
            check(colors not in codes, "two paths with identical matching colors")
            codes.add(colors)
        check(len(codes) == expected == d ** (k - 2), "abstract extremum")
        print("abstract k=%d d=%d distinct paths = distinct color strings = %d" %
              (k, d, len(codes)))
    # An arbitrary subfamily need not be closed under switching. On [2]^4
    # all such families can be tested directly by pairing complementary words.
    complement = [15 ^ word for word in range(16)]
    best = legal = 0
    for mask in range(1 << 16):
        if any((mask >> i) & (mask >> complement[i]) & 1 for i in range(8)):
            continue
        legal += 1
        best = max(best, bin(mask).count("1"))
    check((legal, best) == (3 ** 8, 8), "arbitrary binary tuple families")
    print("all 65536 subfamilies of [2]^4: %d intersecting, maximum %d" % (legal, best))


def three_edge_blocks():
    # Enumerate Hamiltonian cycles on d+1 vertices per side with the two
    # terminals nonadjacent. Store just the edge requirement on the inner d by d square.
    for d in (3, 4):
        patterns = set()
        for xs in permutations(range(1, d + 1)):
            around = (0,) + xs
            for ys in permutations(range(d + 1)):
                bits = 0
                for i, y in enumerate(ys):
                    x, z = around[i], around[(i + 1) % (d + 1)]
                    if y == 0 and (x == 0 or z == 0):
                        break
                    if y:
                        for v in (x, z):
                            if v:
                                bits |= 1 << ((v - 1) * d + y - 1)
                else:
                    patterns.add(bits)
        # Upward closure on edge masks, independent of the matching proof.
        seen = bytearray(1 << (d * d))
        for mask in patterns:
            seen[mask] = 1
        for bit in range(d * d):
            step = 1 << bit
            for i in range(0, len(seen), step * 2):
                for j in range(i, i + step):
                    if seen[j]:
                        seen[j + step] = 1
        count = Counter(bin(i).count("1") for i in range(len(seen)) if not seen[i])
        check(max(count) == d * (d - 1), "3-edge block optimum")
        print("three-edge blocks d=%d: %d masks, %d avoid C%d, maximum %d" %
              (d, len(seen), sum(count.values()), 2 * (d + 1), max(count)))


def near_complete_masks():
    def has_spanning_cycle(adj):
        def extend(v, unused):
            if not unused:
                return 0 in adj[v]
            return any(extend(w, unused - {w}) for w in adj[v] & unused)
        return extend(0, set(range(1, len(adj))))

    for d, expected in ((2, 5), (3, 46), (4, 697), (5, 15276)):
        n = 2 * d + 2
        template = [set() for _ in range(n)]
        left = list(range(1, d + 1))
        right = list(range(d + 1, n - 1))
        inner = list(product(left, right))
        for u, v in inner + [(0, x) for x in left] + [(y, n - 1) for y in right]:
            template[u].add(v)
            template[v].add(u)
        tested = 0
        for size in range(d):
            for removed in combinations(inner, size):
                adj = [neighbors.copy() for neighbors in template]
                for u, v in removed:
                    adj[u].remove(v)
                    adj[v].remove(u)
                check(has_spanning_cycle(adj), ("missing edges", d, removed))
                tested += 1
        check(tested == expected, "near-complete census size")
        print("near-complete d=%d: a spanning cycle in all %d masks" % (d, tested))


def terminal_recurrence():
    ratios = (Fraction(1), Fraction(101, 100), Fraction(3, 2), Fraction(2), Fraction(15))
    for degree in range(3, 65):
        factors = [Fraction(degree - max(i, 2), degree) for i in range(1, degree)]
        product_numerator = 1
        for g in factors:
            product_numerator *= degree * g
        check(product_numerator == (degree - 2) * factorial(degree - 2), "terminal product")
        for ratio in ratios:
            leading = 2 * (ratio * degree)**(degree - 1)
            loss = Fraction(1)
            for g in factors:
                leading *= g / ratio
                loss = 1 + loss * g / ratio
            check(leading == 2 * product_numerator and leading > loss, "terminal positivity")
            if degree == 3:
                check(loss <= Fraction(13, 9), "three-step loss")
            else:
                check(loss <= degree < leading, "longer extension loss")
    print("trilayer terminal recurrence: D=3..64, five rational ratios; boundary margin 5k/9")


def transfer(k, use_block=False):
    d = k - 1
    ranks = [min(d, 4 + (2 * k - 3) // j) for j in range(1, k)]

    def multiply(weights):
        return [0] + list(accumulate(weights[t] for t in ranks))

    for j, largest in enumerate(ranks, 1):
        check(largest <= 4 or (largest - 4) * j < 2 * k - 2, "tail inequality")
        check(largest == d or (largest + 1 - 4) * j >= 2 * k - 2, "sharp rank cap")

    if k <= 100:
        weights = list(range(k))
        upper = [0, 1]
        for length in range(2, k):
            if use_block and length >= 3:
                cap = d ** (length - 2) * (d - 1)
                weights = [min(value, cap) for value in weights]
            upper.append(weights[d])
            weights = multiply(weights)
        cuts = [upper[s] * upper[k - s] for s in range(1, k)]
        if use_block and 4 <= k <= 8:
            exact = {4: 9, 5: 48, 6: 500, 7: 6300, 8: 83664}
            check(max(cuts) == exact[k], "finite multiplicity")
            if k == 7:
                check(cuts == [6150, 6300, 5400, 5400, 6300, 6150], "cut products")
        return D(max(cuts)).ln() / k

    # Positive integer test vector. The certificate is verified pointwise in
    # integer arithmetic. Only the final conversion to a decimal is rounded.
    weights = [0] + [1] * d
    for _ in range(32):
        weights = multiply(weights)
    image = multiply(weights)
    rho = max(Fraction(image[t], weights[t]) for t in range(1, k))
    scale = max(Fraction(t, weights[t]) for t in range(1, k))
    for t in range(1, k):
        check(image[t] * rho.denominator <= weights[t] * rho.numerator, "weighted transfer certificate")
        check(scale.numerator * weights[t] >= t * scale.denominator, "initial weights")
    C = scale * weights[d]
    check(C >= d >= rho, "two possible positions of a cut")
    print("k=%d integer transfer test vector: %d rows, rho=%.9f, C=%.1f" % (k, d, dec(rho), dec(C)))
    return (2 * dec(C).ln() + (k - 4) * dec(rho).ln()) / k


def algebra():
    for k in range(4, 501):
        d = k - 1
        beta = Fraction(1, d)
        gap = Fraction(1, k * k * d * d)
        check((k - beta) * (Fraction(1, k) + d * gap) == 1 - gap, "weighted pruning balance")
        raw_gap = Fraction(1, k * (1 + d * d))
        check(d * (Fraction(1, k) + d * raw_gap) == 1 - raw_gap, "ordinary pruning balance")
        for loss in (beta, Fraction(1)):
            eta = loss / (k * ((k - loss) * d + k + 2))
            exp = (k - loss) * (Fraction(1, k) + d * eta) - k * (Fraction(1, k) - eta)
            check(exp == -2 * eta, "stationary probability error")
            p = 1 + Fraction(1, k)
            check(Fraction(1, k) + (k - loss)/k == p - loss/k, "maximizing-subgraph error")
            check(p - loss/k >= 1, "monotone error penalty")
        for n in (1, 2, 11, 128, 1000000):
            check((n-1)**(k+1) <= (n-1)**k * n, "one-vertex degree increment")
        for B in range(5, k):
            threshold = (2 * k - 2 + B - 5) // (B - 4)
            check((threshold - 1) * (B - 4) < 2 * k - 2 <= threshold * (B - 4), "ceiling")
            if threshold <= d:
                check(beta * (threshold - 1) <= 1 - beta, "exception exponent")
    # asinh(sqrt(2)) = atanh(sqrt(2/3)). Bound the positive power
    # series and its geometric tail using rationals before squaring.
    ratio = Fraction(2, 3)
    terms = 100
    partial = sum(ratio**j / (2*j+1) for j in range(terms))
    remainder = ratio**terms / ((2*terms+1)*(1-ratio))
    integral_lower = Fraction(3595705577563, 10**12)
    integral_upper = Fraction(3595705577564, 10**12)
    check(integral_lower**2 < 6*(1+partial/3)**2, "lower integral certificate")
    check(6*(1+(partial+remainder)/3)**2 < integral_upper**2, "upper integral certificate")
    # Independent exact integer upper bounds on sum sqrt(r_j)/sqrt(t).
    scale = 10 ** 10
    for k in (4, 5, 6, 7, 8, 10, 20, 100, 10000):
        running = 0
        for j in range(1, k):
            cap = min(k - 1, 4 + (2 * k - 3) // j)
            running += isqrt(cap * scale ** 2) + 1
            check(running**2 * integral_upper.denominator**2
                  < integral_upper.numerator**2 * k * j * scale**2,
                  "uniform square-root transfer")
    print("exact pruning and entropy exponent identities k=4..500; square-root envelopes through k=10000")
    print("maximizing-subgraph error checked for both losses through k=500")
    print("rational series certificate: 3.595705577563 < transfer integral < 3.595705577564")


def table():
    print("k      raw     3-step    transfer     best    bipartite    Pikhurko   BJ(log_e)       He")
    for k in (4, 5, 6, 7, 8, 10, 20, 100, 10000):
        d = k - 1
        raw = (D(d).ln() * (k - 2) / k).exp() / 2
        block = raw if k == 4 else ((D(d).ln() * (k - 3) + D(d - 1).ln()) / k).exp() / 2
        weighted = transfer(k).exp() / 2
        best = min(block, weighted)
        if k <= 100:
            best = min(best, transfer(k, use_block=True).exp() / 2)
        if k == 4:
            t = root(Fraction(2, 3), 4)
            s = 1-t
            bip = root(3, 4) / (1+t)
            best = (2*root(6, 4) + s*bip) / (4-s)
            first_holder = root(6, 4)/(1+t)
            check(bip < best < first_holder < root(54, 8)/2, "successive octagon bounds")
        else:
            bip = best / root(2, k)
        he = 16 * (5 * k * D(k).ln()).sqrt()
        bj = 80 * D(k).sqrt() * D(k).ln()
        check(best < D(d) / 2 and best < he, "comparison")
        print("%5d %8.4f %9.4f %10.4f %9.4f %11.4f %10d %11.4f %10.4f" %
              (k, raw, block, weighted, best, bip, d, bj, he))
    for k in (2500, 12027, 12028):
        win = D(k - 1) ** 2 > 1280 * k * D(k).ln()
        check(win == (k == 12028), "He / Pikhurko crossover")
    integral_constant = (D(6).sqrt() + (D(2).sqrt() + D(3).sqrt()).ln()) / 2
    print("integral coefficient / sqrt(k) = %.12f; He first below Pikhurko at k=12028" % integral_constant)


if __name__ == "__main__":
    abstract_examples()
    three_edge_blocks()
    near_complete_masks()
    terminal_recurrence()
    algebra()
    table()
