"""Check reserved-star peeling and explicit cycles for the orientation lemmas."""

from fractions import Fraction as F
from itertools import combinations, product


def check(ok, message):
    if not (ok):
        raise RuntimeError(message)


def has_cycle(graph, length):
    def go(root, v, seen):
        if len(seen) == length:
            return root in graph[v]
        for w in graph[v]:
            if w > root and w not in seen and go(root, w, seen | {w}):
                return True
        return False

    return any(go(v, v, {v}) for v in graph)


def opposite(k, a, b, overlap):
    left = set(range(a))
    right = {a} | set(range(1, 1 + overlap)) | set(range(a + 1, a + b - overlap))
    check(len(right) == b and 0 not in right and a not in left, "wrong overlap model")
    graph = {v: set() for v in left | right}

    def edge(x, y):
        graph.setdefault(x, set()).add(y)
        graph.setdefault(y, set()).add(x)

    for x in left:
        edge(a, x)
    for y in right:
        edge(0, y)
    for group in (left, right):
        for _ in range(2 * k):
            z = max(graph) + 1
            for x in group:
                edge(z, x)
    return has_cycle(graph, 2 * k)


def orientations():
    cases = [(4, 3, 3, i) for i in range(3)]
    cases += [(5, 4, 3, i) for i in range(3)] + [(5, 4, 4, i) for i in range(4)]
    cases += [(5, 4, 2, 0)]
    for case in cases:
        check(opposite(*case), "opposite directions without certified cycle")
    # The bare overlapping quadruple/pair lemma would be false with overlap one.
    check(not opposite(5, 4, 2, 1), "overlap-one counterexample")
    for m in (4, 5):
        for p in range(1, m):
            for q in range(1, m):
                if p + q <= m:
                    continue
                check(
                    p >= 2
                    and q >= 2
                    and any(2 <= r <= p and 2 <= m + 1 - r <= q for r in range(2, m)),
                    "adjacent-degree splice",
                )
    print(
        "%d overlap types yield the required cycle; overlapping 4-versus-2 counterexample checked"
        % len(cases)
    )


def peeling():
    # Each star consists of two of three distinguished vertices and one of
    # two ordinary vertices. Enumerate all star subsets and the 64 possible
    # assignments of two blue parents to three distinguished vertices.
    possible = [
        frozenset((a, b, c)) for a, b in combinations(range(3), 2) for c in (3, 4)
    ]
    cases = cores = low_blue = low_right = lost_blue = 0
    for parent_code in range(64):
        parents = [
            {u for u in range(2) if (parent_code >> (2 * y + u)) & 1} for y in range(3)
        ]
        for star_code in range(1 << len(possible)):
            stars = [
                s
                for i, s in enumerate(possible)
                if (star_code >> i) & 1 and all(parents[y] for y in s if y < 3)
            ]
            for amin, h in ((1, 1), (2, 2), (3, 2)):
                U = set(range(2))
                Y = set(range(5))
                Z = set(range(len(stars)))
                charged = right_cost = 0
                delta = max([1] + [sum(y in s for s in stars) for y in Y])
                while True:
                    blue = next(
                        (
                            u
                            for u in sorted(U)
                            if sum(u in parents[y] for y in Y if y < 3) < amin
                        ),
                        None,
                    )
                    if blue is not None:
                        low_blue += 1
                        U.remove(blue)
                        continue
                    y = next(
                        (v for v in sorted(Y) if sum(v in stars[z] for z in Z) < h),
                        None,
                    )
                    if y is None:
                        y = next(
                            (v for v in sorted(Y) if v < 3 and not (parents[v] & U)),
                            None,
                        )
                        if y is None:
                            break
                        if parents[y]:
                            charged += 1
                            lost_blue += 1
                    else:
                        low_right += 1
                        right_cost += sum(y in stars[z] for z in Z)
                    Y.remove(y)
                    Z = {z for z in Z if y not in stars[z]}
                check(charged <= 2 * amin and right_cost <= 5 * h, "peeling charges")
                check(
                    len(stars) - len(Z) <= 5 * h + delta * 2 * amin, "total lost stars"
                )
                if Z:
                    cores += 1
                    check(all(stars[z] <= Y for z in Z), "partial star in core")
                    check(
                        all(parents[v] & U for v in Y if v < 3),
                        "working parent in core",
                    )
                cases += 1
    check(
        cores > 0 and low_blue > 0 and low_right > 0 and lost_blue > 0,
        "peeling cause absent",
    )
    print(
        "%d colored peeling tests, %d nonempty cores; all deletion causes exercised"
        % (cases, cores)
    )


def costs():
    # Check the two discounts and the half-rectangle argument by counting paths.
    for marked_half in (0, 1, 2, 3):
        unmarked = 4 * (6 - marked_half)
        check(
            24 - unmarked + F(2, 3) * unmarked <= 20,
            "decagon discount on opposite clean edge",
        )
    check(24 * F(5, 6) == 20, "whole decagon pair")
    for p, q in product(range(1, 4), repeat=2):
        check(
            p * q * F(2, 3) ** (int(p == 3) + int(q == 3)) <= 4,
            "octagon per-pair budget",
        )
    # For the degree-only four-step test, exhaustive pairs of nonempty subsets
    # check the witness lower bound used independently on both sides.
    count = 0
    for d in range(3, 8):
        for x in range(1, 1 << d):
            for y in range(1, 1 << d):
                px = bin(x).count("1")
                py = bin(y).count("1")
                check(bin(x & y).count("1") >= px + py - d, "two-set lower bound")
                count += 1
    print("endpoint budgets and %d witness-intersection bounds checked" % count)


if __name__ == "__main__":
    orientations()
    peeling()
    costs()
