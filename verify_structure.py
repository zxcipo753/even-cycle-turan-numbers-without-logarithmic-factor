"""Finite structural and coefficient checks for the two-endpoint arguments."""

from collections import deque
from decimal import Decimal as D
from decimal import getcontext
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product

getcontext().prec = 50


def check(ok, message):
    if not (ok):
        raise RuntimeError(message)


def reservations():
    total = 0
    for n, b in ((5, 2), (5, 3), (6, 4)):
        sets = [frozenset(s) for s in combinations(range(n), b)]
        for fam in combinations_with_replacement(sets, 5):
            a, c = max(combinations(fam, 2), key=lambda pair: len(pair[0] & pair[1]))
            red = set(range(n)) - (a | c)
            if a == c:
                red.add(min(a))
            else:
                red.update((min(a - c), min(c - a)))
            check(all(s & red for s in fam), "unreserved middle vertex")
            check(
                len(a - red) == b - 1 and len(c - red) == b - 1, "lost working parent"
            )
            total += 1
    print(
        "maximal-intersection reservation: %d stars with repeated sets allowed" % total
    )


def extension_states():
    # Slots 0 and 1 are distinguished. A fixed-prefix near neighbor is eligible
    # here. All such terminals are subtracted after pooling the extensions.
    count = 0

    def test(d, pred, local, wanted, detour=False):
        nonlocal count
        allslots = set(range(d))
        # With no long neighbor, a vertex outside the local part is eligible.
        check(bool(wanted - local), "short-neighbor extension failed")
        for far in allslots - {pred}:
            # With a long neighbor, every slot except pred and far is fresh.
            ok = bool(wanted - {pred, far})
            if detour and not ok:
                ok = 2 not in (pred, far)
            check(ok, "long-neighbor extension failed")
            count += 1

    for d in range(3, 31):
        high = {0, 1}
        low = set(range(2, d))
        if d == 3:
            test(d, 0, {0}, {1}, True)
            test(d, 2, {0, 2}, high)
        else:
            finish = d - 2 if d >= 5 else 1
            for used in range(finish):
                test(d, 0 if not used else used + 1, {0} | set(range(2, 2 + used)), low)
            test(d, 1 + finish, {0} | set(range(2, 2 + finish)), high)
        for used in range(1, d):
            test(d, used - 1, set(range(used)), set(range(d)))
    print(
        "colored and homogeneous path-extension cases: %d long-neighbor placements"
        % count
    )


def stationary():
    # All simple orientations of all simple labelled graphs on four vertices.
    num = 0
    for code in product(range(3), repeat=6):
        adj = [set() for _ in range(4)]
        out = [set() for _ in range(4)]
        for (u, v), x in zip(combinations(range(4), 2), code):
            if x:
                adj[u].add(v)
                adj[v].add(u)
                if x == 1:
                    out[u].add(v)
                else:
                    out[v].add(u)
        deg = list(map(len, adj))
        edges = sum(deg) // 2
        if not edges:
            continue
        stationary = [F(d, 2 * edges) for d in deg]
        q = [F(len(out[v]), deg[v]) if deg[v] else F(0) for v in range(4)]
        h = [
            sum((1 - q[u] for u in out[v]), F(0)) / deg[v] if deg[v] else F(0)
            for v in range(4)
        ]
        prob = sum(a * b for a, b in zip(stationary, h))
        joint = sum(a * b * b for a, b in zip(stationary, h))
        check(
            prob == sum(a * b * b for a, b in zip(stationary, q)),
            "directed wedge marginal",
        )
        check(joint >= 3 * prob - 1, "two-wedge lower bound")
        full = F(0)
        for a in range(4):
            for b in out[a]:
                for c in adj[b]:
                    if b not in out[c]:
                        continue
                    for d in out[c]:
                        for e in adj[d]:
                            if d in out[e]:
                                full += F(1, 2 * edges * deg[b] * deg[c] * deg[d])
        check(joint == full, "two-wedge conditional independence")
        cut = max(
            sum(
                1
                for u in range(4)
                for v in adj[u]
                if (m >> u) & 1 and not ((m >> v) & 1)
            )
            for m in range(16)
        )
        check(prob <= F(1, 4) + F(cut, 4 * edges), "cut inequality")
        num += 1
    print(
        "stationary inequalities and explicit four-walk sums: %d oriented hosts" % num
    )


def distances(graph, root):
    dist = {root: 0}
    todo = deque([root])
    while todo:
        v = todo.popleft()
        for z in graph[v]:
            if z not in dist:
                dist[z] = dist[v] + 1
                todo.append(z)
    return dist


def example():
    # Incidence graph of PG(2,5) subdivided once, then clone the old vertices.
    p = 5
    pts = [
        v
        for v in product(range(p), repeat=3)
        if any(v) and next(x for x in v if x) == 1
    ]
    n = len(pts)
    base = [set() for _ in range(2 * n)]
    for i, x in enumerate(pts):
        for j, y in enumerate(pts):
            if sum(a * b for a, b in zip(x, y)) % p:
                continue
            z = len(base)
            base.append({i, n + j})
            base[i].add(z)
            base[n + j].add(z)
    girth = len(base) + 1
    for s in range(len(base)):
        ds = {s: 0}
        prev = {s: -1}
        queue = deque([s])
        while queue:
            v = queue.popleft()
            for z in base[v]:
                if z not in ds:
                    ds[z] = ds[v] + 1
                    prev[z] = v
                    queue.append(z)
                elif prev[v] != z and prev[z] != v:
                    girth = min(girth, ds[v] + ds[z] + 1)
    check(girth == 12, "base girth")
    graph = []
    fibers = []
    for v in range(len(base)):
        size = 3 if v < 2 * n else 1
        fibers.append(list(range(len(graph), len(graph) + size)))
        graph.extend(set() for _ in range(size))
    for u in range(2 * n):
        for v in base[u]:
            for c in fibers[u]:
                z = fibers[v][0]
                graph[c].add(z)
                graph[z].add(c)
    check(set(map(len, graph)) == {6}, "regular blow-up")
    tested = {3: 0, 9: 0}
    for u in range(len(base)):
        dist = distances(base, u)
        s = fibers[u][0]
        walks = {s: 1}
        for _ in range(4):
            nxt = {}
            for a, count in walks.items():
                for b in graph[a]:
                    nxt[b] = nxt.get(b, 0) + count
            walks = nxt
        for v, delta in dist.items():
            if delta != 4:
                continue
            expected = 3 if u < 2 * n else 9
            for z in fibers[v]:
                check(walks[z] == expected, "geodesic lift count")
                tested[expected] += 1
    print(
        "regular blow-up: %d vertices, degree 6, base girth %d; lift counts %s"
        % (len(graph), girth, sorted(tested.items()))
    )


def coefficients():
    t = (D(2) / 3).sqrt().sqrt()
    s = 1 - t
    a = 2 * s - 3 * s * s
    bip = D(2).sqrt().sqrt() / (1 + t * t)
    general = (1 / D(2).sqrt() + a * bip / 4) / (1 - s * s - a / 4)
    check(D("0.77316028") < general < D("0.77316029"), "octagon general display")
    check(D("0.65467071") < bip < D("0.65467072"), "octagon bipartite display")
    print("C8 general %.10f, bipartite %.10f" % (general, bip))
    s1 = 1 - (D(5) / 6) ** (D(1) / 5)
    s2 = 1 - (D(2) / 3) ** (D(1) / 5)
    switch = 2 * s2 / (s1 + 2 * s2)
    gen10 = D(20) ** (D(1) / 5) / (2 * (1 - switch * s1))
    bip10 = D(10) ** (D(1) / 5) / (2 * (1 - D(2) * s1 / 3))
    check(
        D("0.93") < gen10 < D("0.944") and D("0.8118") < bip10 < D("0.8119"),
        "decagon weights",
    )
    print("C10 general %.10f, bipartite %.10f, switch %.10f" % (gen10, bip10, switch))
    for k, expected in ((5, 24), (6, 215), (7, 1608), (8, 13818)):
        d = k - 1
        ranks = []
        for j in range(1, k):
            caps = [d, 4 + (2 * k - 3) // j]
            if j >= 3:
                caps.extend((j + d // j, 1 + d // (j if j >= 5 else j - 1)))
            ranks.append(min(caps))
        intervals = {
            (s, t): max(i * min(t, k - i) for i in range(1, s + 1))
            for s in range(1, k)
            for t in range(1, k)
        }
        u = [0, 1, d, intervals[d, d]]
        for length in range(4, k):
            prev = intervals
            intervals = {}
            for s, t in prev:
                cap = min(
                    sum(prev[i, t] for i in ranks[:s]),
                    sum(prev[s, i] for i in ranks[:t]),
                )
                if k >= 6 and length == 4:
                    cap = min(cap, d * d * (d - 2))
                intervals[s, t] = cap
            u.append(intervals[d, d])
        if k == 5:
            u[4] = min(u[4], 16)
        cuts = [u[i] * u[k - i] for i in range(1, k)]
        check(max(cuts) == expected, "two-ended finite recurrence")
        print("k=%d ranks %s, cut products %s, M=%d" % (k, ranks, cuts, expected))
    for k, lower, upper in ((6, 400, 400), (7, 4320, 5184), (8, 60025, 84035)):
        d = k - 1
        u = [0, 1, d, d * (d - 1)] + [
            d ** (j - 4) * d * d * (d - 2) for j in range(4, k)
        ]
        check(
            max(u[s] * u[k - s] for s in range(1, k)) == upper,
            "original local maximum bound",
        )
        widths = {6: (5, 4, 1, 5, 4), 7: (6, 5, 1, 6, 4, 6), 8: (7, 5, 7, 1, 7, 5, 7)}[
            k
        ]
        size = 1
        for w in widths:
            size *= w
        check(size == lower, "ordinary host witness")
        print("original k=%d local interval [%d,%d]" % (k, lower, upper))


if __name__ == "__main__":
    reservations()
    extension_states()
    stationary()
    example()
    coefficients()
