"""Test threshold deletion independently of the analytic theta embedding theorem."""
from collections import Counter
from itertools import product
from math import ceil, log, prod
from random import Random


def check(condition, message):
    if not (condition):
        raise RuntimeError(message)


def prune(left, right, A, B, C, D):
    # left and right are the neighbors of each middle vertex, on the two sides.
    first = set().union(*left) if left else set()
    last = set().union(*right) if right else set()
    middle = {y for y in range(len(left)) if len(left[y]) >= B}
    initial_middle = middle.copy()
    exceptions = set()
    causes = Counter()
    maximum = max((len(s) for s in right), default=0)
    initial_first = len(first)
    while first or middle or last:
        for z in sorted(last):
            if sum(z in right[y] for y in middle) < D:
                last.remove(z)
                causes["right"] += 1
                break
        else:
            for y in sorted(middle):
                by_left = len(left[y] & first) < B
                by_right = len(right[y] & last) < C
                if by_left or by_right:
                    exceptions.update((y, z) for z in right[y] & last)
                    middle.remove(y)
                    causes["middle-left" if by_left else "middle-right"] += 1
                    break
            else:
                for x in sorted(first):
                    if sum(x in left[y] for y in middle) < A:
                        first.remove(x)
                        causes["left"] += 1
                        break
                else:
                    check(all(len(left[y] & first) >= B and len(right[y] & last) >= C for y in middle), "core middle degrees")
                    check(all(sum(x in left[y] for y in middle) >= A for x in first), "core first degrees")
                    check(all(sum(z in right[y] for y in middle) >= D for z in last), "core last degrees")
                    return None, causes
                continue
            continue
        continue
    check(len(exceptions) <= A * initial_first * maximum + C * len(initial_middle), "deletion charges")
    for z in set().union(*right):
        check(sum(z in right[y] and (y, z) not in exceptions for y in initial_middle) < D, "surviving tail")
    return exceptions, causes


def small_triples():
    cases = cores = 0
    causes = Counter()
    for masks in product(range(8), repeat=4):
        rows = [{j for j in range(3) if mask >> j & 1} for mask in masks]
        for A, B, C, D in ((2, 1, 1, 2), (1, 2, 2, 1), (2, 2, 2, 2)):
            deleted, counts = prune(rows[:2], rows[2:], A, B, C, D)
            # Independent enumeration of every nonempty middle subset. The
            # maximal qualifying outer sets are sufficient for each choice.
            exists = False
            for chosen in ({0}, {1}, {0, 1}):
                first = {x for x in range(3) if sum(x in rows[y] for y in chosen) >= A}
                last = {z for z in range(3) if sum(z in rows[y+2] for y in chosen) >= D}
                if all(len(rows[y] & first) >= B and len(rows[y+2] & last) >= C for y in chosen):
                    exists = True
            check((deleted is None) == exists, "exhaustive core search")
            cores += exists
            causes.update(counts)
            cases += 1
    check(all(causes[t] for t in ("left", "right", "middle-left", "middle-right")), "exercise all charges")
    print("all 4096 labelled 3-by-2-by-3 trilayers, %d threshold tests, %d nonempty cores" % (cases, cores))
    print("peeling events", sorted(causes.items()))


def layered(widths):
    vertices = []
    for width in widths:
        start = sum(map(len, vertices))
        vertices.append(list(range(start, start + width)))
    adj = [set() for _ in range(sum(widths))]
    for near, far in zip(vertices, vertices[1:]):
        for u in near:
            for v in far:
                adj[u].add(v)
                adj[v].add(u)
    return adj, vertices


def frozen_parents(adj, root, k):
    n = len(adj)
    layers = [{root}]
    seen = {root}
    for _ in range(k):
        layer = set().union(*(adj[u] for u in layers[-1])) - seen
        seen.update(layer)
        layers.append(layer)
    parents = [set() for _ in adj]
    for v in layers[1]:
        parents[v].add(root)
    for i in range(1, k):
        near, far = layers[i].copy(), layers[i + 1].copy()
        while near or far:
            possible = [z for z in far if len(adj[z] & near) < k]
            if possible:
                z = min(possible)
                parents[z] = adj[z] & near
                far.remove(z)
                continue
            possible = [y for y in near if len(adj[y] & far) < k]
            check(possible, "layer degeneracy")
            near.remove(min(possible))
    return layers, parents


def ceiling_power(value, num, den):
    lower, upper = 0, value + 1
    while upper - lower > 1:
        middle = (lower + upper) // 2
        if middle ** den >= value ** num:
            upper = middle
        else:
            lower = middle
    return upper


def rooted_test(adj, root, k, return_layers=False):
    d = k - 1
    maximum = max(map(len, adj))
    layers, parents = frozen_parents(adj, root, k)
    original = list(map(len, parents))
    selected = [p.copy() for p in parents]
    h = ceiling_power(maximum, d - 1, d)
    check((h - 1) ** d < maximum ** (d - 1) <= h ** d, "exact h")
    failures = exceptions = 0
    for i in range(1, k):
        mids = sorted(layers[i])
        if not mids:
            continue
        left = [parents[y] for y in mids]
        right = [{z for z in layers[i + 1] if y in parents[z]} for y in mids]
        for B in range(5, k):
            threshold = (2*d + B - 5) // (B - 4)
            if threshold > d:
                continue
            A = (2*k*(maximum*threshold)**(threshold-1) + h**(threshold-1)-1) // h**(threshold-1)
            exc, _ = prune(left, right, A, B, h + k, threshold)
            check(exc is not None, "forbidden core")
            for idx, z in exc:
                selected[z].discard(mids[idx])
        for z in layers[i + 1]:
            before = sorted((original[y] for y in parents[z]), reverse=True)
            after = sorted((original[y] for y in selected[z]), reverse=True)
            def fits(seq):
                return all((c-4)*j < 2*d for j, c in enumerate(seq, 1))
            failures += not fits(before)
            check(fits(after), "all frozen thresholds together")
            exceptions += len(before) - len(after)
    weight = [0] * len(adj)
    for z in layers[1]:
        weight[z] = 1
    envelope = list(range(d + 1))
    for i in range(2, k + 1):
        if i > 2:
            vals = [envelope[min(d, 4+(2*d-1)//j)] for j in range(1, d+1)]
            envelope = [0]
            for x in vals:
                envelope.append(envelope[-1] + x)
        for z in layers[i]:
            weight[z] = sum(weight[y] for y in selected[z])
            check(weight[z] <= envelope[original[z]], "path transfer on actual layers")
    if return_layers:
        return layers, parents, selected
    return failures, exceptions


def two_end_tests():
    rng = Random(764119)
    paths = pairs = 0
    for k in range(4, 9):
        d = k-1
        for trial in range(6):
            # The length-3 blocks have a part of size at most k-1.
            widths = [1]
            remaining = k
            while remaining:
                length = min(3, remaining)
                if length == 3:
                    widths.extend((d, d-1, 1))
                elif length == 2:
                    widths.extend((d, 1))
                else:
                    widths.append(1)
                remaining -= length
            adj, _ = layered(widths)
            if trial:
                for y in range(len(adj)):
                    for z in sorted(adj[y]):
                        if y < z and rng.randrange(9) == 0:
                            adj[y].remove(z)
                            adj[z].remove(y)
            data = [rooted_test(adj, x, k, True) for x in range(len(adj))]
            rank = [0]+[min(d, 4+(2*d-1)//j) for j in range(1,k)]
            envelopes = [None, None, list(range(k))]
            for length in range(3, k+1):
                row = [0]
                for j in range(1, k):
                    row.append(row[-1]+envelopes[-1][rank[j]])
                cap = d**(length-2)*(d-1)
                envelopes.append([min(cap, v) for v in row])
            upper = [0, 1]+[row[-1] for row in envelopes[2:]]
            for a, (layers, original, forward) in enumerate(data):
                for b in layers[k]:
                    reverse = data[b][2]
                    ways = {a: 1}
                    for length in range(1, k+1):
                        for z in layers[length] & data[b][0][k-length]:
                            ways[z] = sum(ways.get(y, 0) for y in forward[z] if z in reverse[y])
                            if length >= 2:
                                check(ways[z] <= envelopes[length][len(original[z])], "two-end envelope at a prefix")
                    check(ways[b] <= max(upper[s]*upper[k-s] for s in range(1, k)), "joint cut bound")
                    paths += ways[b]
                    pairs += 1
    check(paths > 100 and pairs > 25, "nonvacuous joint transfer")
    print("two-end transfer with three-edge caps: %d distance-k pairs, %d retained paths" % (pairs, paths))


def block_tests():
    rng = Random(273945)
    violations = exceptions = roots = 0
    for k in (4, 5, 6, 7, 8, 10, 14):
        d = k - 1
        # Each complete three-edge block has a bipartition side of size < k.
        # Root 0 actually exhibits the high-high transition for k >= 8.
        for trial in range(14):
            if trial == 0:
                widths = [1, d, d-1, 1, d, 1]
            else:
                widths = [1]
                for _ in range(3):
                    widths.extend((rng.randint(1, d), rng.randint(1, d-1), 1))
            adj, _ = layered(widths)
            if trial > 0:
                for u, nb in enumerate(adj):
                    for v in list(nb):
                        if u < v and rng.randrange(8) == 0:
                            adj[u].remove(v)
                            adj[v].remove(u)
            for x in {0, len(adj)-1, rng.randrange(len(adj))}:
                fails, losses = rooted_test(adj, x, k)
                violations += fails
                exceptions += losses
                roots += 1
    check(violations > 0 and exceptions > 0, "nonvacuous frozen-parent pruning")
    print("cycle-free block subgraphs: %d rooted searches, %d original rank violations, %d deleted incidences" %
          (roots, violations, exceptions))


def orientation_patterns():
    for overlap in range(3):
        # Both proposed roles occur at the edge {0,1}. Include a maximally
        # shared reservoir of common neighbors to stress the distinctness test.
        T = (1, 2, 3)
        U = (0,) + (2, 3)[:overlap] + (4, 5)[:2-overlap]
        graph = [set() for _ in range(14)]
        def edge(a, b):
            graph[a].add(b)
            graph[b].add(a)
        for x in T:
            for y in (0,) + tuple(range(6, 14)):
                edge(x, y)
        for x in U:
            for y in (1,) + tuple(range(6, 14)):
                edge(x, y)
        def dfs(path):
            if len(path) == 8:
                return path if path[0] in graph[path[-1]] else None
            for v in sorted(graph[path[-1]] - set(path)):
                cycle = dfs(path + [v])
                if cycle:
                    return cycle
            return None
        cycle = dfs([1])
        check(cycle and len(set(cycle)) == 8, "opposite roles")
        print("opposite triple roles, overlap %d, octagon %s" % (overlap, cycle))


def simultaneous_block_witnesses():
    roots_checked = refined_pairs = 0
    lower_examples = {
        6: ([1, 5, 4, 1, 5, 4, 1], 3, 400),
        7: ([1, 6, 5, 1, 6, 4, 6, 1], 3, 4320),
        8: ([1, 7, 5, 7, 1, 7, 5, 7, 1], 4, 60025)
    }
    for k in range(4, 15):
        d = k - 1
        length = ceil(log(k))
        q = d // length
        segments = [min(length, k-start) for start in range(0, k, length)]
        widths = [1]
        for steps in segments:
            widths.extend([q]*(steps-1) + [1])
            check(2+(steps-1)*q < 2*k, "order of each cycle block")
        alternating = [1] + [d, 1]*(k//2) + [1]*(k%2)
        templates = [widths, alternating]
        if k == 4:
            templates.append([1, 3, 1, 3, 1])
        if k == 5:
            templates.append([1, 4, 1, 3, 4, 1])
        if k in lower_examples:
            template, junction, lower = lower_examples[k]
            for block in (template[:junction+1], template[junction:]):
                check(min(sum(block[::2]), sum(block[1::2])) < k, "forbidden cycle cannot fit in block")
            check(template[junction] == 1 and prod(template[1:-1]) == lower, "true-host lower bound")
            templates.append(template)
        for template in templates:
            graph, groups = layered(template)
            for i, group in enumerate(groups):
                for x in group:
                    _, parents = frozen_parents(graph, x, k)
                    for direction in (-1, 1):
                        for j in range(i+direction, len(groups) if direction == 1 else -1, direction):
                            previous = {x} if j == i+direction else set(groups[j-direction])
                            check(all(previous <= parents[z] for z in groups[j]),
                                  "every monotone interval passes an endpoint test")
                    roots_checked += 1
        graph, groups = layered(alternating)
        for direction in (1, -1):
            ordered = groups[::direction]
            root, end = ordered[0][0], ordered[-1][0]
            _, _, refined = rooted_test(graph, root, k, True)
            ways = {root: 1}
            for group in ordered[1:]:
                for z in group:
                    ways[z] = sum(ways.get(y, 0) for y in refined[z])
            check(ways[end] == d**(k//2), "square-root obstruction after pruning")
            refined_pairs += 1
    print("all monotone interval tests on block witnesses: %d roots; refined barriers: %d endpoint directions" %
          (roots_checked, refined_pairs))
    print("cycle-free unpruned endpoint lower witnesses for k=6,7,8: 400, 4320, 60025")


if __name__ == "__main__":
    small_triples()
    block_tests()
    two_end_tests()
    orientation_patterns()
    simultaneous_block_witnesses()
