"""Exact path probabilities for the octagon orientation and core argument."""
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import combinations
from math import log
from random import Random


def check(condition, message):
    if not (condition):
        raise RuntimeError(message)


def books(dimensions):
    graph = [set()]
    for side, other in dimensions:
        left = [0] + list(range(len(graph), len(graph) + side - 1))
        graph.extend(set() for _ in range(side - 1))
        right = list(range(len(graph), len(graph) + other))
        graph.extend(set() for _ in range(other))
        for u in left:
            for v in right:
                graph[u].add(v)
                graph[v].add(u)
    return graph


def raw_pair_classes(graph):
    """Classify raw four-walks by the full common neighborhoods of their ends."""
    n = len(graph)
    roles = set()
    for i, j, k in combinations(range(n), 3):
        common = graph[i] & graph[j] & graph[k]
        if len(common) >= 8:
            roles.update((a, v) for a in common for v in (i, j, k))
    check(all((v, a) not in roles for a, v in roles), "two directions of a role")
    pairs = {}
    for a in range(n):
        dist = {a: 0}
        queue = deque([a])
        while queue:
            y = queue.popleft()
            for z in graph[y] - dist.keys():
                dist[z] = dist[y] + 1
                queue.append(z)
        high = sum(len(graph[a] & graph[y]) for y in range(n)
                   if dist.get(y) == 2 and len(graph[a] & graph[y]) > 3)
        check(high <= 12 * len(graph[a]), "high codegrees")
        for b in range(n):
            if dist.get(b) != 4:
                continue
            mid = [y for y in range(n) if graph[a] & graph[y] and graph[b] & graph[y]]
            for m in mid:
                first = graph[a] & graph[m]
                last = graph[b] & graph[m]
                if min(len(first), len(last)) < 3:
                    continue
                check(len(mid) == 1, "all four-walks have the same middle")
                if len(first) > 3:
                    kind = "high"
                elif len(set.intersection(*(graph[z] for z in first))) < 8:
                    kind = "rare"
                else:
                    kind = "proxy"
                pairs[a, b] = (m, kind)
    return pairs, roles


def measure(host, subgraph, pairs, roles):
    degree = list(map(len, subgraph))
    twice_edges = sum(degree)
    walk_counts = Counter()
    probabilities = Counter()
    endpoints = defaultdict(Fraction)
    edges = defaultdict(Fraction)
    starts = [Counter() for _ in host]
    for l in range(len(host)):
        for m in subgraph[l]:
            for r in subgraph[m]:
                probability = Fraction(1, twice_edges * degree[l] * degree[m] * degree[r])
                for a in subgraph[l]:
                    for b in subgraph[r]:
                        if (a, b) in pairs:
                            forced, kind = pairs[a, b]
                            check(m == forced, "core midpoint changed")
                            if kind == "proxy":
                                check((a, l) in roles, "core first edge")
                                check((m, l) in roles, "two edges directed into first internal vertex")
                        else:
                            kind = "other"
                        walk_counts[kind] += 1
                        probabilities[kind] += probability
                        edges[a, l] += probability
                        endpoints[a, b] += probability
                        starts[a]["walks"] += 1
                        if kind == "proxy":
                            starts[a]["proxy"] += 1
                            starts[a]["mass"] += probability
    check(sum(probabilities.values()) == 1, "total path mass")
    check(all(p == Fraction(1, twice_edges) for p in edges.values()), "uniform first edges")
    check(probabilities["proxy"] <= Fraction(1, 2), "raw directed proxy mass")
    check(walk_counts["rare"] + walk_counts["high"] <=
          75 * sum(map(len, host)) * max(degree)**2, "host-to-core exceptions")
    # Bipartite graphs here have 0 on the common side in every block.
    colors = {0: 0}
    queue = deque([0])
    while queue:
        u = queue.popleft()
        for v in host[u]:
            if v not in colors:
                colors[v] = 1-colors[u]
                queue.append(v)
    side_sizes = Counter(colors.values())
    # This rational upper endpoint for (2/3)^(1/4) makes each finite
    # Holder check slightly stronger. All comparisons below are exact.
    t_upper = Fraction(903602003609845, 10**15)
    check((t_upper - Fraction(1, 10**15))**4 < Fraction(2, 3) < t_upper**4,
          "certified fourth root")
    mass = probabilities["proxy"]
    weight = sum(walk_counts.values()) - Fraction(walk_counts["proxy"], 3)
    check(twice_edges**4 * (1-(1-t_upper)*mass)**4 <= len(host)**3 * weight,
          "weighted four-step inequality")
    incoming = [0]*len(host)
    for u, neighbors in enumerate(subgraph):
        for v in neighbors:
            if u < v:
                incoming[u if (v, u) in roles else v] += 1
    source = {v for v, dv in enumerate(degree) if dv-incoming[v] > incoming[v]}
    cut = sum(len(subgraph[v]-source) for v in source)
    wedge_mass = sum(Fraction(incoming[v]**2, twice_edges*dv)
                     for v, dv in enumerate(degree) if dv)
    check(mass <= wedge_mass <= Fraction(1, 4) + Fraction(cut, 2*twice_edges),
          "incoming wedge and majority cut bounds")
    for side in (0, 1):
        check(sum(p for (a, b), p in endpoints.items() if colors[a] == side) == Fraction(1, 2), "stationary part mass")
        indices = [v for v in colors if colors[v] == side]
        side_mass = 2*sum(starts[v]["mass"] for v in indices)
        side_weight = sum(starts[v]["walks"]-Fraction(starts[v]["proxy"], 3) for v in indices)
        a, b = side_sizes[side], side_sizes[1-side]
        check((twice_edges//2)**4 * (1-(1-t_upper)*side_mass)**4 <= a*b*b*side_weight,
              "conditional weighted four-step inequality")
    check(all(colors[a] == colors[b] for a, b in endpoints), "parity")
    entropy = -sum(float(p) * log(float(p)) for p in endpoints.values())
    check(entropy <= log(2*side_sizes[0]*side_sizes[1]) + 1e-10, "endpoint entropy")
    return walk_counts, probabilities


def oriented_parents(graph, root, far_first):
    """Use a legal degree-three deletion order in each of the three strips."""
    layers = [{root}]
    visited = {root}
    for _ in range(4):
        layer = {v for u in layers[-1] for v in graph[u]} - visited
        layers.append(layer)
        visited.update(layer)
    parents = [set() for _ in graph]
    for v in layers[1]:
        parents[v].add(root)
    for depth in range(1, 4):
        near, far = layers[depth].copy(), layers[depth + 1].copy()
        while near or far:
            eligible = [(outer != far_first, v, outer)
                        for outer, layer, other in ((False, near, far), (True, far, near))
                        for v in layer if len(graph[v] & other) <= 3]
            check(eligible, "strip admits a degree-three deletion")
            _, v, outer = min(eligible)
            if outer:
                parents[v] = graph[v] & near
                far.remove(v)
            else:
                near.remove(v)
    return parents


def endpoint_mass(graph, roles, far_first, expected_pairs, expected_mass):
    parents = [oriented_parents(graph, a, far_first) for a in range(len(graph))]
    degree = list(map(len, graph))
    volume = sum(degree)
    mass = Fraction(0)
    saturated = 0
    for a, forward in enumerate(parents):
        buckets = defaultdict(list)
        for l in graph[a]:
            for m in graph[l]:
                if l not in forward[m]:
                    continue
                for r in graph[m]:
                    if m not in forward[r]:
                        continue
                    for b in graph[r]:
                        backward = parents[b]
                        if (r in forward[b] and b in backward[r] and r in backward[m]
                                and m in backward[l] and l in backward[a]):
                            buckets[b].append((l, m, r))
        for paths in buckets.values():
            check(len(paths) <= 6 or len(paths) == 9, "endpoint capacity gap")
            if len(paths) == 9:
                saturated += 1
                middles = {m for _, m, _ in paths}
                check(len(middles) == 1, "unique middle of a saturated pair")
                triple = forward[middles.pop()]
                check(len(triple) == 3, "saturated prefix triple")
                if len(set.intersection(*(graph[v] for v in triple))) >= 8:
                    for l, m, r in paths:
                        check((a, l) in roles and (m, l) in roles, "incoming wedge")
                        mass += Fraction(1, volume * degree[l] * degree[m] * degree[r])
    check((saturated, mass) == (expected_pairs, expected_mass), "actual endpoint mass")
    print("endpoint orientations (%s-first): %d saturated pairs, remaining saturated mass %s"
          % ("far" if far_first else "near", saturated, mass))


def main():
    rng = Random(18023)
    host = books(((8, 3), (9, 3), (3, 3), (2, 5)))
    pairs, roles = raw_pair_classes(host)
    all_counts = Counter()
    for trial in range(11):
        subgraph = [set(v) for v in host]
        if trial:
            for u in range(len(host)):
                for v in sorted(host[u]):
                    if u < v and rng.randrange(5) == 0:
                        subgraph[u].discard(v)
                        subgraph[v].discard(u)
        counts, mass = measure(host, subgraph, pairs, roles)
        all_counts.update(counts)
        if trial == 0:
            check((mass["proxy"], mass["rare"], mass["high"]) ==
                  (Fraction(121, 6272), Fraction(187, 23520), Fraction(25, 2688)),
                  "raw full-neighborhood classes")
            print("raw four-walk proxy mass %s, rare-prefix mass %s, high-codegree mass %s" %
                  (mass["proxy"], mass["rare"], mass["high"]))
    endpoint_mass(host, roles, True, 206, Fraction(223, 13440))
    endpoint_mass(host, roles, False, 40, Fraction(1, 392))
    check(all(all_counts[t] for t in ("proxy", "rare", "high", "other")), "exercise all cases")
    t = Fraction(3, 4)
    check((1-t)*t**3/9 == Fraction(3, 256), "core pair deficit coefficient")
    print("11 ambient/subgraph tests; all path probabilities and edge marginals exact")
    print("raw proxy weights: four-step, both side-conditioned, and incoming-wedge bounds checked exactly")
    print("four-walk counts by first prefix", sorted(all_counts.items()))


if __name__ == "__main__":
    main()
