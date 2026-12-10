// Independent finite graph checks for the two-endpoint path selection.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <queue>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using Bits = std::uint64_t;
using Int = unsigned __int128;
using Graph = std::vector<Bits>;
using std::vector;

void require(bool ok, const char *what) {
  if (!ok)
    throw std::runtime_error(what);
}
Bits bit(int v) { return Bits(1) << v; }
template <class F> void each(Bits m, F visit) {
  while (m) {
    int v = std::countr_zero(m);
    m &= m - 1;
    visit(v);
  }
}
int card(Bits m) { return std::popcount(m); }
Int power(Int x, int n) {
  Int ans = 1;
  while (n-- > 0)
    ans *= x;
  return ans;
}
void edge(Graph &g, int u, int v) {
  g[u] |= bit(v);
  g[v] |= bit(u);
}

bool contains_cycle(const Graph &g, int length) {
  if (int(g.size()) < length)
    return false;
  for (int a = 0; a + length <= int(g.size()); ++a) {
    auto walk = [&](auto &&recur, int last, Bits used, int vertices) -> bool {
      if (vertices == length)
        return (g[last] & bit(a)) != 0;
      Bits options = g[last] & ~used & ~(bit(a + 1) - 1);
      while (options) {
        int u = std::countr_zero(options);
        options &= options - 1;
        if (recur(recur, u, used | bit(u), vertices + 1))
          return true;
      }
      return false;
    };
    if (walk(walk, a, bit(a), 1))
      return true;
  }
  return false;
}

struct Root {
  vector<Bits> step, parent, layer;
  Root(int n, int k) : step(n), parent(n), layer(k + 1) {}
};

Root search(const Graph &g, int x, int k, int delta, int maximum) {
  int n = int(g.size()), d = k - 1;
  Root r(n, k);
  r.layer[0] = bit(x);
  Bits seen = bit(x);
  for (int i = 1; i <= k; ++i) {
    Bits nb = 0;
    each(r.layer[i - 1], [&](int u) { nb |= g[u]; });
    r.layer[i] = nb & ~seen;
    seen |= r.layer[i];
  }
  r.step[x] = g[x];
  each(g[x], [&](int y) { r.parent[y] = bit(x); });
  for (int i = 1; i < k; ++i) {
    Bits near = r.layer[i], far = r.layer[i + 1];
    int inside = 0, cross = 0, bad = 0;
    each(near, [&](int u) {
      inside += card(g[u] & near);
      cross += card(g[u] & far);
    });
    require(inside <= 4 * d * card(near) &&
                cross <= d * (card(near) + card(far)),
            "layer edges");
    require(d * card(far) >=
                (delta - 6 * d) * card(near) - d * card(r.layer[i - 1]),
            "layer recurrence");
    while (near || far) {
      bool found = false;
      each(far, [&](int z) {
        if (!found && card(g[z] & near) <= d) {
          r.parent[z] = g[z] & near;
          each(r.parent[z], [&](int y) { r.step[y] |= bit(z); });
          far &= ~bit(z);
          found = true;
        }
      });
      if (!found)
        each(near, [&](int y) {
          if (!found && card(g[y] & far) <= d) {
            near &= ~bit(y);
            found = true;
          }
        });
      require(found, "degeneracy orientation");
    }
    each(r.layer[i], [&](int y) {
      bad += card(g[y] & ~r.step[y]);
      require(card(g[y] & r.layer[i + 1] & ~r.step[y]) <= d, "outward losses");
    });
    each(r.layer[i + 1],
         [&](int z) { require(card(r.parent[z]) <= d, "parent cap"); });
    require(bad <= d * card(r.layer[i - 1]) + 6 * d * card(r.layer[i]),
            "first-failure incidences");
    require(Int(bad) <= 7 * d * power(maximum, i), "degree power");
  }
  return r;
}

vector<int> sides(const Graph &g) {
  vector<int> side(g.size(), -1);
  for (int a = 0; a < int(g.size()); ++a)
    if (side[a] < 0) {
      std::queue<int> q;
      q.push(a);
      side[a] = 0;
      while (!q.empty()) {
        int u = q.front();
        q.pop();
        bool good = true;
        each(g[u], [&](int v) {
          if (side[v] == side[u])
            good = false;
          if (side[v] < 0) {
            side[v] = 1 - side[u];
            q.push(v);
          }
        });
        if (!good)
          return {};
      }
    }
  return side;
}

struct Totals {
  long long graphs = 0, nine = 0, heavy_nine_walks = 0, bipartite = 0;
  int largest = 0;
};

int inspect(const Graph &g, int k, Totals &stats) {
  int n = int(g.size()), d = k - 1, delta = n, maximum = 0, twice_edges = 0;
  for (Bits nb : g) {
    int v = card(nb);
    delta = std::min(delta, v);
    maximum = std::max(maximum, v);
    twice_edges += v;
  }
  vector<Root> roots;
  for (int a = 0; a < n; ++a)
    roots.push_back(search(g, a, k, delta, maximum));
  const auto side = sides(g);
  ++stats.graphs;
  if (!side.empty())
    ++stats.bipartite;
  vector<Bits> roles(n);
  if (k == 4) {
    for (int u = 0; u < n; ++u)
      for (int v = 0; v < u; ++v)
        for (int w = 0; w < v; ++w) {
          Bits common = g[u] & g[v] & g[w];
          if (card(common) >= 8)
            each(common, [&](int a) { roles[a] |= bit(u) | bit(v) | bit(w); });
        }
    for (int a = 0; a < n; ++a)
      each(roles[a], [&](int u) {
        require(!(roles[u] & bit(a)), "opposite abundant roles");
      });
  }
  vector<Int> walks(n, 1), half;
  for (int i = 1; i <= k; ++i) {
    vector<Int> next(n);
    for (int v = 0; v < n; ++v)
      each(g[v], [&](int u) { next[v] += walks[u]; });
    walks.swap(next);
    if (i == k / 2)
      half = walks;
  }
  Int all = 0, split = 0, kept = 0;
  for (int v = 0; v < n; ++v) {
    all += walks[v];
    if (k % 2)
      each(g[v], [&](int u) { split += half[v] * half[u]; });
    else
      split += half[v] * half[v];
  }
  require(all == split && power(twice_edges, k) <= power(n, k - 1) * all,
          "walk moment / Blakley-Roy");
  if (!side.empty() && twice_edges > 0) {
    for (int s = 0; s <= 1; ++s) {
      int a = int(std::count(side.begin(), side.end(), s)), b = n - a;
      Int count = 0;
      for (int v = 0; v < n; ++v)
        if (side[v] == s)
          count += walks[v];
      int h = k / 2;
      require(power(twice_edges / 2, k) <=
                  count * power(a, (k % 2) ? h : h - 1) * power(b, h),
              "partwise walk inequality");
    }
  }
  std::uint64_t raw_cap = std::uint64_t(power(d, k - 2));
  std::uint64_t block_cap =
      k < 5 ? raw_cap : std::uint64_t(power(d, k - 3)) * (d - 1);
  int answer = 0;
  long double directed_mass = 0;
  Int abundant_walks = 0, rare_nine_walks = 0;
  Int abundant_by_side[2] = {0, 0};
  for (int a = 0; a < n; ++a) {
    if (k == 4) {
      std::set<Bits> triples;
      int rare = 0, high_prefixes = 0;
      each(roots[a].layer[2], [&](int z) {
        int full = card(g[a] & g[z]);
        if (full > 3)
          high_prefixes += full;
        Bits t = roots[a].parent[z];
        if (card(t) != 3)
          return;
        triples.insert(t);
        Bits common = ~Bits(0);
        each(t, [&](int u) { common &= g[u]; });
        if (card(common) < 8)
          rare += 3;
      });
      require(int(triples.size()) <= 3 * card(g[a]) && rare <= 63 * card(g[a]),
              "rare rooted triples");
      require(high_prefixes <= 12 * card(g[a]), "all high-codegree prefixes");
    }
    vector<vector<vector<int>>> at(n);
    vector<int> path{a};
    auto extend = [&](auto &&recur, int u, int length) -> void {
      if (length == k) {
        for (int j = k; j > 0; --j)
          if (!(roots[u].step[path[j]] & bit(path[j - 1])))
            return;
        at[u].push_back(path);
        return;
      }
      each(roots[a].step[u], [&](int v) {
        path.push_back(v);
        recur(recur, v, length + 1);
        path.pop_back();
      });
    };
    extend(extend, a, 0);
    for (int b = 0; b < n; ++b) {
      const auto &list = at[b];
      if (list.empty())
        continue;
      kept += list.size();
      answer = std::max(answer, int(list.size()));
      require(a != b && list.size() <= block_cap, "multiplicity");
      if (!side.empty())
        require((side[a] ^ side[b]) == (k % 2), "bipartite parity");
      Bits cut = ~Bits(0);
      for (const auto &p : list) {
        Bits internal = 0;
        for (int j = 1; j < k; ++j)
          internal |= bit(p[j]);
        cut &= internal;
      }
      require(cut != 0, "directed Menger cut");
      if (k != 4)
        continue;
      require(list.size() <= 6 || list.size() == 9, "C8 multiplicity gap");
      if (list.size() != 9)
        continue;
      ++stats.nine;
      int m = list.front()[2];
      Bits lset = 0, rset = 0;
      for (const auto &p : list) {
        require(p[2] == m, "saturated central cut");
        lset |= bit(p[1]);
        rset |= bit(p[3]);
      }
      require(card(lset) == 3 && card(rset) == 3 && roots[a].parent[m] == lset,
              "pair of triples");
      for (int other = 0; other < n; ++other)
        if (other != m)
          require(!(g[a] & g[other]) || !(g[b] & g[other]),
                  "raw four-walk forced through saturated middle");
      Bits common = ~Bits(0);
      each(lset, [&](int u) { common &= g[u]; });
      if (card(common) < 8) {
        rare_nine_walks += list.size();
        continue;
      }
      abundant_walks += list.size();
      if (!side.empty())
        abundant_by_side[side[a]] += list.size();
      for (const auto &p : list) {
        require((roles[a] & bit(p[1])) != 0, "first-edge role");
        require((roles[m] & bit(p[1])) != 0,
                "second edge into first internal vertex");
        ++stats.heavy_nine_walks;
        directed_mass +=
            1.L / (twice_edges * card(g[p[1]]) * card(g[p[2]]) * card(g[p[3]]));
      }
    }
  }
  require(directed_mass <= 0.500000000001L, "stationary directed mass");
  Int geo_sum = 0;
  for (int i = 1; i < k; ++i)
    geo_sum += power(d, i - 1);
  require(all >= kept &&
              all - kept <= 14 * d * geo_sum * n * power(maximum, k - 1),
          "discard loss");
  if (k == 4) {
    vector<int> incoming(n);
    for (int u = 0; u < n; ++u) {
      each(g[u], [&](int v) {
        if (u < v)
          ++incoming[(roles[v] & bit(u)) ? u : v];
      });
    }
    Bits sources = 0;
    long double wedge_mass = 0;
    for (int v = 0; v < n; ++v) {
      int degree = card(g[v]);
      if (degree > 2 * incoming[v])
        sources |= bit(v);
      if (degree)
        wedge_mass += static_cast<long double>(incoming[v] * incoming[v]) /
                      (twice_edges * degree);
    }
    int cut_edges = 0;
    each(sources, [&](int v) { cut_edges += card(g[v] & ~sources); });
    require(directed_mass <= wedge_mass + 1e-12L,
            "two edges into a common vertex");
    if (twice_edges)
      require(wedge_mass <=
                  0.25L +
                      static_cast<long double>(cut_edges) / (2 * twice_edges) +
                      1e-12L,
              "majority cut bound on incoming wedges");
    // Weight 2/3 on abundant nine-bucket walks and 1 on all others.
    Int discarded = all - kept + rare_nine_walks;
    Int three_times_weight = 3 * all - abundant_walks;
    require(three_times_weight <= 3 * (6 * power(n, 2) + discarded),
            "weighted endpoint capacity");
    // Square the entropy inequalities to eliminate radicals. All quantities
    // fit in 128 bits for every graph in this verifier.
    require(6 * power(twice_edges, 8) <=
                power(n, 6) * power(three_times_weight, 2),
            "octagon weighted walk inequality");
    if (!side.empty()) {
      Int three_times_side_weight[2] = {0, 0};
      for (int v = 0; v < n; ++v)
        three_times_side_weight[side[v]] += 3 * walks[v];
      for (int s = 0; s < 2; ++s)
        three_times_side_weight[s] -= abundant_by_side[s];
      require(3 * power(twice_edges, 8) <= 2 * power(n, 6) *
                                               three_times_side_weight[0] *
                                               three_times_side_weight[1],
              "side-conditioned octagon weight");
    }
  }
  stats.largest = std::max(stats.largest, answer);
  return answer;
}

Graph layered(const vector<int> &widths) {
  int n = 0;
  for (int w : widths)
    n += w;
  require(n < 63, "bit mask capacity");
  Graph g(n);
  int pos = 0;
  for (int i = 0; i + 1 < int(widths.size()); ++i) {
    for (int u = pos; u < pos + widths[i]; ++u)
      for (int j = 0; j < widths[i + 1]; ++j)
        edge(g, u, pos + widths[i] + j);
    pos += widths[i];
  }
  return g;
}

void cycle_sized_census(int k) {
  Totals accepted;
  int rejected = 0;
  auto test = [&](const Graph &g) {
    if (contains_cycle(g, 2 * k))
      ++rejected;
    else
      inspect(g, k, accepted);
  };
  if (k <= 5) {
    // One representative per permutation of the rows. Columns stay labelled.
    Graph g(2 * k);
    auto rows = [&](auto &&recur, int row, int first) -> void {
      if (row == k) {
        test(g);
        return;
      }
      for (int mask = first; mask < (1 << k); ++mask) {
        for (int j = 0; j < k; ++j)
          if (mask & (1 << j))
            edge(g, row, k + j);
        recur(recur, row + 1, mask);
        for (int j = 0; j < k; ++j)
          if (mask & (1 << j))
            g[k + j] &= ~bit(row);
        g[row] = 0;
      }
    };
    rows(rows, 0, 0);
  } else {
    // Keep one perfect matching, independently choose the edges of two
    // other cyclic shift matchings. Every host has exactly 2k vertices.
    for (int mask = 0; mask < (1 << (2 * k)); ++mask) {
      Graph g(2 * k);
      for (int u = 0; u < k; ++u) {
        edge(g, u, k + u);
        if (mask & (1 << u))
          edge(g, u, k + (u + 1) % k);
        if (mask & (1 << (k + u)))
          edge(g, u, k + (u + 2) % k);
      }
      test(g);
    }
  }
  require(accepted.graphs > 0 && rejected > 0, "nonvacuous exact-cycle test");
  std::cout << "order " << 2 * k << " census: accepted=" << accepted.graphs
            << " rejected=" << rejected << " max bucket=" << accepted.largest
            << "\n";
}

int main() {
  Totals ex[9], random[9], examples;
  for (int n = 1; n <= 6; ++n)
    for (int mask = 0; mask < (1 << (n * (n - 1) / 2)); ++mask) {
      Graph g(n);
      int p = 0;
      for (int u = 0; u < n; ++u)
        for (int v = 0; v < u; ++v, ++p)
          if (mask & (1 << p))
            edge(g, u, v);
      for (int k = 4; k <= 8; ++k)
        inspect(g, k, ex[k]);
    }
  std::mt19937 rng(1981407);
  for (int k = 4; k <= 8; ++k) {
    int refused = 0;
    for (int sample = 0; sample < 900; ++sample) {
      int n = 2 * k + int(rng() % 4);
      Graph g(n);
      if (sample % 3 == 0) {
        for (int v = 1; v < n; ++v)
          edge(g, v, int(rng() % v));
        for (int i = 0; i < 3; ++i) {
          int u = rng() % n, v = rng() % n;
          if (u != v)
            edge(g, u, v);
        }
      } else {
        int rate = 8 + rng() % 37;
        for (int u = 0; u < n; ++u)
          for (int v = 0; v < u; ++v) {
            if (sample % 3 == 1 && u % 2 == v % 2)
              continue;
            if (int(rng() % 100) < rate)
              edge(g, u, v);
          }
      }
      if (contains_cycle(g, 2 * k)) {
        ++refused;
        continue;
      }
      inspect(g, k, random[k]);
    }
    std::cout << "k=" << k << " exhaustive=" << ex[k].graphs
              << " random accepted=" << random[k].graphs
              << " rejected=" << refused
              << " accepted bipartite=" << random[k].bipartite
              << " random max bucket=" << random[k].largest << "\n";
  }
  auto oct = layered({1, 3, 1, 3, 1});
  auto dec = layered({1, 4, 1, 3, 4, 1});
  require(!contains_cycle(oct, 8) && inspect(oct, 4, examples) == 9,
          "C8 sharp local example");
  require(!contains_cycle(dec, 10) && inspect(dec, 5, examples) == 48,
          "C10 sharp local example");
  // K(3,8) blocks having a single common vertex on their large sides.
  Graph books(21);
  for (int j = 0; j < 2; ++j) {
    for (int u = 1 + 10 * j; u <= 3 + 10 * j; ++u) {
      edge(books, 0, u);
      for (int v = 4 + 10 * j; v <= 10 + 10 * j; ++v)
        edge(books, u, v);
    }
  }
  require(!contains_cycle(books, 8) && inspect(books, 4, examples) == 9,
          "abundant triple example");
  require(examples.heavy_nine_walks > 0, "exercise directed mass");
  // All layers of size d except one attain the abstract maximum; in these
  // larger templates the original graph already has a nonmonotone cycle.
  for (int k = 5; k <= 8; ++k) {
    vector<int> w(k + 1, k - 1);
    w[0] = w[k] = w[k / 2] = 1;
    require(contains_cycle(layered(w), 2 * k),
            "abstract witness versus graph witness");
  }
  std::cout << "actual C8 and C10 endpoint witnesses: 9 and 48; abundant "
               "9-bucket walks="
            << examples.heavy_nine_walks << "\n";
  for (int k = 4; k <= 8; ++k)
    cycle_sized_census(k);
  std::cout << "octagon capacities and squared moment comparisons: exact integer checks passed\n"
               "directed and incoming-wedge stationary masses: long double checks passed "
               "(absolute tolerance 1e-12)\n";
  std::cout << "abstract maximum template contains C(2k) for k=5,6,7,8; all "
               "graph checks passed\n";
}
