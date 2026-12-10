#include <algorithm>
#include <array>
#include <bit>
#include <iostream>
#include <stdexcept>
#include <vector>

// Four-step interval in a cleaned decagon-free endpoint family.
struct Middle {
  unsigned x, z;
  int p, q;
  int value() const { return p * q; }
  int cost() const { return p + q; }
};

class Interval {
  std::vector<Middle> types, chosen;
  std::array<int, 4> used_x{}, used_z{};
  std::array<unsigned, 27> ordinary{}, shortcut{};
  long long nodes = 0;
  int best = 16;
  static unsigned bit(int i) { return 1u << i; }
  static void join(std::array<unsigned, 27> &graph, int i, int j) {
    graph[i] |= bit(j);
    graph[j] |= bit(i);
  }
  bool cycle(int root, int v, unsigned seen, int dist) const {
    if ((dist == 9 && (ordinary[v] & bit(root))) ||
        (dist == 8 && (shortcut[v] & bit(root))))
      return true;
    unsigned avail = ~seen & ~((bit(root) << 1) - 1);
    for (int w = 1; w <= 2; ++w) {
      if (dist + w >= 10)
        continue;
      unsigned choices = (w == 1 ? ordinary[v] : shortcut[v]) & avail;
      while (choices) {
        int z = std::countr_zero(choices);
        choices &= choices - 1;
        if (cycle(root, z, seen | bit(z), dist + w))
          return true;
      }
    }
    return false;
  }
  bool forbidden() {
    ordinary.fill(0);
    shortcut.fill(0);
    for (int i = 0; i < 4; ++i) {
      join(ordinary, 8, i);
      join(ordinary, 9, i + 4);
    }
    for (int m = 0; m < static_cast<int>(chosen.size()); ++m) {
      Middle a = chosen[m];
      for (int i = 0; i < 4; ++i) {
        if (a.x & bit(i))
          join(ordinary, i, 10 + m);
        if (a.z & bit(i))
          join(ordinary, i + 4, 10 + m);
        for (int j = 0; j < i; ++j) {
          if ((a.x & bit(i)) && (a.x & bit(j)))
            join(shortcut, i, j);
          if ((a.z & bit(i)) && (a.z & bit(j)))
            join(shortcut, i + 4, j + 4);
        }
      }
      for (int n = 0; n < m; ++n)
        if ((a.x & chosen[n].x) && (a.z & chosen[n].z))
          join(shortcut, 10 + m, 10 + n);
    }
    for (int i = 0; i < 10 + static_cast<int>(chosen.size()); ++i)
      if (cycle(i, i, bit(i), 0))
        return true;
    return false;
  }
  void search(int start, int left, int right, int score) {
    ++nodes;
    if (forbidden())
      return;
    best = std::max(best, score);
    std::array<unsigned, 4> hx{}, hz{}, before_x{}, before_z{};
    for (Middle a : chosen)
      for (int i = 0; i < 4; ++i) {
        hx[i] = 2 * hx[i] + ((a.x >> i) & 1);
        hz[i] = 2 * hz[i] + ((a.z >> i) & 1);
      }
    for (int i = 0; i < 4; ++i)
      for (int j = i + 1; j < 4; ++j) {
        if (hx[i] == hx[j])
          before_x[i] |= bit(j);
        if (hz[i] == hz[j])
          before_z[i] |= bit(j);
      }
    for (int j = start; j < static_cast<int>(types.size()); ++j) {
      Middle a = types[j];
      if (score + (left + right) * a.value() / a.cost() <= best)
        break;
      if (a.p > left || a.q > right)
        continue;
      bool okay = true;
      for (int i = 0; i < 4; ++i) {
        if ((a.x & bit(i)) && (used_x[i] == 4 || (before_x[i] & ~a.x)))
          okay = false;
        if ((a.z & bit(i)) && (used_z[i] == 4 || (before_z[i] & ~a.z)))
          okay = false;
      }
      if (!okay)
        continue;
      for (int i = 0; i < 4; ++i) {
        used_x[i] += (a.x >> i) & 1;
        used_z[i] += (a.z >> i) & 1;
      }
      chosen.push_back(a);
      search(j, left - a.p, right - a.q, score + a.value());
      chosen.pop_back();
      for (int i = 0; i < 4; ++i) {
        used_x[i] -= (a.x >> i) & 1;
        used_z[i] -= (a.z >> i) & 1;
      }
    }
  }

public:
  int run() {
    for (unsigned x = 1; x < 16; ++x)
      for (unsigned z = 1; z < 16; ++z)
        types.push_back({x, z, std::popcount(x), std::popcount(z)});
    std::sort(types.begin(), types.end(), [](Middle a, Middle b) {
      int c = a.value() * b.cost() - b.value() * a.cost();
      if (c)
        return c > 0;
      if (a.p != b.p)
        return a.p > b.p;
      if (a.q != b.q)
        return a.q > b.q;
      if (a.x != b.x)
        return a.x > b.x;
      return a.z > b.z;
    });
    search(0, 16, 16, 0);
    std::cout << "robust k=5 four-step ceiling " << best << ", nodes " << nodes
              << '\n';
    return best;
  }
};
int main() {
  if (Interval().run() != 16)
    throw std::runtime_error("inconsistent four-step ceiling");
}
