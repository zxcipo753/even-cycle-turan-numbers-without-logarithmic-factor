#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

// A 3-step interval has up to d rows and d columns, with an end adjacent
// to all nonempty rows, and the other end adjacent to all nonempty columns.
class ThreeSteps {
  int k, d, allowed_rows, allowed_cols, target;
  std::vector<int> rows;
  std::array<unsigned, 18> ordinary{}, shortcut{};
  std::uint64_t visited = 0, cut = 0;
  static unsigned bit(int i) { return 1u << i; }
  void edge(std::array<unsigned, 18> &g, int x, int y) {
    g[x] |= bit(y);
    g[y] |= bit(x);
  }
  bool closes(int root, int v, unsigned used, int cost) const {
    if (cost >= 3 && ((cost + 1 == 2 * k && (ordinary[v] & bit(root))) ||
                      (cost + 2 == 2 * k && (shortcut[v] & bit(root)))))
      return true;
    unsigned avail = ~used & ~((bit(root) << 1) - 1);
    for (int length = 1; length <= 2; ++length) {
      if (cost + length >= 2 * k)
        continue;
      unsigned choices = (length == 1 ? ordinary[v] : shortcut[v]) & avail;
      while (choices) {
        int next = std::countr_zero(choices);
        choices &= choices - 1;
        if (closes(root, next, used | bit(next), cost + length))
          return true;
      }
    }
    return false;
  }
  bool forbidden() {
    ordinary.fill(0);
    shortcut.fill(0);
    std::array<int, 8> cols{};
    const int nrow = static_cast<int>(rows.size());
    for (int i = 0; i < nrow; ++i) {
      edge(ordinary, i, 2 * d);
      for (int j = 0; j < d; ++j) {
        if (!(rows[i] & bit(j)))
          continue;
        cols[j] |= bit(i);
        edge(ordinary, i, d + j);
      }
      for (int h = 0; h < i; ++h)
        if (rows[i] & rows[h])
          edge(shortcut, i, h);
    }
    for (int j = 0; j < d; ++j) {
      if (cols[j])
        edge(ordinary, d + j, 2 * d + 1);
      for (int h = 0; h < j; ++h)
        if (cols[j] & cols[h])
          edge(shortcut, d + j, d + h);
      for (int i = 0; i < nrow; ++i) {
        if ((cols[j] & bit(i)) && std::popcount(unsigned(cols[j])) +
                                          std::popcount(unsigned(rows[i])) >
                                      k)
          return true;
      }
    }
    for (int v = 0; v < 2 * d + 2; ++v)
      if (closes(v, v, bit(v), 0))
        return true;
    return false;
  }
  void search(int edges, int ceiling) {
    ++visited;
    if (forbidden()) {
      ++cut;
      return;
    }
    if (edges >= target)
      throw std::runtime_error("larger robust block survived");
    int left = allowed_rows - static_cast<int>(rows.size());
    if (!left || edges + left * ceiling < target)
      return;
    std::array<int, 8> history{};
    for (int row : rows)
      for (int j = 0; j < d; ++j)
        history[j] = 2 * history[j] + ((row >> j) & 1);
    std::array<int, 8> earlier{};
    for (int j = 0; j < d; ++j)
      for (int h = 0; h < j; ++h)
        if (history[h] == history[j])
          earlier[j] |= bit(h);
    for (int row = 1; row < (1 << allowed_cols); ++row) {
      int count = std::popcount(unsigned(row));
      if (count > ceiling || edges + left * count < target)
        continue;
      bool first = true;
      for (int j = 0; j < d; ++j)
        if ((row & bit(j)) && (earlier[j] & ~row))
          first = false;
      if (!first)
        continue;
      rows.push_back(row);
      search(edges + count, count);
      rows.pop_back();
    }
  }

public:
  ThreeSteps(int length, int r, int c)
      : k(length), d(length - 1), allowed_rows(r), allowed_cols(c), target(1) {}
  void check_decagon_equality() {
    int surviving = 0;
    for (unsigned mask = 0; mask < (1u << 16); ++mask) {
      if (std::popcount(mask) != 6)
        continue;
      rows.clear();
      unsigned cols = 0;
      for (int i = 0; i < 4; ++i) {
        unsigned row = (mask >> (4 * i)) & 15;
        if (row)
          rows.push_back(static_cast<int>(row));
        cols |= row;
      }
      if (forbidden())
        continue;
      ++surviving;
      int n = std::popcount(cols);
      if (static_cast<int>(rows.size()) * n != 6 ||
          std::min(static_cast<int>(rows.size()), n) != 2)
        throw std::runtime_error("six-edge decagon equality shape");
    }
    if (surviving != 48)
      throw std::runtime_error("decagon rectangle count");
    std::cout << "six-edge decagon masks surviving: " << surviving
              << " rectangles" << '\n';
  }
  void run() {
    int small = 1, large = 1;
    for (int p = 1; p <= allowed_rows; ++p) {
      int q = std::min(allowed_cols, k - p);
      if (p * q > small * large) {
        small = p;
        large = q;
      }
    }
    target = small * large + 1;
    rows.assign(small, (1 << large) - 1);
    if (forbidden())
      throw std::runtime_error("balanced rectangle rejected");
    rows.clear();
    search(0, allowed_cols);
    std::cout << "k=" << k << " box " << allowed_rows << "x" << allowed_cols
              << " maximum " << target - 1 << ", search nodes " << visited
              << ", forbidden " << cut << '\n';
  }
};
int main() {
  ThreeSteps(5, 4, 4).check_decagon_equality();
  for (int k = 4; k <= 8; ++k)
    for (int r = 1; r < k; ++r)
      for (int c = r; c < k; ++c)
        ThreeSteps(k, r, c).run();
}
