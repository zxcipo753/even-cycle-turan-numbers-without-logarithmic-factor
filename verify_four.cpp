#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

// Each middle vertex is represented by its numbers of left and right neighbors.
using Pair = std::pair<int, int>;

class FourSteps {
  int d, best;
  std::vector<Pair> types, profile;
  std::map<std::vector<Pair>, bool> memo;
  long long nodes = 0;
  static int value(Pair a) { return a.first * a.second; }
  static int cost(Pair a) { return a.first + a.second; }

  // In an arc u,...,v through one terminal, insert that terminal at a gap.
  // Consecutive middle vertices have at least p_i+p_j-d possible witnesses.
  bool arc(const std::vector<Pair> &seq, int start, int finish,
           int side) const {
    int step = start < finish ? 1 : -1;
    int len = std::abs(finish - start);
    auto degree = [&](int pos) {
      const Pair x = seq[pos];
      return side ? x.second : x.first;
    };
    for (int split = 0; split < len; ++split) {
      std::array<int, 9> sizes{};
      int used = 0;
      for (int i = 0; i < len; ++i) {
        int pos = start + step * i;
        int p = degree(pos), q = degree(pos + step);
        if (i == split) {
          sizes[used++] = p;
          sizes[used++] = q;
        } else
          sizes[used++] = p + q - d;
      }
      std::sort(sizes.begin(), sizes.begin() + used);
      bool works = true;
      for (int j = 0; j < used; ++j)
        if (sizes[j] < j + 1)
          works = false;
      if (works)
        return true;
    }
    return false;
  }
  bool force(std::vector<Pair> sub) {
    std::sort(sub.begin(), sub.end());
    auto it = memo.find(sub);
    if (it != memo.end())
      return it->second;
    auto key = sub;
    const int r = d - 1;
    bool good = false;
    do {
      std::vector<Pair> closed = sub;
      closed.push_back(sub.front());
      for (int j = 1; j < r; ++j) {
        if (arc(closed, 0, j, 0) && arc(closed, j, r, 1)) {
          good = true;
          break;
        }
      }
      if (good)
        break;
    } while (std::next_permutation(sub.begin(), sub.end()));
    memo.emplace(key, good);
    return good;
  }
  bool has_forced_subset(int pos, int needed, std::vector<Pair> &sub) {
    if (!needed)
      return force(sub);
    const int last = static_cast<int>(profile.size()) - 1;
    for (int i = pos; i <= last - needed; ++i) {
      if (i > pos && profile[i] == profile[i - 1])
        continue;
      sub.push_back(profile[i]);
      bool ok = has_forced_subset(i + 1, needed - 1, sub);
      sub.pop_back();
      if (ok)
        return true;
    }
    return false;
  }
  void search(int first, int left, int right, int score) {
    ++nodes;
    if (static_cast<int>(profile.size()) >= d - 1) {
      std::vector<Pair> sub{profile.back()};
      if (has_forced_subset(0, d - 2, sub))
        return;
    }
    if (score > best)
      best = score;
    for (int i = first; i < static_cast<int>(types.size()); ++i) {
      Pair a = types[i];
      if (score + (left + right) * value(a) / cost(a) <= best)
        break;
      if (a.first > left || a.second > right)
        continue;
      profile.push_back(a);
      search(i, left - a.first, right - a.second, score + value(a));
      profile.pop_back();
    }
  }

public:
  explicit FourSteps(int d_) : d(d_), best(d * d * (d - 2)) {}
  int run() {
    for (int p = 1; p <= d; ++p)
      for (int q = 1; q <= d; ++q)
        types.emplace_back(p, q);
    std::sort(types.begin(), types.end(), [](Pair a, Pair b) {
      const int cmp = value(a) * cost(b) - value(b) * cost(a);
      return cmp ? cmp > 0 : a > b;
    });
    search(0, d * d, d * d, 0);
    std::cout << "k=" << d + 1 << " four-step upper " << best << ", nodes "
              << nodes << ", profiles of " << d - 1 << " middles tested "
              << memo.size() << std::endl;
    return best;
  }
};
int main() {
  for (int d = 5; d <= 7; ++d) {
    int maximum = FourSteps(d).run();
    if (maximum != d * d * (d - 2))
      throw std::runtime_error("four-step ceiling changed");
  }
}
