#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Integer = std::uint64_t;
constexpr Integer scale = 1000000;

Integer integer_sqrt(Integer n) {
  auto v = static_cast<Integer>(std::sqrt(static_cast<long double>(n)));
  while ((v + 1) <= n / (v + 1))
    ++v;
  while (v > n / v)
    --v;
  return v;
}

// The largest fixed-width product is 64*65535*scale^2 < 2^63.
// Root estimates are corrected by integer division before they are used.
void certify(int low, int high) {
  int d = high - 1;
  std::vector<int> rank(d + 1, d), second(d + 1, d), clipped(d + 1, 1);
  for (int j = 1; j <= d; ++j) {
    rank[j] = std::min(d, 4 + (2 * high - 3) / j);
    if (j >= 3) {
      int span = j >= 5 ? j : j - 1;
      rank[j] = std::min({rank[j], j + d / j, 1 + d / span});
      second[j] = std::min(second[j - 1], j + d / span);
    }
    rank[j] = std::min(rank[j], rank[j - 1]);
  }
  int limit = 0;
  for (int j = 1; j <= d; ++j) {
    while (limit < d && rank[limit + 1] >= second[j])
      ++limit;
    clipped[j] = std::max(1, std::min(limit, j));
  }
  std::vector<Integer> w(d + 1), image(d + 1), prefix(d + 1);
  for (int j = 1; j <= d; ++j)
    w[j] = j;
  auto multiply = [&]() {
    for (int j = 1; j <= d; ++j)
      prefix[j] = prefix[j - 1] + w[rank[j]];
    for (int j = 1; j <= d; ++j) {
      Integer v = w[d] + (clipped[j] - 1) * w[second[j]] +
                  (prefix[j] - prefix[clipped[j]]);
      image[j] = std::max(image[j - 1], v);
    }
  };
  for (int i = 0; i < 64; ++i) {
    multiply();
    for (int j = 1; j <= d; ++j)
      w[j] = std::max(Integer(1), (w[j] + image[j] * scale / image[d]) / 2);
  }
  multiply();
  const Integer root = integer_sqrt(64 * Integer(low) * scale * scale);
  if (low == 10000 && high == low) {
    for (int t = 1; t <= d; ++t) {
      if (25 * image[t] > 3847 * w[t] ||
          625 * Integer(t) * w[d] > Integer(3847) * 3847 * w[t])
        throw std::runtime_error("individual k=10000 coefficient");
    }
  }
  for (int t = 1; t <= d; ++t) {
    if (5 * scale * image[t] > root * w[t])
      throw std::runtime_error(
          "mixed-rank supervector failed at " + std::to_string(low) + ".." +
          std::to_string(high) + ", t=" + std::to_string(t) + ", ratio " +
          std::to_string(double(image[t]) / double(w[t])));
    if (25 * Integer(t) * w[d] > 64 * Integer(low) * w[t])
      throw std::runtime_error("initial vector comparison failed");
  }
}

int main() {
  certify(10000, 10000);
  std::cout << "k=10000: general edge coefficient at most 3847/50 = 76.94\n";
  int bins = 0;
  std::uint64_t rows = 0;
  for (int low = 1025; low <= 65535;) {
    int high = std::min(65535, low + low / 120);
    certify(low, high);
    rows += high - 1;
    ++bins;
    low = high + 1;
  }
  std::cout << "uniform 4/5 coefficient: k=1025..65535, " << bins
            << " intervals, " << rows << " certified rows\n";
}
