// Standalone tests of the upstream header, outside the installed package.
// See README.md for the pinned revision. No fastRI code is linked.
#include <algorithm>
#include <iostream>
#include <cstdint>
#include <set>
#include <stdexcept>
#include <vector>
#include "revdoor.hpp"

namespace {
using Rows = std::vector<int>;

void require(bool ok, const char* diagnostic) {
  if (!ok) {
    throw std::runtime_error(diagnostic);
  }
}

// Enumerate binary labels independently. Equal labels must not multiply
// the probability of any treated subset. All indices here are zero-based.
std::set<Rows> reference(int n, int m) {
  Rows labels(n, 0);
  std::fill(labels.end() - m, labels.end(), 1);
  std::set<Rows> subsets;
  do {
    Rows selected;
    for (int i = 0; i < n; ++i) {
      if (labels[i] == 1) {
        selected.push_back(i);
      }
    }
    subsets.insert(selected);
  } while (std::next_permutation(labels.begin(), labels.end()));
  return subsets;
}

// Check the initial assignment, every swap and exhaustion. For each
// assignment, compare an updated treated sum with a fresh calculation
// using the library's full state. Include negative and tied scores.
int check_subsets(int n, int m) {
  auto unseen = reference(n, m);
  revdoor::combinations generator(n, m);
  Rows selected = generator.state();
  Rows y(n);
  for (int i = 0; i < n; ++i) {
    y[i] = (3 * i) % 7 - 3;
  }
  int total = 0;
  for (int i : selected) {
    total += y.at(i);
  }
  int visited = 0;
  int out, in;
  do {
    require(unseen.erase(selected) == 1, "Illegal or repeated assignment");
    const Rows current = generator.state();
    require(current == selected, "Swap disagrees with generator state");
    int fresh = 0;
    for (int i : current) {
      fresh += y.at(i);
    }
    require(total == fresh, "Incorrect incremental treated sum");
    ++visited;
    if (!generator.step(&out, &in)) {
      break;
    }
    auto leaving = std::find(selected.begin(), selected.end(), out);
    require(leaving != selected.end(), "Departing unit was untreated");
    require(std::find(selected.begin(), selected.end(), in) == selected.end(),
            "Entering unit was already treated");
    *leaving = in;
    std::sort(selected.begin(), selected.end());
    total -= y.at(out);
    total += y.at(in);
  } while (true);
  require(unseen.empty(), "Missing assignment");
  return visited;
}

// For Y = 1,2,3,4 the two assignments with sum 5 have ranges 1 and 3.
// We must keep both ties in the upper tail and be able to tell the
// assignments apart for a statistic that is not a treated sum.
void check_tails() {
  revdoor::combinations generator(4, 2);
  int ties = 0, above = 0, widest = 0;
  int upper = 0, lower = 0;
  int out, in;
  do {
    const Rows rows = generator.state();
    const int sum = rows[0] + rows[1] + 2;
    ties += sum == 5;
    above += sum > 5;
    widest += rows[1] - rows[0] >= 3;
    // Only unit 1 has a nonzero outcome in this second example. The
    // upper and lower tails now differ at the observed value of 10.
    const int spike = rows[0] == 0 ? 10 : 0;
    upper += spike >= 10;
    lower += spike <= 10;
  } while (generator.step(&out, &in));
  require(ties == 2 && above == 2 && widest == 1, "Incorrect exact tails");
  require(upper == 3 && lower == 6, "Incorrect direction of comparison");
}

// In docs/decimal-ties.md the observation treats units 4, 5, 7 and 8.
// Multiplying by 10 * 2^40 makes tenths and a decrement of 2^-40
// exact integers. The decrement of 10 in these units breaks one tie.
void check_tenths(bool reverse, bool lower_third) {
  const std::int64_t scale = std::int64_t{1} << 40;
  Rows ids = {1, 2, 3, 4, 5, 6, 7, 8};
  if (reverse) {
    std::reverse(ids.begin(), ids.end());
  }
  std::vector<std::int64_t> units;
  std::vector<double> y;
  double observed = 0;
  for (int id : ids) {
    const bool lowered = lower_third && id == 3;
    units.push_back(id * scale - (lowered ? 10 : 0));
    y.push_back(id / 10.0 - (lowered ? 1.0 / scale : 0));
    if (id == 4 || id == 5 || id == 7 || id == 8) {
      observed += y.back();
    }
  }
  std::cout << "Reverse rows " << reverse << ", lower third outcome " << lower_third << "\n";
  revdoor::combinations generator(8, 4);
  std::int64_t total = 0;
  double decimal = 0;
  for (int i : generator.state()) {
    total += units[i];
    decimal += y[i];
  }
  int count = 0, exact = 0, recomputed = 0, updated = 0;
  int out, in;
  do {
    double fresh = 0;
    std::int64_t check = 0;
    const Rows rows = generator.state();
    for (int i : rows) {
      fresh += y[i];
      check += units[i];
    }
    require(check == total, "Integer sum changed during swaps");
    const bool hit = total >= 24 * scale;
    // Rounding can vary by platform. Report each disagreement even
    // when two mistakes cancel out in the final p-value.
    if ((fresh >= observed) != hit || (decimal >= observed) != hit) {
      std::cout << "  treated";
      for (int i : rows) {
        std::cout << " " << ids[i];
      }
      std::cout << " exact " << hit << " fresh " << (fresh >= observed)
                << " updated " << (decimal >= observed) << "\n";
    }
    ++count;
    exact += hit;
    recomputed += fresh >= observed;
    updated += decimal >= observed;
    if (!generator.step(&out, &in)) {
      break;
    }
    total -= units[out];
    total += units[in];
    decimal -= y[out];
    decimal += y[in];
  } while (true);
  require(count == 70 && exact == (lower_third ? 3 : 4), "Incorrect exact upper tail");
  std::cout << "Exact " << exact << "/70, recomputed decimals "
            << recomputed << "/70, updated decimals " << updated << "/70\n";
}
}

int main() {
  int designs = 0, assignments = 0;
  // Upstream requires 1 < m < n. Do not rely on the header's assertions
  // to reject unsupported cases in a build with NDEBUG.
  for (int n = 3; n <= 12; ++n) {
    for (int m = 2; m < n; ++m) {
      assignments += check_subsets(n, m);
      ++designs;
    }
  }
  check_tails();
  for (bool reverse : {false, true}) {
    check_tenths(reverse, false);
    check_tenths(reverse, true);
  }
  std::cout << designs << " designs, " << assignments << " assignments\n";
}
