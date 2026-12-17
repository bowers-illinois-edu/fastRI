// The sorted scores and attainable bounds are already available.
// Only gap-based rules need the extra pass over sorted scores.
namespace {
struct Record {
  int direct;
  double min_gap, min_bytes, ratio;
  int bytes = 0, method = 0, peak = 0;
  double gap = 0, full = 0, small = 0;
  std::vector<double> gaps;

  explicit Record(const double* rule) :
    direct(static_cast<int>(rule[0])), min_gap(rule[1]),
    min_bytes(rule[2]), ratio(rule[3]) {}

  void include(const double* x, int size) {
    if (direct || min_gap == 0 || !std::isfinite(min_gap)) { return; }
    for (int i = 1; i < size; ++i) {
      if (x[i] < x[i - 1]) { gaps.push_back(x[i - 1] - x[i]); }
    }
  }

  void pick_storage(Layout& layout, int budget, double distance) {
    // Compute demands before choosing. Only Layout::fit converts
    // dimensions to integer indices, after checking the budget.
    const double row_bytes = 2.0 * sizeof(Probability) * layout.rows;
    full = row_bytes * (layout.high - layout.low + 1);
    small = row_bytes * (distance + 1);
    if (!gaps.empty()) {
      auto mid = gaps.begin() + (gaps.size() - 1) / 2;
      std::nth_element(gaps.begin(), mid, gaps.end());
      gap = *mid;
    }
    method = direct;
    if (!method) {
      if (small > budget || (gap >= min_gap && small >= min_bytes)) {
        method = 1;
      } else {
        method = full <= budget && full <= ratio * small ? 2 : 3;
      }
    }
    if (method == 1) { return; }
    if (method == 3) {
      layout.low = -distance;
      layout.high = 0;
    }
    bytes = layout.fit(budget);
    if (!bytes) { method = 1; }
  }
};
}  // namespace
