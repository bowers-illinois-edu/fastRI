// Reuse ArrayTable with columns -gap through 0. Within each row
// subtract the best sum attainable for that count. The same suffix
// can complete either choice, so a larger loss cannot reach the target.
namespace {
class NarrowTable {
  ArrayTable table;
  double low;

public:
  explicit NarrowTable(const Layout& layout) : table(layout), low(layout.low) {}

  bool empty() const { return table.empty(); }
  int size() const { return table.size(); }

  void retain(int used, double offset, Probability mass, std::size_t limit) {
    // Treat a failed mathematical bound as an error before any indexing.
    if (offset < low || offset > 0) { throw Failure::bounds; }
    table.retain(used, offset, mass, limit);
  }

  template<class Bounds, class Visit>
  void consume(const Bounds& bounds, Visit visit) {
    // ArrayTable requests one range per row, then visits it in order.
    // Clamp wide spans as doubles before computing integer indices.
    double best = 0;
    table.consume([&](int used) {
      const auto range = bounds(used);
      best = range.second;
      return std::make_pair(std::max(low, range.first - best), 0.0);
    }, [&](int used, double offset, Probability prior) {
      visit(used, best + offset, prior);
    });
  }
};
}  // namespace
