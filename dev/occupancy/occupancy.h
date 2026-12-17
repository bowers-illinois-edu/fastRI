// Switch only once and only after all choices for a tied score.
// Keep unreduced partial totals in the map until we actually switch.
#include <type_traits>
#include <cstdint>
namespace {
struct Record {
  int at, ppm;
  bool narrow;
  int bytes = 0, peak = 0, moves = 0, transferred = 0;
  int cells = 0, layers = 0, layer = 0, capacity = 0;

  void prepare(Layout& layout, int budget) {
    capacity = layout.fit(budget);
    if (!capacity) { return; }
    // Divide by the capacity of one table. The second is scratch
    // space. A fractional cell means we must wait for one more entry.
    cells = layout.rows * layout.columns;
    if (ppm > 0) {
      at = int((std::int64_t(cells) * ppm + 999999) / 1000000);
    }
  }
};

template<class Storage>
class Adaptive {
  MapTable states;
  std::unique_ptr<Storage> array;

public:
  explicit Adaptive(const Layout& layout) : states(layout) {}
  bool empty() const { return array ? array->empty() : states.empty(); }
  int size() const { return array ? array->size() : states.size(); }
  bool shifted() const { return array && std::is_same_v<Storage, NarrowTable>; }

  void retain(int used, double value, Probability mass, std::size_t limit) {
    if (array) {
      array->retain(used, value, mass, limit);
    } else {
      states.retain(used, value, mass, limit);
    }
  }

  template<class Bounds, class Visit>
  void consume(const Bounds& bounds, Visit visit) {
    if (array) {
      array->consume(bounds, visit);
    } else {
      states.consume(bounds, visit);
    }
  }

  template<class Best>
  void promote(Adaptive& next, const Layout& layout, int limit, Record& run, Best best) {
    if (array || states.size() < run.at) { return; }
    array = std::make_unique<Storage>(layout);
    next.array = std::make_unique<Storage>(layout);
    run.bytes = run.capacity;
    run.layer = run.layers;
    ++run.moves;
    states.consume(nullptr, [&](int used, double total, Probability mass) {
      if constexpr (std::is_same_v<Storage, NarrowTable>) {
        total -= best(used);
      }
      array->retain(used, total, mass, limit);
      ++run.transferred;
    });
  }
};
}  // namespace
