// Only the standalone probe includes this file. The table order is
// (treated count, partial sum) both before and after the transfer.
#include <type_traits>
namespace {

struct Record {
  int at;
  int capacity = 0;
  int bytes = 0;
  int peak = 0;
  int moves = 0;
  int transferred = 0;
};

class ChangingTable {
  MapTable states;
  std::unique_ptr<ArrayTable> array;

public:
  explicit ChangingTable(const Layout& layout) : states(layout) {}

  bool empty() const { return array ? array->empty() : states.empty(); }
  int size() const { return array ? array->size() : states.size(); }

  void retain(int used, double sum, Probability mass, std::size_t limit) {
    if (array) {
      array->retain(used, sum, mass, limit);
    } else {
      states.retain(used, sum, mass, limit);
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

  void promote(ChangingTable& empty_table, const Layout& layout,
               int limit, Record& run) {
    if (array || states.size() < run.at) { return; }
    // Only the current map contains entries at this point. Allocate
    // both buffers after the byte check and before transferring mass.
    array = std::make_unique<ArrayTable>(layout);
    empty_table.array = std::make_unique<ArrayTable>(layout);
    run.bytes = run.capacity;
    ++run.moves;
    states.consume(nullptr, [&](int used, double sum, Probability mass) {
      array->retain(used, sum, mass, limit);
      ++run.transferred;
    });
  }
};

}  // namespace
