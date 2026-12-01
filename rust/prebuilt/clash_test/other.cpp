// Code that uses a different instance of TBB and (partially) the same templates as Mt-KaHyPar.
#include <stdexcept>
#include <string>
#include <vector>

#include <tbb/blocked_range.h>
#include <tbb/concurrent_vector.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>
#include <tbb/parallel_sort.h>
#include <tbb/task_arena.h>

int compute_with_other_tbb() {
  std::vector<int> values(100000);
  tbb::enumerable_thread_specific<int> count(0);
  tbb::concurrent_vector<int> hits;
  tbb::task_arena arena(2);
  arena.execute([&] {
    tbb::parallel_for(tbb::blocked_range<size_t>(0, values.size()), [&](const auto& range) {
      for (size_t i = range.begin(); i < range.end(); ++i) {
        values[i] = static_cast<int>(values.size() - i);
        ++count.local();
        if (i % 1000 == 0) {
          hits.push_back(static_cast<int>(i));
        }
      }
    });
    tbb::parallel_sort(values.begin(), values.end());
  });
  try {
    throw std::runtime_error(std::to_string(hits.size()));
  } catch (const std::exception& ex) {
    if (std::string(ex.what()) != "100" || values[0] != 1) {
      return -1;
    }
  }
  int sum = 0;
  count.combine_each([&](int value) { sum += value; });
  return sum;
}
