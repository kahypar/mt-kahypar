/*******************************************************************************
 * MIT License
 *
 * This file is part of Mt-KaHyPar.
 *
 * Copyright (C) 2026 Nikolai Maas <nikolai.maas@kit.edu>
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 ******************************************************************************/

#include "gmock/gmock.h"

#include <atomic>
#include <cstdint>
#include <thread>
#include <vector>

#include "growt/data-structures/element_types/simple_slot.hpp"

namespace mt_kahypar {
namespace ds {

using Slot = growt::simple_slot<uint64_t, uint64_t>;

TEST(AGrowtSlot, UpdatesExpectedValueIfCASFails) {
  Slot::atomic_slot_type slot(Slot::slot_type(uint64_t(1), uint64_t(2)));
  Slot::slot_type expected(uint64_t(1), uint64_t(3));
  ASSERT_FALSE(slot.cas(expected, Slot::slot_type(uint64_t(4), uint64_t(5))));
  ASSERT_EQ(1, expected.get_key());
  ASSERT_EQ(2, expected.get_mapped());
  ASSERT_TRUE(slot.cas(expected, Slot::slot_type(uint64_t(4), uint64_t(5))));
  ASSERT_EQ(4, slot.load().get_key());
  ASSERT_EQ(5, slot.load().get_mapped());
}

// Key and value are always modified together, thus no thread
// may ever observe a key with a value that does not belong to it.
TEST(AGrowtSlot, HasAtomicLoadAndCAS) {
  static constexpr uint64_t kNumThreads = 4;
  static constexpr uint64_t kNumUpdates = 500000;
  auto value_of = [](uint64_t key) { return 3 * key; };

  Slot::atomic_slot_type slot(Slot::slot_type(uint64_t(0), uint64_t(0)));
  std::atomic<uint64_t> torn_loads(0);
  std::atomic<uint64_t> torn_cas(0);
  std::vector<std::thread> threads;
  for ( uint64_t t = 0; t < kNumThreads; ++t ) {
    threads.emplace_back([&] {
      for ( uint64_t i = 0; i < kNumUpdates; ++i ) {
        Slot::slot_type current = slot.load();
        if ( current.get_mapped() != value_of(current.get_key()) ) {
          ++torn_loads;
        }
        while ( !slot.cas(current, Slot::slot_type(
                  uint64_t(current.get_key() + 1), uint64_t(value_of(current.get_key() + 1)))) ) {
          if ( current.get_mapped() != value_of(current.get_key()) ) {
            ++torn_cas;
          }
        }
      }
    });
  }
  for ( std::thread& thread : threads ) {
    thread.join();
  }

  ASSERT_EQ(0, torn_loads.load());
  ASSERT_EQ(0, torn_cas.load());
  ASSERT_EQ(kNumThreads * kNumUpdates, slot.load().get_key());
}

}  // namespace ds
}  // namespace mt_kahypar
