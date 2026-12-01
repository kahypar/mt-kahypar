/*******************************************************************************
 * This file is part of KaHyPar.
 *
 * Copyright (C) 2017 Sebastian Schlag <sebastian.schlag@kit.edu>
 * Copyright (C) 2017 Robin Andre <robinandre1995@web.de>
 *
 * KaHyPar is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * KaHyPar is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with KaHyPar.  If not, see <http://www.gnu.org/licenses/>.
 *
******************************************************************************/
#pragma once

#include <random>

#include "mt-kahypar/macros.h"
#include "mt-kahypar/partition/context.h"
#include "mt-kahypar/utils/randomize.h"

namespace mt_kahypar::evolutionary {

inline void diversify(Context& context, const int iteration, std::mt19937* rng) {
  const int interval = context.evolutionary.diversify_interval;
  if (interval <= 0 || iteration % interval != 0) {
    return;
  }

  if (context.partition.deterministic) {
    ASSERT(rng != nullptr, "Deterministic mode requires the task-local rng");
    context.coarsening.contraction_limit_multiplier = std::uniform_int_distribution<int>(100, 160)(*rng);
    context.coarsening.max_allowed_weight_multiplier = std::uniform_real_distribution<double>(1.0, 3.25)(*rng);
  } else {
    utils::Randomize& rand = utils::Randomize::instance();
    context.coarsening.contraction_limit_multiplier = rand.getRandomInt(100, 160, THREAD_ID);
    context.coarsening.max_allowed_weight_multiplier = rand.getRandomFloat(1.0, 3.25, THREAD_ID);
  }
}

}  // namespace mt_kahypar::evolutionary
