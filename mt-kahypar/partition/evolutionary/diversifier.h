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

#include <cmath>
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

  auto log_uniform = [&](const double low, const double high) {
    double u;
    if (context.partition.deterministic) {
      ASSERT(rng != nullptr, "Deterministic mode requires the task-local rng");
      u = std::uniform_real_distribution<double>(0.0, 1.0)(*rng);
    } else {
      u = utils::Randomize::instance().getRandomFloat(0.0, 1.0, THREAD_ID);
    }
    return std::exp(std::log(low) + u * (std::log(high) - std::log(low)));
  };

  context.coarsening.contraction_limit_multiplier = std::lround(log_uniform(32.0, 800.0));
  context.coarsening.max_allowed_weight_multiplier = log_uniform(1.0, 10.0);
  context.coarsening.maximum_shrink_factor = log_uniform(1.5, 100.0);
}

}  // namespace mt_kahypar::evolutionary
