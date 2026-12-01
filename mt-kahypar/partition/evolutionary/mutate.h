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

#include <vector>

#include "combine.h"
#include "mt-kahypar/partition/partitioner.h"

namespace mt_kahypar::mutate {
  static constexpr bool debug = false;

  template<typename TypeTraits>
  std::shared_ptr<Individual> vCycle(typename TypeTraits::Hypergraph& hypergraph, const std::vector<PartitionID>& ind_partition, TargetGraph* target_graph, Context context) {
    typename TypeTraits::PartitionedHypergraph partitioned_hypergraph(context.partition.k, hypergraph);

    vec<PartitionID> comms(hypergraph.initialNumNodes());  // NM: seems to be a copy of ind_partition, is this necessary?
    std::unordered_map<PartitionID, int> comm_to_block;
    for (const HypernodeID& hn : hypergraph.nodes()) {
      partitioned_hypergraph.setOnlyNodePart(hn, ind_partition[hn]);
      comms[hn] = ind_partition[hn];
    }
    for (PartitionID i = 0; i < context.partition.k; i++) {
      comm_to_block[i] = i;
    }
    return combine::runEvolutionVCycle<TypeTraits>(partitioned_hypergraph, hypergraph, comms, context, comm_to_block, target_graph);
  }

  template<typename TypeTraits>
  std::shared_ptr<Individual> vCycleWithNewInitialPartitioning(typename TypeTraits::Hypergraph& hypergraph, const std::vector<PartitionID>& ind_partition, TargetGraph* target_graph, Context context) {
    vec<PartitionID> comms(hypergraph.initialNumNodes());
    for (const HypernodeID& hn : hypergraph.nodes()) {
      comms[hn] = ind_partition[hn];
    }
    hypergraph.setCommunityIDs(std::move(comms));
    Context mut_context(context);
    if (!mut_context.partition.use_individual_part_weights) {
      mut_context.partition.max_part_weights.clear();
    }
    mut_context.setupPartWeights(hypergraph.totalWeight());
    mut_context.setupContractionLimit(hypergraph.totalWeight());
    vec<EdgeMetadata> edge_md;
    typename TypeTraits::PartitionedHypergraph partitioned_hypergraph = Multilevel<TypeTraits>::partition(
        hypergraph, std::move(edge_md), mut_context, target_graph);

    return std::make_shared<Individual>(partitioned_hypergraph, mut_context);
  }
}
