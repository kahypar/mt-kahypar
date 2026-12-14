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

#include <limits>
#include <utility>
#include <vector>

#include "mt-kahypar/definitions.h"
#include "mt-kahypar/partition/metrics.h"

namespace mt_kahypar {
class Individual {
 private:
  static constexpr bool debug = false;

 public:
  Individual() :
    _partition(),
    _cut_edges(),
    _strong_cut_edges(),
    _fitness() { }

  explicit Individual(const HyperedgeWeight fitness) :
    _partition(),
    _cut_edges(),
    _strong_cut_edges(),
    _fitness(fitness) { }

  explicit Individual(const std::vector<PartitionID>& partition) :
    _partition(std::move(partition)),
    _cut_edges(),
    _strong_cut_edges(),
    _fitness(std::numeric_limits<HyperedgeWeight>::max()) { }

  //TODO get actual type here
  template<typename PartitionedHypergraph>
  explicit Individual(const PartitionedHypergraph& hypergraph, const Context& context) :
    _partition(),
    _cut_edges(),
    _strong_cut_edges(),
    _fitness() {
    for (const HypernodeID& hn : hypergraph.nodes()) {
      // TODO: Fix indexing/size with preprocessed hypergraphs
      _partition.push_back(hypergraph.partID(hn));
    }

    _fitness = metrics::quality(hypergraph, context);

    for (const HyperedgeID& he : hypergraph.edges()) {
      if (hypergraph.connectivity(he) > 1) {
        _cut_edges.push_back(he);
        // The general idea is to add the connectivity (#blocks - 1)
        // instead of the # of blocks (However there should not be that much of a difference)
        // Edit: For Test Purposes this loop starts with 1.
        for (PartitionID i = 1; i < hypergraph.connectivity(he); ++i) {
          _strong_cut_edges.push_back(he);
        }
      }
    }
    DBG << "New individual" << V(_fitness);
  }

  Individual(const Individual&) = delete;
  Individual& operator= (const Individual&) = delete;

  Individual(Individual&&) = default;
  Individual& operator= (Individual&&) = default;

  inline HyperedgeWeight fitness() const {
    ASSERT(_fitness != std::numeric_limits<HyperedgeWeight>::max());
    return _fitness;
  }


  inline const std::vector<PartitionID> & partition() const {
    ASSERT(!_partition.empty());
    return _partition;
  }
  inline const std::vector<HyperedgeID> & cutEdges() const {
    ASSERT(!_cut_edges.empty());
    return _cut_edges;
  }

  inline const std::vector<HyperedgeID> & strongCutEdges() const {
    ASSERT(!_strong_cut_edges.empty());
    return _strong_cut_edges;
  }
  inline int birthIteration() const {
    return _birth_iteration;
  }
  inline void setBirthIteration(int iter) {
    _birth_iteration = iter;
  }
  inline const std::string& originOperator() const {
    return _origin_operator;
  }
  inline void setOriginOperator(const std::string& op) {
    _origin_operator = op;
  }
  inline HyperedgeWeight parentBestFitness() const {
    return _parent_best_fitness;
  }
  inline void setParentBestFitness(HyperedgeWeight fit) {
    _parent_best_fitness = fit;
  }
  inline size_t distToParent() const {
    return _dist_to_parent;
  }
  inline void setDistToParent(size_t dist) {
    _dist_to_parent = dist;
  }
  inline size_t strongDistToParent() const {
    return _strong_dist_to_parent;
  }
  inline void setStrongDistToParent(size_t dist) {
    _strong_dist_to_parent = dist;
  }
  inline HypernodeID contractionLimitMultiplier() const {
    return _contraction_limit_multiplier;
  }
  inline double maxAllowedWeightMultiplier() const {
    return _max_allowed_weight_multiplier;
  }
  inline double maximumShrinkFactor() const {
    return _maximum_shrink_factor;
  }
  inline void setCoarseningParameters(HypernodeID contraction_limit_multiplier, double max_allowed_weight_multiplier,
                                      double maximum_shrink_factor) {
    _contraction_limit_multiplier = contraction_limit_multiplier;
    _max_allowed_weight_multiplier = max_allowed_weight_multiplier;
    _maximum_shrink_factor = maximum_shrink_factor;
  }
  inline long long durationMs() const {
    return _duration_ms;
  }
  inline void setDurationMs(long long duration_ms) {
    _duration_ms = duration_ms;
  }
  inline void print() const {
    LOG << "Fitness:" << _fitness << " Origin:" << _origin_operator << " Born:" << _birth_iteration;
  }
  inline void printDebug() const {
    LOG << "Fitness:" << _fitness;
    LOG << "Partition :---------------------------------------";
    for (const PartitionID part : _partition) {
      LLOG << part;
    }
    LOG << "\n--------------------------------------------------";
    LOG << "Cut Edges :---------------------------------------";
    for (const HyperedgeID cut_edge : _cut_edges) {
      LLOG << cut_edge;
    }
    LOG << "\n--------------------------------------------------";
    LOG << "Strong Cut Edges :--------------------------------";
    for (const HyperedgeID strong_cut_edge :  _strong_cut_edges) {
      LLOG << strong_cut_edge;
    }
    LOG << "\n--------------------------------------------------";
  }

  // NM: after changing to shared_ptr, copying Individuals should never be necessary => delete method
  Individual copy() const = delete;

 private:
  std::vector<PartitionID> _partition;
  // NM: do we actually need both _cut_edges and _strong_cut_edges?
  std::vector<HyperedgeID> _cut_edges;
  std::vector<HyperedgeID> _strong_cut_edges;
  HyperedgeWeight _fitness;
  int _birth_iteration = 0;
  std::string _origin_operator = "Initial";
  HyperedgeWeight _parent_best_fitness = 0;
  size_t _dist_to_parent = 0;
  size_t _strong_dist_to_parent = 0;
  HypernodeID _contraction_limit_multiplier = 0;
  double _max_allowed_weight_multiplier = 0.0;
  double _maximum_shrink_factor = 0.0;
  long long _duration_ms = 0;
};
std::ostream& operator<< (std::ostream& os, const Individual& individual);
using Individuals = std::vector<std::shared_ptr<Individual>>;
using Parents = std::pair<const Individual&, const Individual&>;
}  // namespace mt_kahypar