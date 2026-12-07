/*******************************************************************************
 * MIT License
 *
 * This file is part of Mt-KaHyPar.
 *
 * Copyright (C) 2023 Nikolai Maas <nikolai.maas@kit.edu>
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

#pragma once

#include <array>
#include <thread>

#include "tbb/enumerable_thread_specific.h"

#include "mt-kahypar/datastructures/concurrent_bucket_map.h"
#include "mt-kahypar/datastructures/sparse_map.h"
#include "mt-kahypar/datastructures/streaming_vector.h"
#include "mt-kahypar/definitions.h"
#include "mt-kahypar/partition/context.h"
#include "mt-kahypar/partition/coarsening/multilevel/clustering_context.h"
#include "mt-kahypar/partition/coarsening/multilevel/concurrent_clustering_data.h"
#include "mt-kahypar/partition/coarsening/num_nodes_tracker.h"


namespace mt_kahypar {

class GuidedTwoHopClustering {
  using CacheEfficienIncidenceMap = ds::FixedSizeSparseMap<HypernodeID, RatingType>;
  using LocalCountingMap = ds::DynamicSparseMap<HypernodeID, HypernodeID>;
  using AtomicID = parallel::IntegralAtomicWrapper<HypernodeID>;

  static constexpr HypernodeID LARGE_CLUSTER_DEGREE_THRESHOLD = 1000;

  static constexpr bool debug = false;

  struct MatchingEntry {
    HypernodeID target;
    HypernodeID hn;
  };

 public:
  GuidedTwoHopClustering(const HypernodeID num_nodes, const Context& context):
    _context(context),
    _cluster_count(num_nodes, AtomicID(0)),
    _local_cluster_count(std::thread::hardware_concurrency()),
    _favorite_clusters(),
    _local_incidence_map([=] {
      return CacheEfficienIncidenceMap(3UL * std::min(UL(num_nodes), _context.coarsening.two_hop_degree_threshold), 0.0);
    }),
    _local_collected_nodes(std::thread::hardware_concurrency()) {
      if (_context.coarsening.two_hop_cluster_size < 2) {
        throw InvalidParameterException("Value for c-two-hop-cluster-size too small, must be at least 2");
      }
    }

  GuidedTwoHopClustering(const GuidedTwoHopClustering&) = delete;
  GuidedTwoHopClustering(GuidedTwoHopClustering&&) = delete;

  GuidedTwoHopClustering & operator= (const GuidedTwoHopClustering &) = delete;
  GuidedTwoHopClustering & operator= (GuidedTwoHopClustering &&) = delete;

  template<typename Hypergraph, typename DegreeSimilarityPolicy>
  void performClustering(const Hypergraph& hg,
                         const parallel::scalable_vector<HypernodeID>& node_mapping,
                         const DegreeSimilarityPolicy& similarity_policy,
                         ClusteringContext<Hypergraph>& cc,
                         bool has_fixed_vertices) {
    // reset
    tbb::parallel_invoke([&] {
      tbb::parallel_for(ID(0), hg.initialNumNodes(), [&](HypernodeID hn) {
        ASSERT(hn < _cluster_count.size());
        _cluster_count[hn] = 0;
      });
    }, [&] {
      for (auto& map: _local_cluster_count) {
        map.clear();
      }
      for (auto& bucket: _local_collected_nodes) {
        bucket.clear();
      }
    }, [&] {
      _favorite_clusters.clearParallel();
      _favorite_clusters.reserve_for_estimated_number_of_insertions(cc.currentNumNodes() / 3);
    });

    auto fill_incidence_map_for_node = [&](auto& incidence_map, const HypernodeID hn, bool& too_many_accesses) {
      if constexpr (Hypergraph::is_graph) {
        HyperedgeWeight incident_weight_sum = 0;
        for (const HyperedgeID& he : hg.incidentEdges(hn)) {
          HypernodeID neighbor = hg.edgeTarget(he);
          HypernodeID target_cluster = cc.clusterID(neighbor);
          ASSERT(target_cluster != cc.clusterID(hn));  // we only consider unmatched nodes
          incidence_map[target_cluster] += hg.edgeWeight(he);
          incident_weight_sum += hg.edgeWeight(he);
        }
        return incident_weight_sum;
      } else {
        const bool restrict_hyperedges = _context.coarsening.two_hop_restrict_hyperedges;
        size_t num_accesses = 0;
        HyperedgeWeight incident_weight_sum = 0;
        for (const HyperedgeID& he : hg.incidentEdges(hn)) {
          const HypernodeID considered_pins = hg.edgeSize(he) - 1;
          if (num_accesses + considered_pins > _context.coarsening.two_hop_degree_threshold) {
            too_many_accesses = true;
            break;
          }

          HypernodeID first_cluster = kInvalidHypernode;
          for (const HypernodeID& pin: hg.pins(he)) {
            if (pin != hn) {
              HypernodeID target_cluster = cc.clusterID(pin);
              ASSERT(target_cluster != cc.clusterID(hn));  // we only consider unmatched nodes
              if (restrict_hyperedges && first_cluster == kInvalidHypernode) {
                first_cluster = target_cluster;
              } else if (restrict_hyperedges) {
                if (first_cluster != target_cluster) {
                  first_cluster = kInvalidHypernode;
                  break;
                }
              } else {
                incidence_map[target_cluster] += static_cast<double>(hg.edgeWeight(he)) / considered_pins;
              }
            }
          }
          if (restrict_hyperedges && first_cluster != kInvalidHypernode) {
            incidence_map[first_cluster] += hg.edgeWeight(he);
          }
          num_accesses += considered_pins;
          incident_weight_sum += hg.edgeWeight(he);
        }
        return incident_weight_sum;
      }
    };

    // collect unmatched (low degree) nodes and compute their favorite cluster
    tbb::parallel_for(ID(0), hg.initialNumNodes(), [&](const HypernodeID id) {
      ASSERT(id < node_mapping.size());
      const HypernodeID hn = node_mapping[id];
      if (hg.nodeIsEnabled(hn) && cc.vertexIsUnmatched(hn)
          && hg.nodeWeight(hn) <= _context.coarsening.max_allowed_node_weight / 2
          && hg.nodeDegree(hn) <= _context.coarsening.two_hop_degree_threshold) {
        CacheEfficienIncidenceMap& incidence_map = _local_incidence_map.local();
        incidence_map.clear();

        bool too_many_accesses = false;
        const HyperedgeWeight incident_weight_sum = fill_incidence_map_for_node(incidence_map, hn, too_many_accesses);

        if (!too_many_accesses) {
          const float required_connectivity = _context.coarsening.two_hop_required_connectivity * incident_weight_sum;
          float max_connectivity = 0;
          HypernodeID best_target = kInvalidHypernode;
          for (const auto& [target_cluster, connectivity]: incidence_map) {
            if (connectivity >= required_connectivity && connectivity > max_connectivity) {
              max_connectivity = connectivity;
              best_target = target_cluster;
            }
          }
          if (best_target != kInvalidHypernode) {
            _local_collected_nodes[THREAD_ID].push_back(MatchingEntry{best_target, hn});
            _local_cluster_count[THREAD_ID][best_target]++;
          }
        }
      }
    });

    // compute the total count of incident nodes for each cluster
    tbb::parallel_for(UL(0), _local_cluster_count.size(), [&](size_t thread_id) {
      const LocalCountingMap& local_count = _local_cluster_count[thread_id];
      for (const auto& entry: local_count) {
        _cluster_count[entry.key].fetch_add(entry.value, std::memory_order_relaxed);
      }
    });

    tbb::parallel_for(UL(0), _local_collected_nodes.size(), [&](size_t thread_id) {
      vec<MatchingEntry>& local_nodes = _local_collected_nodes[thread_id];

      // insert nodes incident to "low-degree" clusters into global bucket map, so that
      // all possible contraction partners can be found
      local_nodes.erase(
        std::remove_if(local_nodes.begin(), local_nodes.end(), [&](const MatchingEntry& entry) {
          if (_cluster_count[entry.target].load(std::memory_order_relaxed) < LARGE_CLUSTER_DEGREE_THRESHOLD) {
            _favorite_clusters.insert(entry.target, MatchingEntry(entry));
            return true;
          }
          return false;
        }),
        local_nodes.end());

      // cluster nodes incident to "high-degree" clusters locally, to avoid scalability bottlenecks
      matchVerticesInBucket(hg, cc, local_nodes, similarity_policy, has_fixed_vertices);
    });

    tbb::parallel_for(UL(0), _favorite_clusters.numBuckets(), [&](const size_t bucket_id) {
      auto& bucket = _favorite_clusters.getBucket(bucket_id);
      matchVerticesInBucket(hg, cc, bucket, similarity_policy, has_fixed_vertices);
    });
  }

 private:
  template<typename Hypergraph, typename DegreeSimilarityPolicy>
  void matchVerticesInBucket(const Hypergraph& hg,
                             ClusteringContext<Hypergraph>& cc,
                             vec<MatchingEntry>& bucket,
                             const DegreeSimilarityPolicy& similarity_policy,
                             bool has_fixed_vertices) {
    auto bucket_comparator = [&](const MatchingEntry& lhs, const MatchingEntry& rhs) {
      if (lhs.target == rhs.target) {
        const PartitionID community_lhs = hg.communityID(lhs.hn);
        const PartitionID community_rhs = hg.communityID(rhs.hn);
        return community_lhs < community_rhs ||
          (community_lhs == community_rhs && similarity_policy.weightRatioForNode(hg, lhs.hn)
          < similarity_policy.weightRatioForNode(hg, rhs.hn));
      } else {
        return lhs.target < rhs.target;
      }
    };
    std::sort(bucket.begin(), bucket.end(), bucket_comparator);

    auto accept_contraction = [&](const HypernodeID u, const HypernodeID v) {  // TODO: lazy evalution
      bool accept_community = cc.may_ignore_communities || (hg.communityID(u) == hg.communityID(v));
      bool accept_similarity = similarity_policy.acceptContraction(hg, _context, u, v);
      // Note: cluster weight and fixed vertices are checked by `matchVertices`
      return accept_community && accept_similarity;
    };

    // match nodes that have the same favorite cluster
    const HypernodeID max_size = _context.coarsening.two_hop_cluster_size;
    for (size_t i = 0; i + 1 < bucket.size() && cc.shouldContinue(); ++i) {
      HypernodeID offset = 0;
      for (size_t j = i + 1; j < i + max_size && j < bucket.size() && cc.shouldContinue()
           && bucket[i].target == bucket[j].target && accept_contraction(bucket[i].hn, bucket[j].hn); ++j) {
        ASSERT((j > i + 1 || cc.vertexIsUnmatched(bucket[i].hn)) && cc.vertexIsUnmatched(bucket[j].hn));
        // Note: cluster weight and fixed vertices are checked by `matchVertices` (might not succeed)
        cc.matchVertices(hg, bucket[i].hn, bucket[j].hn, has_fixed_vertices);
        offset++;
      }
      i += offset;
    }
  }

  const Context& _context;
  vec<AtomicID> _cluster_count;
  vec<LocalCountingMap> _local_cluster_count;
  ds::ConcurrentBucketMap<MatchingEntry> _favorite_clusters;
  tbb::enumerable_thread_specific<CacheEfficienIncidenceMap> _local_incidence_map;
  vec<vec<MatchingEntry>> _local_collected_nodes;
};

}  // namespace mt_kahypar
