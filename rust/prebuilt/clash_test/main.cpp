// Verifies that Mt-KaHyPar works in a program that contains another instance of TBB.
#include <cstdint>
#include <cstdio>
#include <vector>

#include "mtkahypar.h"

int compute_with_other_tbb();

int main() {
  if (compute_with_other_tbb() != 100000) return 1;

  mt_kahypar_initialize(2, true);
  std::vector<mt_kahypar_hypernode_id_t> pins;
  std::vector<size_t> indices = { 0 };
  for (mt_kahypar_hypernode_id_t net = 0; net < 2997; ++net) {
    for (int i = 0; i < 4; ++i) pins.push_back(net + i);
    indices.push_back(pins.size());
  }
  for (auto preset : { DETERMINISTIC, DEFAULT, QUALITY, HIGHEST_QUALITY }) {
    mt_kahypar_error_t error{};
    mt_kahypar_context_t* context = mt_kahypar_context_from_preset(preset);
    mt_kahypar_set_partitioning_parameters(context, 4, 0.03, KM1);
    mt_kahypar_hypergraph_t hypergraph = mt_kahypar_create_hypergraph(
      context, 3000, 2997, indices.data(), pins.data(), nullptr, nullptr, &error);
    mt_kahypar_partitioned_hypergraph_t partition = mt_kahypar_partition(hypergraph, context, &error);
    if (partition.partitioned_hg == nullptr || mt_kahypar_km1(partition) <= 0) return 2;
    // reported via an exception that is caught internally
    if (mt_kahypar_set_context_parameter(context, NUM_BLOCKS, "invalid", &error) != INVALID_PARAMETER) return 3;
    mt_kahypar_free_error_content(&error);
    mt_kahypar_free_partitioned_hypergraph(partition);
    mt_kahypar_free_hypergraph(hypergraph);
    mt_kahypar_free_context(context);
  }

  if (compute_with_other_tbb() != 100000) return 4;
  std::puts("no clashes");
  return 0;
}
