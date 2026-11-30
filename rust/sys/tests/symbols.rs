//! Verifies that all functions of the C interface are available in the linked library.

use mtkahypar_sys::*;

macro_rules! addresses {
    ($($name:ident),* $(,)?) => {
        [$((stringify!($name), $name as *const ())),*]
    };
}

#[test]
fn all_functions_can_be_linked() {
    let functions = addresses![
        mt_kahypar_free_context,
        mt_kahypar_context_from_file,
        mt_kahypar_context_from_preset,
        mt_kahypar_set_context_parameter,
        mt_kahypar_set_partitioning_parameters,
        mt_kahypar_get_preset,
        mt_kahypar_get_num_blocks,
        mt_kahypar_get_epsilon,
        mt_kahypar_get_objective,
        mt_kahypar_set_seed,
        mt_kahypar_set_individual_target_block_weights,
        mt_kahypar_initialize,
        mt_kahypar_terminate,
        mt_kahypar_free_error_content,
        mt_kahypar_read_hypergraph_from_file,
        mt_kahypar_read_target_graph_from_file,
        mt_kahypar_create_hypergraph,
        mt_kahypar_create_graph,
        mt_kahypar_create_target_graph,
        mt_kahypar_free_hypergraph,
        mt_kahypar_free_target_graph,
        mt_kahypar_num_hypernodes,
        mt_kahypar_num_hyperedges,
        mt_kahypar_num_pins,
        mt_kahypar_hypergraph_weight,
        mt_kahypar_hypernode_degree,
        mt_kahypar_hypernode_weight,
        mt_kahypar_hyperedge_size,
        mt_kahypar_hyperedge_weight,
        mt_kahypar_get_incident_hyperedges,
        mt_kahypar_get_hyperedge_pins,
        mt_kahypar_is_graph,
        mt_kahypar_edge_source,
        mt_kahypar_edge_target,
        mt_kahypar_add_fixed_vertices,
        mt_kahypar_read_fixed_vertices_from_file,
        mt_kahypar_add_fixed_vertices_from_file,
        mt_kahypar_remove_fixed_vertices,
        mt_kahypar_is_fixed_vertex,
        mt_kahypar_fixed_vertex_block,
        mt_kahypar_check_compatibility,
        mt_kahypar_partition,
        mt_kahypar_map,
        mt_kahypar_check_partition_compatibility,
        mt_kahypar_improve_partition,
        mt_kahypar_improve_mapping,
        mt_kahypar_create_partitioned_hypergraph,
        mt_kahypar_read_partition_from_file,
        mt_kahypar_write_partition_to_file,
        mt_kahypar_num_blocks,
        mt_kahypar_block_weight,
        mt_kahypar_block_id,
        mt_kahypar_num_incident_cut_hyperedges,
        mt_kahypar_connectivity,
        mt_kahypar_num_pins_in_block,
        mt_kahypar_get_partition,
        mt_kahypar_get_block_weights,
        mt_kahypar_imbalance,
        mt_kahypar_cut,
        mt_kahypar_km1,
        mt_kahypar_soed,
        mt_kahypar_steiner_tree,
        mt_kahypar_free_partitioned_hypergraph,
    ];
    for (name, address) in functions {
        assert!(!std::hint::black_box(address).is_null(), "{name} is null");
    }

    let num_declared = include_str!("../src/bindings.rs")
        .matches("pub fn ")
        .count();
    assert_eq!(
        num_declared,
        functions.len(),
        "the list of functions is outdated"
    );
}
