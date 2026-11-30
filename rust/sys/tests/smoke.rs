//! Port of `lib/examples/partition_c_example.c`, using generated graphs.

// the helper functions consist almost exclusively of FFI calls
#![allow(unsafe_op_in_unsafe_fn)]

use std::ffi::{CStr, CString};
use std::ptr;

use mtkahypar_sys::*;

const NO_ERROR: mt_kahypar_error_t = mt_kahypar_error_t {
    msg: ptr::null(),
    msg_len: 0,
    status: mt_kahypar_status_t::SUCCESS,
};

unsafe fn message(error: &mt_kahypar_error_t) -> String {
    if error.msg.is_null() {
        return String::new();
    }
    let message = CStr::from_ptr(error.msg).to_string_lossy().into_owned();
    assert_eq!(message.len(), error.msg_len);
    message
}

/// Edges of a grid with `n * n` nodes.
fn grid_edges(n: u64) -> Vec<u64> {
    let mut edges = Vec::new();
    for y in 0..n {
        for x in 0..n {
            let node = y * n + x;
            if x + 1 < n {
                edges.extend([node, node + 1]);
            }
            if y + 1 < n {
                edges.extend([node, node + n]);
            }
        }
    }
    edges
}

unsafe fn create_context(
    preset: mt_kahypar_preset_type_t,
    k: i32,
    objective: mt_kahypar_objective_t,
) -> *mut mt_kahypar_context_t {
    let context = mt_kahypar_context_from_preset(preset);
    assert!(!context.is_null());
    mt_kahypar_set_partitioning_parameters(context, k, 0.03, objective);
    assert_eq!(mt_kahypar_get_preset(context), preset);
    assert_eq!(mt_kahypar_get_num_blocks(context), k);
    assert_eq!(mt_kahypar_get_epsilon(context), 0.03);
    assert_eq!(mt_kahypar_get_objective(context), objective);
    context
}

/// Checks the partition independently of the library and frees all objects.
unsafe fn partition_and_check(
    hypergraph: mt_kahypar_hypergraph_t,
    context: *mut mt_kahypar_context_t,
    nets: &[&[u64]],
    k: i32,
) {
    let mut error = NO_ERROR;
    let partitioned = mt_kahypar_partition(hypergraph, context, &mut error);
    assert!(!partitioned.partitioned_hg.is_null(), "{}", message(&error));

    let num_nodes = mt_kahypar_num_hypernodes(hypergraph) as usize;
    let mut blocks = vec![-1; num_nodes];
    mt_kahypar_get_partition(partitioned, blocks.as_mut_ptr());
    assert!(blocks.iter().all(|&block| (0..k).contains(&block)));

    let mut sizes = vec![0; k as usize];
    for &block in &blocks {
        sizes[block as usize] += 1;
    }
    let mut weights = vec![0; k as usize];
    mt_kahypar_get_block_weights(partitioned, weights.as_mut_ptr());
    assert_eq!(sizes, weights);
    assert!(mt_kahypar_imbalance(partitioned, context) <= 0.03 + 1e-9);

    let mut cut = 0;
    let mut km1 = 0;
    for net in nets {
        let mut connected: Vec<_> = net.iter().map(|&pin| blocks[pin as usize]).collect();
        connected.sort_unstable();
        connected.dedup();
        cut += (connected.len() > 1) as i32;
        km1 += connected.len() as i32 - 1;
    }
    assert!(cut > 0);
    assert_eq!(mt_kahypar_cut(partitioned), cut);
    assert_eq!(mt_kahypar_km1(partitioned), km1);

    mt_kahypar_free_partitioned_hypergraph(partitioned);
    mt_kahypar_free_hypergraph(hypergraph);
    mt_kahypar_free_context(context);
}

unsafe fn partition_graph(preset: mt_kahypar_preset_type_t) {
    let edges = grid_edges(30);
    let context = create_context(preset, 4, mt_kahypar_objective_t::CUT);
    let mut error = NO_ERROR;
    let graph = mt_kahypar_create_graph(
        context,
        900,
        edges.len() as u64 / 2,
        edges.as_ptr(),
        ptr::null(),
        ptr::null(),
        &mut error,
    );
    assert!(!graph.hypergraph.is_null(), "{}", message(&error));
    assert!(mt_kahypar_is_graph(graph));
    let nets: Vec<&[u64]> = edges.chunks(2).collect();
    partition_and_check(graph, context, &nets, 4);
}

unsafe fn partition_hypergraph(preset: mt_kahypar_preset_type_t) {
    // each net contains four consecutive nodes
    let (n, m) = (600u64, 597u64);
    let pins: Vec<u64> = (0..m).flat_map(|net| net..net + 4).collect();
    let indices: Vec<usize> = (0..=m as usize).map(|net| 4 * net).collect();
    let context = create_context(preset, 3, mt_kahypar_objective_t::KM1);
    let mut error = NO_ERROR;
    let hypergraph = mt_kahypar_create_hypergraph(
        context,
        n,
        m,
        indices.as_ptr(),
        pins.as_ptr(),
        ptr::null(),
        ptr::null(),
        &mut error,
    );
    assert!(!hypergraph.hypergraph.is_null(), "{}", message(&error));
    assert!(!mt_kahypar_is_graph(hypergraph));
    assert_eq!(mt_kahypar_num_pins(hypergraph), 4 * m);
    let nets: Vec<&[u64]> = pins.chunks(4).collect();
    partition_and_check(hypergraph, context, &nets, 3);
}

unsafe fn errors_are_reported() {
    let context = mt_kahypar_context_from_preset(mt_kahypar_preset_type_t::DEFAULT);
    let mut error = NO_ERROR;
    let value = CString::new("not a number").unwrap();
    let parameter = mt_kahypar_context_parameter_type_t::NUM_BLOCKS;
    let status = mt_kahypar_set_context_parameter(context, parameter, value.as_ptr(), &mut error);
    assert_eq!(status, mt_kahypar_status_t::INVALID_PARAMETER);
    assert_eq!(error.status, status);
    assert!(message(&error).contains("not a number"));
    mt_kahypar_free_error_content(&mut error);

    let mut error = NO_ERROR;
    let file = CString::new("this_file_does_not_exist.hgr").unwrap();
    let format = mt_kahypar_file_format_type_t::HMETIS;
    let hypergraph =
        mt_kahypar_read_hypergraph_from_file(file.as_ptr(), context, format, &mut error);
    assert!(hypergraph.hypergraph.is_null());
    assert_eq!(error.status, mt_kahypar_status_t::INVALID_INPUT);
    assert!(!message(&error).is_empty());
    mt_kahypar_free_error_content(&mut error);
    mt_kahypar_free_context(context);
}

// The library has global state, therefore everything is executed by a single test.
#[test]
fn partitioning_works() {
    unsafe {
        mt_kahypar_initialize(2, true);
        mt_kahypar_set_seed(42);
        errors_are_reported();
        for preset in [
            mt_kahypar_preset_type_t::DETERMINISTIC,
            mt_kahypar_preset_type_t::DEFAULT,
            mt_kahypar_preset_type_t::QUALITY,
            mt_kahypar_preset_type_t::HIGHEST_QUALITY,
        ] {
            partition_graph(preset);
            partition_hypergraph(preset);
        }
    }
}
