# Reading and source guide

Start with the literature comparison and statements in the main paper
[hexagon:2611.01515v1](https://hexagonmath.org/2611.01515v1). For E4,
follow the reductions and projected-search example into the delay proofs.
For E6, read the implicit-alphabet contract before the finite-slot and graph
applications. The complete tree and unicyclic background uses the bracelet
oracle in the technical companion
[hexagon:2611.01504v1](https://hexagonmath.org/2611.01504v1).

The [manuscripts in this package](../README.md#later-manuscripts-in-this-directory)
include a clarification of the accelerated candidate scan and a citation
from the companion back to the main paper. The added citation shifts some
bibliography numbers. The statements, proofs, section numbers and theorem
numbers in the companion remain unchanged.

The 44 technical source files form the eight sections below. E1, E3 and E5
are supporting appendix results; E2 supplies the required in-place support.
No separate priority claim is made for every numbered supporting result.

| Companion part | Topic | Editable fragments |
| --- | --- | --- |
| S-A | Classical constructions and functional-digraph algorithms | [classic_response.tex](../manuscript/appendix_sources/classic_response.tex), [linear_local.tex](../manuscript/appendix_sources/linear_local.tex), [linear_arbitrary.tex](../manuscript/appendix_sources/linear_arbitrary.tex), [inplace_support.tex](../manuscript/appendix_sources/inplace_support.tex), [linear_bit.tex](../manuscript/appendix_sources/linear_bit.tex), [rotation_adjacency.tex](../manuscript/appendix_sources/rotation_adjacency.tex), [partial_adjacency.tex](../manuscript/appendix_sources/partial_adjacency.tex), [koc_comparison.tex](../manuscript/appendix_sources/koc_comparison.tex), [restricted_generation.tex](../manuscript/appendix_sources/restricted_generation.tex), [dpt_tree_conversion.tex](../manuscript/appendix_sources/dpt_tree_conversion.tex), [dpt_order.tex](../manuscript/appendix_sources/dpt_order.tex), [dpt_normalization.tex](../manuscript/appendix_sources/dpt_normalization.tex) |
| S-B | Canonical reductions and exact-size generation | [sparse_canon.tex](../manuscript/appendix_sources/sparse_canon.tex), [vertex_parent.tex](../manuscript/appendix_sources/vertex_parent.tex), [kernel_equality.tex](../manuscript/appendix_sources/kernel_equality.tex), [quadratic_excess.tex](../manuscript/appendix_sources/quadratic_excess.tex), [monotone_degree.tex](../manuscript/appendix_sources/monotone_degree.tex) |
| S-C | The nearly linear generation construction | [path_bounded_lce.tex](../manuscript/appendix_sources/path_bounded_lce.tex), [heavy_rooted_batch.tex](../manuscript/appendix_sources/heavy_rooted_batch.tex), [positive_component_application.tex](../manuscript/appendix_sources/positive_component_application.tex), [capped_background_lemma.tex](../manuscript/appendix_sources/capped_background_lemma.tex), [functional_background_fibres.tex](../manuscript/appendix_sources/functional_background_fibres.tex) |
| S-D | Weighted alphabets and recursive indexing | [weighted_cycle_index.tex](../manuscript/appendix_sources/weighted_cycle_index.tex), [recursive_index.tex](../manuscript/appendix_sources/recursive_index.tex), [restricted_index.tex](../manuscript/appendix_sources/restricted_index.tex) |
| S-E | Finite-slot actions and directed graph indexing | [typed_index.tex](../manuscript/appendix_sources/typed_index.tex), [forward_core.tex](../manuscript/appendix_sources/forward_core.tex), [forward_refinements.tex](../manuscript/appendix_sources/forward_refinements.tex), [graph_cost_ledger.tex](../manuscript/appendix_sources/graph_cost_ledger.tex), [e6_prior_derivation.tex](../manuscript/appendix_sources/e6_prior_derivation.tex) |
| S-F | Reversal and the full undirected application | [signed_index.tex](../manuscript/appendix_sources/signed_index.tex), [free_tree_index.tex](../manuscript/appendix_sources/free_tree_index.tex), [weighted_bracelet_index.tex](../manuscript/appendix_sources/weighted_bracelet_index.tex), [undirected_background_index.tex](../manuscript/appendix_sources/undirected_background_index.tex), [undirected_graph_cost_ledger.tex](../manuscript/appendix_sources/undirected_graph_cost_ledger.tex) |
| S-G | Further worked examples | [e4_projection_walkthrough.tex](../manuscript/appendix_sources/e4_projection_walkthrough.tex), [worked_examples.tex](../manuscript/appendix_sources/worked_examples.tex), [e6_complete_example.tex](../manuscript/appendix_sources/e6_complete_example.tex) |
| S-H | Detailed source comparisons and local proof repairs | [baseline_linear_response.tex](../manuscript/appendix_sources/baseline_linear_response.tex), [original_repairs.tex](../manuscript/appendix_sources/original_repairs.tex), [citing_work_intro.tex](../manuscript/appendix_sources/citing_work_intro.tex), [citing_algebra_response.tex](../manuscript/appendix_sources/citing_algebra_response.tex), [citing_endofunctions_response.tex](../manuscript/appendix_sources/citing_endofunctions_response.tex), [literature_answer_map.tex](../manuscript/appendix_sources/literature_answer_map.tex) |

The `code/README.md` describes the narrower scope of each executable check.
In particular, complete proofs in the companion are not replaced by finite
test cases. The E1--E6 labels identify result families across the papers and programs.
