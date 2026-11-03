# Hatcher《Algebraic Topology》演示庫：小節 ↔ 演示對照

（由 `python run_demos.py --coverage` 產生；相對路徑以 `C:\mypython\manim\projects\hatcher_at\codes\` 為基準。）

共 373 個演示。

## 第 0 章（`demos/ch0.py`，37 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| 0.1 | Homotopy and Homotopy Type（pp. 1–4） | `letter_retraction`、`mobius_core`、`two_hole_disk`、`line_homotopy_rel_ends`、`letter_holes`、`house_euler` |
| 0.2 | Cell Complexes（pp. 5–8） | `polygon_word`、`surface_Mg`、`projective_spaces`、`sphere_structures`、`disk_closing` |
| 0.3 | Operations on Spaces（pp. 8–10） | `products_quotients`、`suspension_cone`、`join_simplex`、`wedge_smash` |
| 0.4 | Two Criteria for Homotopy Equivalence（pp. 10–14） | `collapse_tree`、`example_0_8`、`example_0_9`、`attaching_degree`、`sn_mod_si`、`slide_beads` |
| 0.5 | The Homotopy Extension Property（pp. 14–17） | `radial_projection`、`skeleton_schedule`、`hep_counterexample` |
| 0.E | Exercises（pp. 18–20） | `ex01_torus_puncture`、`ex02_punctured_space`、`ex13_family`、`ex14_sphere_vef`、`ex15_subcomplexes`、`ex16_sinf_contractible`、`ex18_join_s1s1`、`ex19_spheres`、`ex21_sphere_union`、`ex22_revolution`、`ex24_join_smash`、`ex25_suspension_graph`、`ex29_extension` |

## 第 1 章（`demos/ch1.py`，44 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| 1.0 | The Idea of the Fundamental Group（pp. 21–24） | `linking_numbers`、`borromean_word`、`hopf_vs_unlinked` |
| 1.1 | Basic Constructions（pp. 25–40） | `winding_lift`、`path_group_axioms`、`fta_winding`、`brouwer_ray`、`borsuk_ulam`、`tetra_cover` |
| 1.2 | Van Kampen's Theorem（pp. 40–55） | `free_word_product`、`dihedral_inf`、`abelianizations`、`cube_rank`、`vk_grid_overlap`、`torus_knot_group` |
| 1.3 | Covering Spaces（pp. 56–82） | `book_covers`、`infinite_covers`、`deck_groups`、`universal_tree`、`count_covers` |
| 1.A | Graphs and Free Groups（pp. 83–87） | `schreier_rank`、`commutator_basis`、`max_tree_layers` |
| 1.B | K(G,1) Spaces and Graphs of Groups（pp. 87–96） | `sinf_contraction`、`bar_complex`、`baumslag_solitar` |
| 1.E | Exercises（pp. 38–40、52–55、79–82、86–87、96） | `ex1_1_8_torus`、`ex1_1_12_hom`、`ex1_1_16_retracts`、`ex1_1_17_retractions`、`ex1_2_4_lines`、`ex1_2_8_two_tori`、`ex1_2_14_quaternion`、`ex1_2_22_wirtinger`、`ex1_3_10_covers`、`ex1_3_12_dihedral`、`ex1_3_13_burnside`、`ex1_3_18_abelian_cover`、`ex1_3_25_quotient`、`ex1_3_33_kernel`、`ex1_A_3_rank`、`ex1_A_8_subgroups`、`ex1_B_5_bs`、`ex1_B_6_dyadic` |

## 第 2 章（`demos/ch2.py`，59 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| 2.0 | Homology（pp. 97–101） | `toy_holes`、`boundary_formula` |
| 2.1 | Simplicial and Singular Homology（pp. 102–133） | `delta_squares`、`dd_cancel`、`prism`、`sphere_homology`、`subdivision_diameters`、`smith_demo`、`relative_points` |
| 2.2 | Computations and Applications（pp. 134–159） | `degree_preimages`、`antipodal_degree`、`cellular_surfaces`、`rp_cp`、`cube_gluings`、`lens`、`acyclic_space`、`euler_table`、`klein_three_ways`、`coefficients`、`mapping_tori` |
| 2.3 | The Formal Viewpoint（pp. 160–165） | `face_poset_nerve`、`functoriality`、`bar_counts` |
| 2.A | Homology and Fundamental Group（pp. 166–168） | `hurewicz_table`、`homotopy_square` |
| 2.B | Classical Applications（pp. 169–177） | `sphere_complements`、`horned_words`、`hopf_squares`、`odd_maps` |
| 2.C | Simplicial Approximation（pp. 177–184） | `lefschetz_torus`、`lefschetz_spheres`、`genus3_rotation`、`simplicial_approx` |
| 2.E | Exercises（pp. 131–133、155–159、165、176–177、184） | `ex2_1_2`、`ex2_1_4`、`ex2_1_5`、`ex2_1_6`、`ex2_1_7`、`ex2_1_8`、`ex2_1_9`、`ex2_1_14`、`ex2_1_17`、`ex2_1_20`、`ex2_1_24`、`ex2_2_9`、`ex2_2_10`、`ex2_2_11`、`ex2_2_16`、`ex2_2_19`、`ex2_2_23`、`ex2_2_28`、`ex2_2_29`、`ex2_2_30`、`ex2_2_43`、`ex2_B_1`、`ex2_B_10`、`ex2_C_1`、`ex2_C_2`、`ex2_C_4` |

## 第 3 章（`demos/ch3.py`，96 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| 3.0 | Cohomology（introduction，pp. 185–189） | `graph_cohomology`、`integrate_along_tree`、`transverse_curves`、`triangle_values` |
| 3.1 | Cohomology Groups（pp. 190–206） | `uct_toy`、`ext_table`、`rp_cohomology`、`lens_coefficients`、`hom_pi1` |
| 3.2 | Cup Product（pp. 206–230） | `leibniz`、`graded_commutative`、`surface_cup`、`nonorientable_cup`、`moore_square`、`rp_ring`、`products_kunneth`、`hopf_pascal`、`james_products`、`tn_subcomplex_ring` |
| 3.3 | Poincaré Duality（pp. 230–260） | `orientation_walk`、`rp_orientability`、`fundamental_classes`、`cap_surface`、`poincare_duality_table`、`odd_euler`、`compact_supports`、`intersection_forms`、`alexander_duality`、`embedding_obstruction`、`lefschetz_duality` |
| 3.E | Exercises（§3.1–§3.3 與 3.A–3.H 的節末習題） | `ex3_1_3`、`ex3_1_6`、`ex3_1_8`、`ex3_1_10`、`ex3_2_1`、`ex3_2_3`、`ex3_2_4`、`ex3_2_5`、`ex3_2_6`、`ex3_2_7`、`ex3_2_15`、`ex3_2_18`、`ex3_3_6`、`ex3_3_9`、`ex3_3_16`、`ex3_3_20`、`ex3_3_22`、`ex3_3_24`、`ex3_3_26`、`ex3_3_27`、`ex3_A_1`、`ex3_A_6`、`ex3_B_1`、`ex3_C_7`、`ex3_C_11`、`ex3_C_13`、`ex3_D_2`、`ex3_D_3`、`ex3_E_1`、`ex3_F_6`、`ex3_H_1`、`ex3_H_2` |
| 3.A | Universal Coefficients for Homology（pp. 261–267） | `uct_homology_toy`、`tor_by_resolution`、`coefficient_counts` |
| 3.B | The General Künneth Formula（pp. 268–280） | `moore_product`、`kunneth_products`、`shuffle_triangulation`、`cube_face_signs` |
| 3.C | H-Spaces and Hopf Algebras（pp. 281–292） | `truncated_hopf`、`cp_infinity_product`、`divided_power_dual`、`gamma_mod_p`、`james_tensor_algebra` |
| 3.D | The Cohomology of SO(n)（pp. 292–302） | `so_cell_series`、`so_integral_homology`、`stiefel_homology`、`rotation_ball`、`belt_trick` |
| 3.EB | Bockstein Homomorphisms（3.E，pp. 303–310） | `bockstein_cochains`、`lens_bockstein_ring`、`minimal_blocks`、`rp_inf_square`、`so_bockstein` |
| 3.F | Limits and Ext（pp. 311–321） | `direct_limits`、`padic_arithmetic`、`lim_one_truncation`、`hom_ext_sequences` |
| 3.G | Transfer Homomorphisms（pp. 321–327） | `transfer_covers`、`cyclic_invariants`、`monomial_reynolds`、`weyl_orders` |
| 3.H | Local Coefficients（pp. 327–336） | `twisted_circle`、`klein_characters`、`twisted_duality`、`tree_ends` |

## 第 4 章（`demos/ch4.py`，117 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| 4.0 | Homotopy Theory（introduction，pp. 337–338） | `chapter_map`、`sphere_table`、`serre_infinite` |
| 4.1 | Homotopy Groups（pp. 339–360） | `cube_sum_swap`、`basepoint_change`、`rp_action`、`aspherical_tori`、`products_pi`、`relative_les_disk`、`cone_pi2`、`whitehead_counterexample`、`mobius_core`、`cellular_grid`、`pl_misses_point`、`cp_skeleta`、`kill_homotopy_s2`、`whitehead_tower_s2` |
| 4.2 | Elementary Methods of Calculation（pp. 360–392） | `freudenthal_grid`、`stable_diagonals`、`wedge_pi_n`、`universal_cover_beads`、`moore_spaces`、`hurewicz_first`、`laurent_quotients`、`fibration_les`、`cp_hp_inf`、`hopf_geometry`、`hopf_linking`、`whitehead_products`、`whitehead_square`、`stiefel_connectivity`、`bott_table`、`stable_stems`、`p_rulers`、`im_j` |
| 4.3 | Connections with Cohomology（pp. 393–420） | `cohomology_rep`、`cup_square_universal`、`kz3_betti`、`puppe_sequence`、`loop_space_shift`、`postnikov_s2`、`k_invariant_s2`、`obstruction_circle`、`maps_to_spheres` |
| 4.E | Exercises（§4.1–§4.3 與 4.A–4.L 的節末習題） | `ex4_1_1`、`ex4_1_2`、`ex4_1_5`、`ex4_1_10`、`ex4_1_12`、`ex4_1_17`、`ex4_1_20`、`ex4_2_2`、`ex4_2_3`、`ex4_2_9`、`ex4_2_10`、`ex4_2_12`、`ex4_2_16`、`ex4_2_22`、`ex4_2_24`、`ex4_2_31`、`ex4_2_32`、`ex4_3_1`、`ex4_3_2`、`ex4_3_3`、`ex4_3_5`、`ex4_3_9`、`ex4_A_2`、`ex4_A_5`、`ex4_B_1`、`ex4_B_2`、`ex4_D_2`、`ex4_D_4`、`ex4_D_8`、`ex4_G_3`、`ex4_I_2`、`ex4_K_4`、`ex4_L_2`、`ex4_L_5` |
| 4.A | Basepoints and Homotopy（pp. 421–426） | `based_vs_free`、`kpi1_maps`、`level_set_z`、`cube_slabs` |
| 4.B | The Hopf Invariant（pp. 427–428） | `hopf_invariants`、`hopf_composition`、`z_summand_table` |
| 4.C | Minimal Cell Structures（pp. 429–431） | `minimal_cell_count`、`four_dim_types`、`moore_wedge` |
| 4.D | Cohomology of Fiber Bundles（pp. 431–447） | `lie_group_series`、`grassmann_series`、`gysin_unit_tangent`、`thom_spaces` |
| 4.EF | Brown Representability（4.E，pp. 448–452）＋Spectra and Homology Theories（4.F，pp. 452–456） | `brown_universal`、`homology_axioms`、`sphere_spectrum`、`omega_spectrum_shift` |
| 4.G | Gluing Constructions（pp. 456–460） | `nerve_circle`、`nerve_sphere`、`iterated_cylinder` |
| 4.H | Eckmann–Hilton Duality（pp. 460–466） | `coefficient_homotopy`、`moore_identity_order`、`homology_decomposition` |
| 4.I | Stable Splittings of Spaces（pp. 466–470） | `product_splitting`、`lens_splitting`、`james_suspension` |
| 4.J | The Loopspace of a Suspension（pp. 470–475） | `bott_samelson`、`first_unstable`、`ehp_chase` |
| 4.K | The Dold–Thom Theorem（pp. 475–487） | `roots_and_points`、`sp2_spheres`、`dold_thom_products` |
| 4.L | Steenrod Squares and Powers（pp. 487–518） | `pascal_squares`、`adem_reducer`、`steenrod_dims`、`vector_fields`、`hp_degrees`、`steenrod_powers` |

## 附錄（`demos/app.py`，20 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| App.1 | Topology of Cell Complexes（pp. 519–523） | `line_compact_cells`、`earring_vs_wedge`、`epsilon_neighborhood` |
| App.2 | Products of CW Complexes（pp. 523–525） | `dowker_points`、`product_cells` |
| App.3 | Euclidean Neighborhood Retracts（pp. 525–528） | `dyadic_complement`、`cone_embedding`、`manifold_embedding` |
| App.4 | Spaces Dominated by CW Complexes（pp. 528–529） | `telescope_domination` |
| App.5 | The Compact-Open Topology（pp. 529–532） | `finite_mapping_spaces`、`exponential_law`、`sup_metric_boxes` |
| App.6 | The Homotopy Extension Property（pp. 533–534） | `strom_counterexample`、`cylinder_retraction` |
| App.7 | Simplicial CW Structures（pp. 534–536） | `rotation_triangle`、`barycentric_counts` |
| App.8 | Combinatorial Descriptions（pp. 536–539） | `product_simplicial_sets`、`eilenberg_zilber` |
| App.X | Exercises（p. 529，附錄習題 1–5；習題 2、4、5 是證明題，解答見導讀） | `ex_app_1`、`ex_app_3` |

