# Harter《PSDS》演示庫：小節 ↔ 演示對照

（由 `python run_demos.py --coverage` 產生；相對路徑以 `C:\mypython\manim\projects\harter_sym\codes\` 為基準。）

全書 236 個演示。

## 第 1 章（`demos/ch1.py`，28 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| 1.1A | Transformation Matrix | `analyzer_transformation_matrix`、`axiom4_interference`、`unitarity_and_zeno` |
| 1.1B | Row and Column Matrices: State Vectors | `ket_in_rotated_basis`、`schrodinger_two_state_beat` |
| 1.1C(a) | Elementary Operators | `elementary_operators` |
| 1.1C(b) | Change of Basis | `change_of_basis_invariants` |
| 1.2A | The Secular Equation | `secular_equation_2x2`、`secular_coefficients_three_ways` |
| 1.2B(a) | Eigenvector Projectors | `hamilton_cayley_projectors`、`biorthogonal_eigenvectors`、`degenerate_minimal_equation` |
| 1.2B(b) | Completeness and Orthogonality of Projectors | `projector_completeness_lagrange` |
| 1.2B(c) | Spectral Decomposition | `spectral_power_m50`、`matrix_functions_sqrt_exp` |
| 1.2B(d) | Simultaneous Diagonalization of Commuting Matrices | `commuting_joint_projectors` |
| 1.2B(e) | Eigenvectors from Adjuncts | `adjugate_eigenvectors` |
| 1.3A | Scattering Matrix | `scattering_matrix_flux` |
| 1.3B | Density Matrix | `density_matrix_purity` |
| 1.4A | Force, Mass, and Acceleration Matrices | `coupled_oscillator_modes`、`unequal_mass_generalized` |
| 1.4B | Potential Energy and Hamiltonian Functions | `beat_energy_exchange`、`spring_hessian_rule` |
| 1.5A | Functional Scalar Products | `delta_sequence_integrals` |
| 1.5B | Orthonormality and Completeness | `fourier_completeness` |
| 1.5C | Differential Operators and Conjugates | `adjoint_differential_operator` |
| 1.5D | Resolvents | `resolvent_partial_fractions`、`contour_integral_projectors` |

## 第 2 章（`demos/ch2.py`，30 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| 2.1 | Symmetry Groups | `d2_flip_group_table` |
| 2.2 | Representing Symmetry and Symmetry Groups | `c2_commuting_symmetry`、`group_axioms_and_counts` |
| 2.3 | Solving a Problem with Symmetry Analysis (C2) | `c2_projector_normal_modes`、`beats_and_detuning` |
| 2.3(a) | Configuration Space View: Lissajous Figures | `lissajous_on_potential` |
| 2.3(b) | Phase Space View: Phasors | `phasor_clocks` |
| 2.4 | Irreducible Representations | `c2_irreps_reduction_3x3` |
| 2.5 | Partially Solving a Problem with Symmetry Analysis | `three_pendulums_partial` |
| 2.6 | An Example with Slightly Higher Symmetry (C3) | `c3_ring_projectors_and_modes` |
| 2.7 | More Examples with Cn Symmetry: One-Dimensional Lattices | `cn_ring_spectrum`、`dispersion_brillouin_alias` |
| 2.7A | Symmetry Breaking | `broken_symmetry_bands` |
| 2.7B | Galloping Waves | `galloping_wave_envelope`、`galloping_zero_velocity` |
| 2.7C | Comparison with Fourier Analysis | `cn_fourier_vs_fft` |
| 2.8 | Other Types of Abelian Symmetry | `d2_rectangle_modes` |
| 2.9 | Theory of Commuting Idempotents | `commuting_idempotents` |
| 2.10 | General Theory of Abelian Groups | `abelian_groups_order8` |
| 2.11 | Some Abelian Point Symmetries | `point_groups_c2h_c2v` |
| 2.12A | Bohr Levels and Bloch Waves: C12 Clocktane Orbitals | `clocktane_weak_potential` |
| 2.12A(c) | Very Hindered Rotation: Bloch Waves and Tunneling | `tight_binding_bloch_band` |
| 2.12A(d) | Intermediate Potentials: Exact Solutions | `mathieu_and_kronig_penney` |
| 2.12A(e) | When Is Parameter Fitting Useless? | `parameter_fitting_useless` |
| 2.12B | C2 Symmetry and the Two-Level System | `ammonia_two_level`、`landau_zener_sweep` |
| 2.12C | C2 Symmetry Analysis and Scattering Theory | `square_well_s_matrix`、`ramsauer_transmission` |
| 2.12D | Crossing Matrices and One-Dimensional Tunneling | `crossing_matrix_well`、`wkb_barrier_valley_bands` |

## 第 3 章（`demos/ch3.py`，28 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| 3.1A | Trigonal Symmetries C3v and D3 | `c3v_multiplication_table`、`c3v_bob_operations` |
| 3.1B | Reflections and Hamilton's Turns | `mirror_pair_rotation`、`hamilton_turn_product` |
| 3.1C | Laboratory and Body Reference Frames | `body_frame_product` |
| 3.1D | Tetragonal Symmetries C4v and D4 | `d4_c4v_groups` |
| 3.2A | Class Operators | `c3v_conjugacy_classes`、`c3v_class_algebra` |
| 3.2B | Idempotent Analysis of Class Algebras | `c3v_class_idempotents` |
| 3.2C | Does the Class Algebra Reduction Work in General? | `class_reduction_general` |
| 3.3 | Second Stage of Non-Abelian Symmetry Analysis | `c3v_subgroup_split`、`c3v_elementary_irreps`、`c3v_complex_split` |
| 3.4A | Group Space and the Regular Representation | `c3v_regular_representation`、`regular_rep_reduction` |
| 3.4B | Deriving and Using P_ij and D_ij(g) | `six_dof_normal_modes`、`six_dof_standing_circular` |
| 3.5A | Derivation of Irrep Characters | `c3v_characters_from_class_algebra` |
| 3.5B | Applications of Characters | `three_pendulum_characters` |
| 3.6A | Tetragonal Symmetry | `d4_class_algebra_characters`、`d4_e_splitting`、`d4_rotor_levels` |
| 3.6B | Hexagonal Symmetry | `d6_outer_product_table`、`d6_rotor_levels` |
| 3.6C | Higher Dn Symmetries: Dnh and Dnd | `dnh_dnd_tables` |
| 3.7 | Ammonia (NH3) Vibrational Modes | `nh3_symmetry_reduction`、`nh3_spectrum_fit` |
| App.D | Mathematical Properties of P g P | `pgp_proportionality` |

## 第 4 章（`demos/ch4.py`，26 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| 4.1A | The Octahedral Group (O) | `octahedral_group_s4`、`octahedral_class_algebra`、`octahedral_character_table` |
| 4.1B | Full Octahedral Group (Oh) | `oh_direct_product_characters` |
| 4.1C | Full Tetrahedral Symmetry Td | `td_isomorphic_to_o` |
| 4.1D | Partial Tetrahedral Symmetries T and Th | `tetrahedral_t_th_characters` |
| 4.2A | Subgroup Chains and Idempotent Splitting | `tetragonal_chain_split`、`e_irrep_six_matrices`、`trigonal_and_traveling_bases` |
| 4.2B | More Subgroup Correlations | `subgroup_correlation_levels` |
| 4.2C | Conjugate and Normal Subgroups | `conjugate_normal_subgroups` |
| 4.3A | Octahedral Models and Induced Representations | `six_site_model_induced` |
| 4.3B | Model Solving and Induced Representation Reduction | `six_site_levels_projection`、`classical_six_mass_modes` |
| 4.3C | Frobenius Reciprocity Theorem and Factored P Operators | `frobenius_reciprocity_induced`、`coset_factored_energy` |
| 4.3D | Spontaneous or Internal Symmetry Breaking | `spontaneous_breaking_induced` |
| 4.3E | External Symmetry Breaking | `quadrupole_field_d4h`、`dipole_field_c4v_stark`、`magnetic_c4_and_field_111` |
| 4.4A | Projection Analysis | `xf6_projection_analysis` |
| 4.4B | Solving Equations of Motion | `xf6_frequencies_and_fit`、`xf6_t1u_isotope_shift` |
| 4.4C | Classical Canonical Coordinates | `normal_coordinates_hamiltonian` |
| 4.4D | Elementary Quantum Theory of Vibrations | `ladder_operators_truncated`、`vibration_degeneracy_pascal` |

## 第 5 章（`demos/ch5.py`，34 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| 5.1 | Basic Theory of Orthogonal Groups O2 and O3 | `orthogonal_groups_o3_o2` |
| 5.2 | Representations of R2, O2, and Related Symmetry Groups | `o2_dinfh_irreps` |
| 5.3A | Euler Angles | `euler_angle_cranks` |
| 5.3B | Darboux or ω-Axis Angles | `darboux_axis_angle`、`darboux_720_sequence` |
| 5.3C | Hamilton's Rules and the Rotational Slide Rule | `hamilton_slide_rule` |
| 5.4A | Generators and Infinitesimal Rotations | `generators_spectral_exp`、`small_rotation_commutator` |
| 5.4B | Physical Interpretation of Generators | `generator_differential_operators` |
| 5.4C | Irreps of Angular-Momentum and Generator Operators | `angular_momentum_matrices` |
| 5.4D | Irreducible Representations of Rotation Operators | `wigner_d_three_ways`、`spinor_ray_sign` |
| 5.5A | D^1/2 Spinor Representations and Hamilton's Turns | `quaternion_spinor_product` |
| 5.5B | Spin-j Polarization Experiments | `spin_j_polarization` |
| 5.5C | Symmetry Analysis of Quantum Rotors | `rotor_level_ladders`、`asymmetric_rotor` |
| 5.5D | Spherical Harmonics and Rotational Wave Functions | `spherical_harmonics_from_D`、`addition_theorem` |
| 5.5E | Explicit Relations for Rotation Operators and Generators | `euler_angle_velocities` |
| 5.6A | Cubic Symmetry Correlations O3 ⊃ Oh | `o3_to_oh_correlation` |
| 5.6B | Cubic Eigenstates and Wave Functions | `d_orbital_cubic_states` |
| 5.6C | Multipole Functions and Polynomials | `cubic_invariant_count` |
| 5.6D | Multipole Expansions | `octahedral_multipole_expansion` |
| 5.6E | Level Splitting for Molecular Rotors | `sf6_cluster_levels` |
| 5.6F | R3 ⊃ D6 Correlations and Level Splitting | `o3_to_d6_correlation` |
| 5.7A | Ray Representations of D6 | `d6_spin_algebra`、`d6_half_integer_correlation` |
| 5.7B | Ray Representations of Other Dn Groups | `dn_ray_representations` |
| 5.7C | Ray Representations of Octahedral Symmetry | `octahedral_spin_algebra` |
| 5.8A | The Coulomb Symmetry (R4) | `kepler_runge_lenz`、`r4_coulomb_degeneracy` |
| 5.8B | The Harmonic Oscillator Symmetry (U3) | `oscillator_u3_shells`、`su3_roots_weights` |
| App.E | Derivation of Angular-Momentum Representations | `appendix_e_ladder` |

## 第 6 章（`demos/ch6.py`，30 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| 6.1A | Noninteracting Particles | `outer_product_group`、`free_two_particle_levels` |
| 6.1B | Interacting Particles | `t1u_coupling_table`、`pair_interaction_splitting` |
| 6.1C | Subgroup Chain Labeling for Coupling Coefficients | `d4_chain_coupling`、`t1t1_chain_equations`、`trigonal_chain_coupling` |
| 6.2A | Products Involving Invariants or Scalars | `scalar_coupling` |
| 6.2B | Symmetry Relations | `irrep_types_and_squares` |
| 6.2C | Product Analysis with Repeated Irreps | `repeated_irreps_t_group` |
| 6.2D | Orthonormality and Completeness | `cg_orthonormality_completeness` |
| 6.3A | Symmetry-Defined Unit Vectors | `symmetry_unit_vectors` |
| 6.3B | Symmetry-Defined Unit Tensors | `unit_tensors_nine` |
| 6.3C | Symmetry-Defined Coordinates and Polynomials | `quadratic_polynomials` |
| 6.3D | Symmetry-Defined Bulk Behavior in Solids | `stress_strain_components` |
| 6.3E | Symmetry Theory of Tensor Relations (Elastic Constants) | `elastic_constant_counts`、`elastic_moduli_springs` |
| 6.3F | Symmetry-Defined Electric and Magnetic Fields | `c3v_electric_magnetic_fields` |
| 6.4A | Symmetry-Defined Operators | `six_well_tensor_operators` |
| 6.4B | Wigner-Eckart Theorem and Transition Selection Rules | `wigner_eckart_six_well` |
| 6.5A | Effect of Light on Matter | `lorentz_forced_oscillator`、`smith_circle_resonance` |
| 6.5B | Effect of Matter on Light | `dielectric_function`、`radiation_scattering_phasors` |
| 6.5C | Two Types of Spectroscopy for Vibrational Analysis | `xf6_ir_raman` |
| 6.6 | Multiply Excited Quantum Vibration States | `overtone_decomposition` |
| 6.7A | Symmetry Analysis of Vibronic Hamiltonians | `vibronic_hamiltonian_symmetry` |
| 6.7B | The Jahn-Teller Theorem | `jahn_teller_theorem` |
| 6.7C | Dynamic Jahn-Teller and Renner Effects | `jt_potential_sheets`、`jt_vibronic_levels` |

## 第 7 章（`demos/ch7.py`，30 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| 7.1A | Two-Particle Spin States: Hydrogen Hyperfine Structure | `hyperfine_coupled_states`、`hydrogen_21cm_breit_rabi` |
| 7.1B | Two-Electron Atomic Configurations | `p2_terms_pauli` |
| 7.1C | Spin-Orbital Coupling | `spin_orbit_fine_structure`、`p2_ls_jj_correlation` |
| 7.1D | Geometrical Interpretation of Angular-Momentum Coupling | `coupling_cone_cg99` |
| 7.2A | Scalars, Vectors, and Tensors | `vector_products_spherical` |
| 7.2B | The General R3 Scalar Coupling | `scalar_coupling_factorization` |
| 7.2C | Wigner 3j Coefficients and Symmetry Relations | `wigner_3j_symmetry` |
| 7.2D | Clebsch-Gordan and Wigner Coefficient Formulas | `racah_boson_su2_formulas` |
| 7.3A | Construction of R3 Tensor Operators | `spin_half_j1_tensors`、`unit_tensor_tables` |
| 7.3B | The Wigner-Eckart Theorem for R3 | `wigner_eckart_ratio` |
| 7.3C | Evaluation of Crystal Field Splitting | `crystal_field_d_shell`、`crystal_field_f_shell` |
| 7.3D | Evaluation of Reduced Matrix Elements | `reduced_matrix_6j` |
| 7.4A | Rigid Rotors (D∞ ⊃ D2 Symmetry) | `rigid_rotor_re_surface`、`asymmetric_rotor_levels` |
| 7.4B | Semirigid Spherical Tops (Octahedral Symmetry) | `sf6_octahedral_clusters`、`t46_mixed_tensor` |
| 7.5A | Euler-Angle Definition of Spinor States | `spinor_euler_states` |
| 7.5B | Axis-Angle Definition of Spinor Operators | `spinor_crank_evolution` |
| 7.5C | Rotational Angle Parameters for a 2D Harmonic Oscillator | `oscillator_spin_variables` |
| 7.5D | Polarization Ellipsometry Coordinates | `polarization_ellipse_stokes` |
| 7.5E | Generalized Lissajous Trajectories and Related Dynamics | `faraday_birefringence`、`lissajous_closure_beats` |
| 7.5F | Rotational Energy Surface Description of Anharmonic Vibrations | `anharmonic_local_modes` |
| 7.6A | Electronic Models for Diatomic Molecules | `h2plus_lcao`、`h2_heitler_london_mo` |
| 7.6B | How to "Point" Electronic Orbitals | `hybrid_orbitals_huckel` |

## 第 8 章（`demos/ch8.py`，30 個演示）

| 小節 | 書上標題 | 演示函式 |
|---|---|---|
| 8.1A | Contact Transformations | `contact_legendre_envelopes` |
| 8.1B | Action Functions | `action_stationarity_hj` |
| 8.1C | Generators for Classical Trajectories and Wave Fronts | `projectile_action_card`、`projectile_caustic_wavefronts` |
| 8.1D | Semiclassical Approximation for Schrödinger Equation | `semiclassical_wkb_limit` |
| 8.1E | Huygens's Principle and Semiclassical Mechanics | `huygens_wavelets` |
| 8.2 | Coherent Harmonic Oscillator States | `displacement_boost_bch`、`coherent_state_poisson`、`coherent_packet_motion` |
| 8.3A | Wave-Packet Propagation and Spectral Quantization | `snapshot_eigenfunction_synthesis`、`autocorrelation_ftac_ho`、`maslov_index_ho`、`rotor_packet_quantization` |
| 8.4A | Lagrangians and Hamiltonians for Electromagnetic Interactions | `minimal_coupling_gauge` |
| 8.4B | Semiclassical Radiation Perturbation Theory | `spectral_function_perturbation`、`oscillator_strengths_trk` |
| 8.5A | Two-State Schrödinger Equations | `two_level_lab_frame` |
| 8.5B | Spin and Crank Vector Visualization of Two-State Hamiltonian | `crank_spin_precession` |
| 8.5C | Rotating-Wave Solutions | `rotating_frame_crank`、`rabi_power_broadening` |
| 8.5D | Bloch-Siegert Corrections | `bloch_siegert_shift` |
| 8.5E | Damping and the Bloch Equations | `bloch_equations_damping` |
| 8.5F | Dressed Eigenstates | `ac_stark_dressed`、`adiabatic_following` |
| 8.6A | Electromagnetic Fields and Operators | `photon_mode_operators` |
| 8.6B | Electromagnetic Quantum States and Transitions | `einstein_A_hydrogen` |
| 8.7A | Jaynes-Cummings Hamiltonian | `jc_hamiltonian_blocks` |
| 8.7B | Jaynes-Cummings Eigensolutions | `jc_eigen_ladder` |
| 8.7C | Transitions in the Jaynes-Cummings Model | `mollow_triplet`、`jc_collapse_revival` |

