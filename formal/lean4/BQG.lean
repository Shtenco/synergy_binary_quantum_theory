import BQG.Core
import BQG.Continuation
import BQG.V4Data
import BQG.V4Spectral
import BQG.OpticalV17
import BQG.HistoricalChain
import BQG.ContinuumGR
import BQG.MicroscopicBridge
import BQG.HistoricalV18
import BQG.OrderedHistory
import BQG.OriginalHistory
import BQG.EdgeElimination
import BQG.FiniteQ4Transfer
import BQG.GaugeDynamics
import BQG.CommonMaster
import BQG.TriangularRepair
import BQG.ProtectedRepair

-- Full historical and new theorem axiom audit. No new custom axioms.
#print axioms BQG.normal_coefficients
#print axioms BQG.geometric_HH
#print axioms BQG.geometric_DH
#print axioms BQG.geometric_DD
#print axioms BQG.scalar_HH_scaled
#print axioms BQG.scalar_HH
#print axioms BQG.scalar_HH_potential_independent
#print axioms BQG.transport_mul
#print axioms BQG.transport_comm
#print axioms BQG.transport_relation
#print axioms BQG.transport_HDA
#print axioms BQG.reverse_HDA_defect
#print axioms BQG.weyl_quadratic
#print axioms BQG.reconstruct_history
#print axioms BQG.all_words_intertwine
#print axioms BQG.projected_clock_zero
#print axioms BQG.refinement_defect
#print axioms BQG.master_zero_iff
#print axioms BQG.spectral_gap_distance
#print axioms BQG.physical_selector_gap
#print axioms BQG.clock_calibration_bound
#print axioms BQG.two_projector_gap
#print axioms BQG.nine_null_directions
#print axioms BQG.einstein_from_trace
#print axioms BQG.higgs_neutral_mass_factor
#print axioms BQG.massless_pole
#print axioms BQG.spectator_offset
#print axioms BQG.yukawa_realizes_any
#print axioms BQG.hypercharge_trace_zero
#print axioms BQG.hypercharge_cubic_zero
#print axioms BQG.gw170817_sine_bound
#print axioms BQG.walsh_inner
#print axioms BQG.ordered_structure_transport
#print axioms BQG.commutator_intertwines
#print axioms BQG.reverse_HDA_closed_iff
#print axioms BQG.potential_HH_invariant
#print axioms BQG.radial_coefficients_zero
#print axioms BQG.radial_coefficients_step
#print axioms BQG.radial_coefficients_unique
#print axioms BQG.weak_scalar_commutator_limit
#print axioms BQG.weak_commutator_form
#print axioms BQG.weak_commutator_limit
#print axioms BQG.V4.active_intertwines
#print axioms BQG.V4.basis_right_inverse
#print axioms BQG.V4.basis_left_inverse
#print axioms BQG.V4.small_blocks_annihilator
#print axioms BQG.V4.gap_witness_nonzero
#print axioms BQG.V4.gap_witness_equation
#print axioms BQG.V4.realMat_mul
#print axioms BQG.V4.realMat_one
#print axioms BQG.V4.realMat_zero
#print axioms BQG.V4.realMat_sub
#print axioms BQG.V4.realMat_smul
#print axioms BQG.V4.nonzero_coordinate
#print axioms BQG.V4.eigen_transport
#print axioms BQG.V4.active_eigen_normal
#print axioms BQG.V4.normal_action
#print axioms BQG.V4.diagonal_lower
#print axioms BQG.V4.partner_facts
#print axioms BQG.V4.sqrt7_bounds
#print axioms BQG.V4.activeGapScaled_bounds
#print axioms BQG.V4.normal_positive_gap
#print axioms BQG.V4.normal_gap_attained
#print axioms BQG.V4.active_positive_gap
#print axioms BQG.V4.active_gap_attained
#print axioms BQG.V4.original_active_gap
#print axioms BQG.V4.real_small_annihilator
#print axioms BQG.V4.factor_action
#print axioms BQG.V4.small_positive_gap
#print axioms BQG.V4.global_positive_gap
#print axioms BQG.V4.global_gap_attained
#print axioms BQG.V4.V4_exact_gaps
#print axioms BQG.V17.optical_constant_curvature_invisible
#print axioms BQG.V17.optical_kernel_reconstruct
#print axioms BQG.V17.optical_kernel_iff
#print axioms BQG.V17.optical_map_sub
#print axioms BQG.V17.optical_reconstruction_unique
#print axioms BQG.optical_einstein_components
#print axioms BQG.clock_join_assoc
#print axioms BQG.transport_reflects_equality
#print axioms BQG.history_transfers_bracket
#print axioms BQG.Continuum.contractive_moving_limit
#print axioms BQG.Continuum.projected_two_action_limit
#print axioms BQG.Continuum.finite_external_matrix_element_limit
#print axioms BQG.Continuum.weak_HH_external_limit
#print axioms BQG.Continuum.V21_geometric_HDA_all
#print axioms BQG.Continuum.lambda_constant_connected
#print axioms BQG.Continuum.optical_field_metric
#print axioms BQG.Continuum.metric_multiple_trace
#print axioms BQG.Continuum.optical_einstein_connected
#print axioms BQG.Micro.two_sided_master_residual
#print axioms BQG.Micro.exact_master_from_two_sided
#print axioms BQG.Micro.two_sided_master_norm_bound
#print axioms BQG.Micro.scale_free_leakage_limit
#print axioms BQG.Micro.anchor_positive_from_budget
#print axioms BQG.Micro.finite_prefix_not_uniform_gap
#print axioms BQG.Micro.zero_energy_clock_obstruction
#print axioms BQG.ReverseV18.exact_n1_row_certificate
#print axioms BQG.ReverseV18.exact_n1_gram
#print axioms BQG.ReverseV18.exact_mask73_component
#print axioms BQG.ReverseV18.mask73_residual_exact
#print axioms BQG.ReverseV18.mask73_residual_positive
#print axioms BQG.ReverseV18.normalized_mask73_component_positive
#print axioms BQG.ReverseV18.fixed_profile_residual_not_zero_limit
#print axioms BQG.ReverseV18.leading_correction_required
#print axioms BQG.ReverseV18.projected_route_residual_exact
#print axioms BQG.ReverseV18.projected_route_residual_lower
#print axioms BQG.ReverseV18.nonempty_history_on_kernel
#print axioms BQG.ReverseV18.compressed_HH_history_invariant
#print axioms BQG.ReverseV18.transported_defect_nonzero
#print axioms BQG.OrderedHistory.ordered_split_general
#print axioms BQG.OrderedHistory.ordered_split_compensation
#print axioms BQG.OrderedHistory.ordered_projected_compensation
#print axioms BQG.OrderedHistory.ordered_block_upper
#print axioms BQG.OrderedHistory.ordered_block_leakage
#print axioms BQG.OrderedHistory.compensated_matrix_element_limit
#print axioms BQG.OriginalHistory.face_wedge_identity
#print axioms BQG.OriginalHistory.face_remainder_cubic_bound
#print axioms BQG.OriginalHistory.finite_current_limit
#print axioms BQG.OriginalHistory.bounded_current_remainder
#print axioms BQG.OriginalHistory.vertical_product_zero
#print axioms BQG.OriginalHistory.vertical_history_double_transfer
#print axioms BQG.EdgeElimination.edge_elimination_scalar
#print axioms BQG.EdgeElimination.projected_residual_lower
#print axioms BQG.EdgeElimination.squared_residual_lower
#print axioms BQG.FiniteQ4.positive_constants
#print axioms BQG.FiniteQ4.projected_scalar_bound
#print axioms BQG.FiniteQ4.projected_joint_map
#print axioms BQG.FiniteQ4.direct_scaled_bound
#print axioms BQG.FiniteQ4.psd_principal_minors
#print axioms BQG.FiniteQ4.orbit_quadratic_upper
#print axioms BQG.FiniteQ4.finite_sector_sum
#print axioms BQG.FiniteQ4.representative_budget
#print axioms BQG.FiniteQ4.dimension_totals
#print axioms BQG.FiniteQ4.w0_trivial
#print axioms BQG.FiniteQ4.w0_two
#print axioms BQG.FiniteQ4.w0_sign
#print axioms BQG.FiniteQ4.w4_trivial
#print axioms BQG.FiniteQ4.w4_sign
#print axioms BQG.FiniteQ4.w0_standard
#print axioms BQG.FiniteQ4.w0_signed_standard
#print axioms BQG.FiniteQ4.w1_trivial
#print axioms BQG.FiniteQ4.w1_two
#print axioms BQG.FiniteQ4.w1_sign
#print axioms BQG.FiniteQ4.w2_pair_00
#print axioms BQG.FiniteQ4.w2_pair_01
#print axioms BQG.FiniteQ4.w2_pair_10
#print axioms BQG.FiniteQ4.w2_pair_11
#print axioms BQG.FiniteQ4.w3_trivial
#print axioms BQG.FiniteQ4.w3_two
#print axioms BQG.FiniteQ4.w3_sign
#print axioms BQG.FiniteQ4.w4_standard
#print axioms BQG.FiniteQ4.w4_two
#print axioms BQG.FiniteQ4.w4_signed_standard
#print axioms BQG.FiniteQ4.w0_standard_orbit_bounds
#print axioms BQG.FiniteQ4.w0_signed_standard_orbit_bounds
#print axioms BQG.FiniteQ4.w1_trivial_orbit_bounds
#print axioms BQG.FiniteQ4.w1_two_orbit_bounds
#print axioms BQG.FiniteQ4.w1_sign_orbit_bounds
#print axioms BQG.FiniteQ4.w2_pair_00_orbit_bounds
#print axioms BQG.FiniteQ4.w2_pair_01_orbit_bounds
#print axioms BQG.FiniteQ4.w2_pair_10_orbit_bounds
#print axioms BQG.FiniteQ4.w2_pair_11_orbit_bounds
#print axioms BQG.FiniteQ4.w3_trivial_orbit_bounds
#print axioms BQG.FiniteQ4.w3_two_orbit_bounds
#print axioms BQG.FiniteQ4.w3_sign_orbit_bounds
#print axioms BQG.FiniteQ4.w4_standard_orbit_bounds
#print axioms BQG.FiniteQ4.w4_two_orbit_bounds
#print axioms BQG.FiniteQ4.w4_signed_standard_orbit_bounds

#print axioms BQG.GaugeDynamics.car_bilinear_commutator
#print axioms BQG.GaugeDynamics.clifford_bivector_commutator
#print axioms BQG.GaugeDynamics.word_sandwich_support
#print axioms BQG.GaugeDynamics.common_projector_commutes
#print axioms BQG.GaugeDynamics.node_gram_bounds
#print axioms BQG.GaugeDynamics.node_gram_transverse
#print axioms BQG.GaugeDynamics.node_gram_parallel
#print axioms BQG.GaugeDynamics.pair_charge_nonzero
#print axioms BQG.GaugeDynamics.neutral_difference_roots
#print axioms BQG.GaugeDynamics.centralizer_root_counts
#print axioms BQG.GaugeDynamics.sterile_only_bilinear
#print axioms BQG.GaugeDynamics.extra_charge_trace
#print axioms BQG.GaugeDynamics.extra_charge_cubic
#print axioms BQG.GaugeDynamics.sterile_extra_charge
#print axioms BQG.GaugeDynamics.charged_amplitude_selects_zero
#print axioms BQG.GaugeDynamics.wilson_triangle_covariance
#print axioms BQG.GaugeDynamics.pure_gauge_triangle
#print axioms BQG.GaugeDynamics.invariant_projector_mass_commutes

#print axioms BQG.CommonMaster.master_zero_terms
#print axioms BQG.CommonMaster.schur_zero_forward
#print axioms BQG.CommonMaster.schur_zero_backward
#print axioms BQG.CommonMaster.spectator_radius_bound
#print axioms BQG.CommonMaster.spectator_trace_bound
#print axioms BQG.CommonMaster.weighted_spectator_bound_positive

#print axioms BQG.TriangularRepair.repair_preserves_prior
#print axioms BQG.TriangularRepair.two_stage_right_inverse
#print axioms BQG.TriangularRepair.finiteSeries_left
#print axioms BQG.TriangularRepair.nilpotent_repair_inverse
#print axioms BQG.TriangularRepair.pow_lower_band
#print axioms BQG.TriangularRepair.strictly_lower_nilpotent
#print axioms BQG.TriangularRepair.orthogonal_gram_increment

#print axioms BQG.ProtectedRepair.protected_deflation
#print axioms BQG.ProtectedRepair.protected_nilpotent_inverse
