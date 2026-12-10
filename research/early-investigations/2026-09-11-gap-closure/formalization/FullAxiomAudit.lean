import Polya

/-! Inspect dependencies of the actual declarations and proved lemmas.
The conjecture declarations are propositions, not proofs of themselves. -/

#check Polya.PlanarDirichletPolya
#check Polya.PlanarDirichletPolyaVariational
#print axioms Polya.PlanarDirichletPolya
#print axioms Polya.PlanarDirichletPolyaVariational

#print axioms Polya.IsTestFunction.continuous
#print axioms Polya.IsTestFunction.mass_integrable
#print axioms Polya.IsTestFunction.energy_integrable
#print axioms Polya.mass_nonneg
#print axioms Polya.dirichletEnergy_nonneg
#print axioms Polya.IsTestFunction.mass_pos
#print axioms Polya.IsTestFunction.mass_eq_zero_iff
#print axioms Polya.area_pos
#print axioms Polya.area_mono
#print axioms Polya.IsTestFunction.mono
#print axioms Polya.IsTrialSpace.mono
#print axioms Polya.rayleighUpperBounds_mono
#print axioms Polya.IsTrialSpace.exists_ne_zero
#print axioms Polya.rayleighUpperBounds_nonneg
#print axioms Polya.rayleighUpperBounds_bddBelow
#print axioms Polya.dirichletEigenvalue_nonneg
#print axioms Polya.dirichletEigenvalue_antitone

#print axioms Polya.IsTrialSpace.common_compact_support
#print axioms Polya.IsTrialSpace.localize
#print axioms Polya.rayleighUpperBounds_localization
#print axioms Polya.IsTestFunction.domain_nonempty
#print axioms Polya.IsTrialSpace.domain_nonempty
#print axioms Polya.polya_at_iff
#print axioms Polya.sharp_bound_of_compact_absorbing
#print axioms Polya.polya_iff_on_compact_absorbing_family

#print axioms Polya.ScalarWitness.profile_nonneg
#print axioms Polya.ScalarWitness.profile_le_three_quarters
#print axioms Polya.ScalarWitness.jointCapIdentity
#print axioms Polya.ScalarWitness.jointCap
#print axioms Polya.ScalarWitness.strictZeroOccupancy
#print axioms Polya.ScalarWitness.convexWeights
#print axioms Polya.ScalarWitness.massEndpoint
#print axioms Polya.ScalarWitness.momentEndpoint
#print axioms Polya.ScalarWitness.massPrimitive_hasDerivAt
#print axioms Polya.ScalarWitness.momentPrimitive_hasDerivAt
#print axioms Polya.ScalarWitness.massIntegral
#print axioms Polya.ScalarWitness.momentIntegral
#print axioms Polya.ScalarWitness.normalizedMomentData
#print axioms Polya.ScalarWitness.oneActiveIdentity
#print axioms Polya.ScalarWitness.oneActiveCap
#print axioms Polya.ScalarWitness.twoActiveIdentity
#print axioms Polya.ScalarWitness.twoActiveCap
#print axioms Polya.ScalarWitness.allShiftedCaps
#print axioms Polya.ScalarWitness.profile_eq_on_support
#print axioms Polya.ScalarWitness.profileMass
#print axioms Polya.ScalarWitness.profileMoment
#print axioms Polya.ScalarWitness.profileMassSurplus
#print axioms Polya.ScalarWitness.profileScalarCaps

#print axioms Polya.Mechanisms.crossing_denominator_pos
#print axioms Polya.Mechanisms.reciprocal_edge_identity
#print axioms Polya.Mechanisms.edgeGap_nonneg
#print axioms Polya.Mechanisms.reciprocal_gap_identity
#print axioms Polya.Mechanisms.finite_reciprocal_gap
#print axioms Polya.Mechanisms.finite_reciprocal_lower_bound
#print axioms Polya.Mechanisms.finite_transport_budget
#print axioms Polya.Mechanisms.edgeBudget_nonneg
#print axioms Polya.Mechanisms.spreadBudget_nonneg
#print axioms Polya.Mechanisms.finite_transport_lower_bound
#print axioms Polya.Mechanisms.finite_transport_endpoint_iff
#print axioms Polya.Mechanisms.angular_defect_nonneg
#print axioms Polya.Mechanisms.edge_energy_identity
#print axioms Polya.Mechanisms.density_edge_energy_le
#print axioms Polya.Mechanisms.schur_square_completion
#print axioms Polya.Mechanisms.schur_nonnegative_iff
#print axioms Polya.Mechanisms.schur_negative_direction
#print axioms Polya.Mechanisms.fermion_difference_identity
#print axioms Polya.Mechanisms.fermion_difference_nonneg
#print axioms Polya.Mechanisms.decreasing_kernel_signed_block
#print axioms Polya.Mechanisms.rectangular_density_squared_bound

#print axioms Polya.Elimination.coupling_pairing
#print axioms Polya.Elimination.product_pairing
#print axioms Polya.Elimination.mass_nonneg
#print axioms Polya.Elimination.rowDensity_nonneg
#print axioms Polya.Elimination.rowDensity_sq
#print axioms Polya.Elimination.rowDensity_mass
#print axioms Polya.Elimination.bilinear_sub_left
#print axioms Polya.Elimination.bilinear_sub_right
#print axioms Polya.Elimination.bilinear_symmetric
#print axioms Polya.Elimination.quadratic_sub
#print axioms Polya.Elimination.quadratic_sub_matrix
#print axioms Polya.Elimination.schurEnergy_matrix_formula
#print axioms Polya.Elimination.blockEnergy_matrix_formula
#print axioms Polya.Elimination.block_square_completion
#print axioms Polya.Elimination.density_defect_schur_identity
#print axioms Polya.Elimination.density_defect_schur_matrix_identity
#print axioms Polya.Elimination.density_defect_shift_invariant
#print axioms Polya.Elimination.positivePart_rayleigh_le
#print axioms Polya.Elimination.finite_weighted_frame_avp
#print axioms Polya.Elimination.finite_frame_avp
#print axioms Polya.CrossingDensity.dot_apply_eq_quadratic
#print axioms Polya.CrossingDensity.skew_contraction
#print axioms Polya.CrossingDensity.radial_contraction_invariant
#print axioms Polya.CrossingDensity.radial_residual_sq_bound
#print axioms Polya.CrossingDensity.radial_residual_bound
#print axioms Polya.CrossingDensity.regularized_radial_residual_bound
#print axioms Polya.CrossingDensity.weighted_radial_residual_bound
#print axioms Polya.CrossingDensity.weighted_regularized_radial_residual_bound
