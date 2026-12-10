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
