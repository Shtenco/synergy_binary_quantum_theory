import BQG.Core
import BQG.V4Data
import BQG.V4Spectral
import BQG.Continuation
import BQG.OpticalV17
import BQG.HistoricalChain

-- The kernel reports precisely which logical principles/native certificates
-- these declarations depend on. No custom physics axiom is introduced.
#print axioms BQG.geometric_HH
#print axioms BQG.transport_HDA
#print axioms BQG.reverse_HDA_defect
#print axioms BQG.reconstruct_history
#print axioms BQG.nine_null_directions
#print axioms BQG.higgs_neutral_mass_factor
#print axioms BQG.V4.V4_exact_gaps

#print axioms BQG.weak_commutator_limit
#print axioms BQG.V17.optical_kernel_iff
#print axioms BQG.optical_einstein_components
#print axioms BQG.history_transfers_bracket
