import BQG.TriangularRepair

/-! Protected-block repair identities. The amplitude, support and analytic
bounds are external premises, not established by these ring identities. -/
namespace BQG.ProtectedRepair
open BQG.TriangularRepair

theorem protected_deflation {R : Type*} [Ring R]
    (a p q t u : R) (hat : a*t=1) (hpt : p*t=0)
    (hqt : q*t=0) (hpu : p*u=0) :
    a*(u-t*a*u)=0 ∧ p*(u-t*a*u)=0 ∧ q*(u-t*a*u)=q*u := by
  constructor
  · calc
      a*(u-t*a*u)=a*u-(a*t)*a*u := by noncomm_ring
      _=0 := by rw [hat,one_mul,sub_self]
  · constructor
    · calc
        p*(u-t*a*u)=p*u-(p*t)*a*u := by noncomm_ring
        _=0 := by rw [hpu,hpt,zero_mul,sub_zero]
    · calc
        q*(u-t*a*u)=q*u-(q*t)*a*u := by noncomm_ring
        _=q*u := by rw [hqt,zero_mul,sub_zero]

theorem protected_nilpotent_inverse {R : Type*} [Ring R]
    (a p q t z : R) (n : ℕ) (hbt : a*t=1-z) (hz : z^n=0)
    (hpt : p*t=0) (hqt : q*t=0) :
    a*(t*finiteSeries z n)=1 ∧ p*(t*finiteSeries z n)=0 ∧
      q*(t*finiteSeries z n)=0 := by
  refine ⟨nilpotent_repair_inverse a t z n hbt hz, ?_, ?_⟩
  · rw [← mul_assoc,hpt,zero_mul]
  · rw [← mul_assoc,hqt,zero_mul]

#print axioms protected_deflation
#print axioms protected_nilpotent_inverse
end BQG.ProtectedRepair
