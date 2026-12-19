import ShellCheck

/-!
Endpoint weights on End(V) and the two directions between the charged
support and a chosen neutral singlet. Lean 4 core, no Mathlib.
We count in sixths because the existing relCharge3 lists charges in thirds.
-/
namespace ShapeOfReality.Carrier

/-- Among affine weights, symmetry between endpoints and w(q,q) = 1+q
determine both coefficients. Only the endpoints 0 and 1 are needed. -/
theorem endpoint_rule (a b c : Rat)
    (symm : a+b = a+c) (neutral : a = 1) (unit : a+b+c = 2) :
    a = 1 ∧ b = 1/2 ∧ c = 1/2 := by grind

/-- Six times the eigenvalue of X ↦ X + (QX + XQ)/2 on Eᵢⱼ. -/
def weight6 (i j : Nat) := 6 + i + j
def row6 (i : Nat) (qs : List Nat) := (qs.map (weight6 i)).sum
def sum6 (ps qs : List Nat) := (ps.map fun i => row6 i qs).sum

theorem row_weight (i : Nat) (qs : List Nat) :
    row6 i qs = (6+i)*qs.length + qs.sum := by
  induction qs with
  | nil => simp [row6]
  | cons j js ih =>
    simp only [row6, List.map_cons, List.sum_cons, List.length_cons, weight6] at *
    grind

theorem pair_weight (ps qs : List Nat) :
    sum6 ps qs = 6*ps.length*qs.length + ps.sum*qs.length + ps.length*qs.sum := by
  induction ps with
  | nil => simp [sum6]
  | cons i is ih =>
    simp only [sum6, List.map_cons, List.sum_cons, List.length_cons] at *
    rw [row_weight]
    grind

/-- For any list of charges in thirds the trace is d² + d Tr Q. -/
theorem endpoint_trace (qs : List Nat) :
    sum6 qs qs = 6*qs.length^2 + 2*qs.length*qs.sum := by
  rw [pair_weight]
  grind

theorem carrier_trace : sum6 relCharge3 relCharge3 = 6*88 := by
  rw [endpoint_trace, carrier_counts.1, carrier_counts.2.2.1]

section Operators
open Lean.Grind.Semiring
variable {R : Type} [Lean.Grind.Semiring R]

/-- P projects onto charged directions, U onto one neutral reference line. -/
def oriented (p u x : R) := p*x*u + u*x*p

theorem sandwich (a b c d x : R) :
    a*(b*x*c)*d = (a*b)*x*(c*d) := by simp only [mul_assoc]

/-- The two off-diagonal blocks form an actual projection.
Multiplication is allowed to be noncommutative throughout. -/
theorem oriented_projection (p u x : R) (pp : p*p=p) (uu : u*u=u)
    (pu : p*u=0) (up : u*p=0) :
    oriented p u (oriented p u x) = oriented p u x := by
  unfold oriented
  simp only [left_distrib, right_distrib, sandwich, pp, uu, pu, up,
    zero_mul, mul_zero, add_zero]
  rw [add_comm 0, add_zero]

/-- Equivariance under left and right multiplication implies stability
under the commutator action in a ring. -/
theorem oriented_invariance (p u g x : R) (gp : g*p=p*g) (gu : g*u=u*g) :
    oriented p u (g*x) = g*oriented p u x ∧
    oriented p u (x*g) = oriented p u x*g := by
  have left (a b : R) (ha : g*a=a*g) : a*(g*x)*b = g*(a*x*b) := by
    rw [← mul_assoc a g x, ← ha]
    simp only [mul_assoc]
  have right (a b : R) (hb : g*b=b*g) : a*(x*g)*b = a*x*b*g := by
    simp only [mul_assoc, hb]
  unfold oriented
  constructor
  · rw [left_distrib, left p u gp, left u p gu]
  · rw [right_distrib, right p u gu, right u p gp]

theorem singlet_annihilator (p u g : R) (gu : g*u=0) (ug : u*g=0) :
    oriented p u g = 0 := by
  simp only [oriented, ug, zero_mul, mul_assoc p g u, gu, mul_zero, add_zero]
/-- Twice K, with no division needed. -/
def twiceK (q x : R) := x + x + (q*x + x*q)

/-- The endpoint operation respects the split into reference maps
and the complementary maps. -/
theorem endpoint_preserves_oriented (p u q x : R)
    (qp : q*p=p*q) (qu : q*u=u*q) :
    oriented p u (twiceK q x) = twiceK q (oriented p u x) := by
  have add (a b : R) : oriented p u (a+b) = oriented p u a + oriented p u b := by
    simp only [oriented, left_distrib, right_distrib, add_assoc]
    rw [← add_assoc (p*b*u), add_comm (p*b*u), add_assoc]
  obtain ⟨hl, hr⟩ := oriented_invariance p u q x qp qu
  unfold twiceK
  rw [add, add, add, hl, hr]

end Operators

/-- One neutral line paired with each charged axis in both directions.
List multiplicities label independent matrix units, even at equal charge. -/
def charged (qs : List Nat) := qs.filter (· ≠ 0)
def orientedWeights6 (qs : List Nat) :=
  (charged qs).flatMap fun q => [weight6 0 q, weight6 q 0]

theorem oriented_counts (qs : List Nat) :
    (orientedWeights6 qs).length = 2*(charged qs).length ∧
    (orientedWeights6 qs).sum = 12*(charged qs).length + 2*qs.sum := by
  induction qs with
  | nil => simp [orientedWeights6, charged]
  | cons q qs ih =>
    by_cases h : q = 0
    · subst q
      simpa [orientedWeights6, charged] using ih
    · simp [orientedWeights6, charged, h, weight6] at *
      omega

theorem oriented_carrier :
    (orientedWeights6 relCharge3).length = 10 ∧
    (orientedWeights6 relCharge3).sum = 6*13 := by
  rw [(oriented_counts _).1, (oriented_counts _).2, charged,
      carrier_counts.2.1, carrier_counts.1]
  decide

/-- The endpoint trace on those ten maps equals half the total absolute
charge difference on all maps for this spectrum. Both sides in sixths. -/
theorem oriented_gap_identity :
    (orientedWeights6 relCharge3).sum =
      (relCharge3.map fun x => (relCharge3.map fun y => absDiff x y).sum).sum := by
  decide

/-- Supply the actual oriented matrix-unit count to the spectral sum.
The right side is exact at every cutoff, including zero. -/
theorem per_reference_map (M : Nat) :
    ShellCheck.total M / ((orientedWeights6 relCharge3).length : Rat) =
      H 5 M / 30 - (M : Rat) * (inv1 M)^5 / 60 := by
  rw [(oriented_counts _).1, charged]
  push_cast
  exact ShellCheck.per_direction M

end ShapeOfReality.Carrier

#print axioms ShapeOfReality.Carrier.endpoint_rule
#print axioms ShapeOfReality.Carrier.carrier_trace
#print axioms ShapeOfReality.Carrier.oriented_projection
#print axioms ShapeOfReality.Carrier.oriented_invariance
#print axioms ShapeOfReality.Carrier.endpoint_preserves_oriented
#print axioms ShapeOfReality.Carrier.oriented_gap_identity
#print axioms ShapeOfReality.Carrier.per_reference_map
