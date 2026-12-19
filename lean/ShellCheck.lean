import ParticleZooTheorems
/- Independent checks based on sections 1, 2, 3, 6, 7.
   The definitions S6, S5sum, S4sum contain six times the respective
   conformal scalar sums. No limits or physical identifications are assumed. -/
namespace ShapeOfReality.ShellCheck

/-- The difference of two consecutive sixth powers, expressed through the same
two consecutive integers as the S⁴ multiplicity and eigenvalue. -/
theorem sixth_difference (m : Int) :
    (m+1)^6 - m^6 =
    (2*m+1) * (1 + 4*(m*(m+1)) + 3*(m*(m+1))^2) := by
  grind

/-- With m = l+1 and λ = m(m+1), the sum and difference of adjacent
cubes produce the two factors 1+λ and 1+3λ. -/
theorem adjacent_cubes (m : Int) :
    (m+1)^3 - m^3 = 1 + 3*m*(m+1) ∧
    (m+1)^3 + m^3 = (2*m+1)*(1 + m*(m+1)) := by
  grind

/-- With the S6 coefficient normalized to one, cancel both the
H3 coefficient and the constant in the three finite-sum identities. -/
theorem only_coefficients (b c : Rat) :
    (10 - 4*b + 2*c = 0 ∧ -14 + 5*b - 2*c = 0) ↔
    (b = 4 ∧ c = 3) := by
  grind

/-- Exact at every cut-off. No zeta value or infinite sum appears here. -/
theorem pure_fifth (M : Nat) :
    S6 M + 4 * S5sum M + 3 * S4sum M =
       2 * H 5 M - (M : Rat) * (inv1 M)^5 := by
  rw [s4_zetaConf6_partial, s4_zetaConf5_partial, s4_zetaConf4_partial]
  have hu := inv1_spec M
  grind

/-- The same result starting directly from the eigenvalues and multiplicities. -/
def layer (l : Nat) : Rat :=
  s4Mult l * ((s4Eig l)⁻¹^6 + 4*(s4Eig l)⁻¹^5 + 3*(s4Eig l)⁻¹^4)

def total : Nat → Rat
  | 0 => 0
  | k + 1 => total k + layer k

theorem layer_eq (l : Nat) :
    6 * layer l = (2 * ((l : Rat) + 1) + 1) *
    ((inv1 l)^5 * (inv1 (l+1))^5 + 4*(inv1 l)^4 * (inv1 (l+1))^4 +
      3*(inv1 l)^3 * (inv1 (l+1))^3) := by
  have hu := inv1_spec l
  have hw := inv1_spec (l+1)
  push_cast at hw
  have he : (s4Eig l)⁻¹ = inv1 l * inv1 (l+1) := by
    have hm : s4Eig l * (inv1 l * inv1 (l+1)) = 1 := by
      unfold s4Eig
      grind
    have hn : s4Eig l ≠ 0 := by
      intro hz
      rw [hz] at hm
      grind
    grind
  unfold layer
  rw [he]
  unfold s4Mult
  grind

/-- At each shell the two adjacent terms have a simple boundary
cancellation. This is an independent route to the partial-sum formula. -/
theorem adjacent_layer (l : Nat) :
    6 * layer l =
    ((l : Rat)+2)*(inv1 l)^5 - ((l : Rat)+1)*(inv1 (l+1))^5 := by
  rw [layer_eq]
  have hu := inv1_spec l
  have hw := inv1_spec (l+1)
  push_cast at hw
  grind

theorem total_eq (M : Nat) :
    6 * total M = S6 M + 4 * S5sum M + 3 * S4sum M := by
  induction M with
  | zero => simp [total, S6, S5sum, S4sum] <;> grind
  | succ n ih =>
    simp only [total, S6, S5sum, S4sum]
    have := layer_eq n
    grind

/-- Conditional on distributing the sum over both orientations of every
nonzero carrier entry. The carrier is counted directly. -/
theorem per_direction (M : Nat) :
    total M / (2 * ((relCharge3.filter (· ≠ 0)).length : Rat)) =
       H 5 M / 30 - (M : Rat) * (inv1 M)^5 / 60 := by
  rw [carrier_counts.2.1]
  have h := total_eq M
  rw [pure_fifth] at h
  norm_cast
  grind

/-- If the model takes the reciprocal-integer criterion, the positive
unit excess and the dimensional calibration, there is no extra
coprimality assumption. The three and the five come from the counts. -/
theorem calibrated_counts (p q r n : Nat) (hp : 2 ≤ p) (hlt : p < q)
    (hint : (p*p-1)*(q*q-1) ∣ 24*p*q)
    (hunit : p*q*r+1 = q*r + p*r + p*q)
    (hn : 2 < n) (hcal : n*(n-1)*(n-2)*(n+1) = 24) :
    n = q ∧ r = p + q ∧ r = (relCharge3.filter (· ≠ 0)).length ∧
    3*n = relCharge3.sum ∧ p*q*r = 30 := by
  obtain ⟨rfl,rfl⟩ := (trefoil_unique_integer_inv_cs p q hp hlt).mp hint
  have hr := (trefoil_unit_closures r).1.mp hunit
  have h3 := (dim_three_unique_calibration n hn).mp hcal
  subst r
  subst n
  decide

end ShapeOfReality.ShellCheck
#print axioms ShapeOfReality.ShellCheck.per_direction
#print axioms ShapeOfReality.ShellCheck.calibrated_counts
