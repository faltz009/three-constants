/-!
# Particle Zoo & Hopf-Tower Theorems

Author: Walter Henrique Alves da Silva (formalized December 2026)
Toolchain: Lean 4 core only (checked with Lean 4.37.1). No Mathlib, no `sorry`,
no custom `axiom`. Run `lean ParticleZooTheorems.lean`; the `#print axioms` lines at the
bottom list only Lean's standard `propext`, `Classical.choice`, `Quot.sound`, and the
counting blocks use none.

## What each section certifies

1. **Three dimensions.** For `n > 2`, `1/cs(T(n-1,n)) = R_{Sⁿ}` reads
   `n(n-1)(n-2)(n+1) = 24`, and its only solution is `n = 3`.
2. **The trefoil.** For a torus knot `T(p,q)` the Chern–Simons value used throughout
   *The Shape of Reality* is `cs(T(p,q)) = (p²-1)(q²-1)/(24pq) = a₂(T(p,q))/(pq)`, where
   `a₂ = (p²-1)(q²-1)/24` is the second Conway coefficient (Kirk–Klassen for the
   Chern–Simons reading). Its inverse is an integer for exactly one pair `2 ≤ p < q`:
   `(2,3)`, with value `6`. Coprimality is not needed; the divisibility alone forces it.
   It is also the only torus knot with `a₂ = 1`, so its `1/cs` is its winding product
   `pq = 2·3`: three rises and three falls, six half-turns of `π`.
3. **The S⁴ spectrum.** The conformal scalar on S⁴ has shells `l = 0,1,2,…` with
   eigenvalue `(l+1)(l+2)` and multiplicity `(l+1)(l+2)(2l+3)/6`.
   * `s = 3`: every partial sum is exactly `1/6 - 1/(6(N+1)²)`, so `ζ_conf(3) = 1/6`.
   * `s = 4, 5`: exactly `(ζ(3) - 1)/3` and `(5 - 4ζ(3))/6`. Both carry `ζ(3)`, irrational
     by Apéry's theorem. These two cases do not decide rationality at s = 6.
   * `s = 6`: every partial sum of `Σ (2m+1)/(m(m+1))⁵` equals
     `2·H₅(M) + 10·H₃(M) - 14` plus four tails that vanish as `M → ∞`. Hence
     `ζ_conf(6) = (ζ(5) + 5ζ(3) - 7)/3`: the even zeta values cancel exactly and the
     weight-5 coefficient is `1/3`. Over the `2·rank Q = 10` oriented charge directions this
     gives the proton's `ζ(5)/30`, and `30 = 6·5 = (1/cs)·w`: the same two numbers write
     both terms of `m_p/m_e = 6π⁵ + ζ(5)/30`.
   * The truncated sums used for `s = 4, 5, 6` are proved equal to `6·Σ mult·eig^(-s)`
     over the same shells, so every closed form is a statement about the spectrum itself.
   * What Lean does not do here: take the limit `M → ∞` (core Lean has no reals). The
     tails are explicit powers of `1/(M+1)`; `H_j(M) → ζ(j)` is the definition of `ζ`.
4. **Koide as a triad.** Over any commutative ring without additive torsion (ℝ included),
   splitting a root-mass vector into its `(1,1,1)` part and its perpendicular plane gives
   `9|v|² = 3S² + |D|²`. Equal parts (`θ = 45°`) holds exactly when
   `3(v₀²+v₁²+v₂²) = 2(v₀+v₁+v₂)²` (`Q = 2/3`). Every triad `M(1 + y_k)` with
   `Σ y_k = 0`, `Σ y_k² = 3` (the case `y_k = √2 cos(δ + 2πk/3)`, for any `δ`) lies on it.
5. **Amphichiral knots sit at ½.** If a knot equals its mirror image, `cs ≡ -cs (mod 1)`,
   so `cs mod 1 ∈ {0, ½}`. A closed mode with mass `(1/cs)·π^w` needs `cs ≢ 0`, which
   leaves `½`. The only amphichiral value strictly between 0 and 1 is `½`, so
   `1/cs(4₁) = 2`. SnapPy gives `cs(4₁) ≡ 0` modulo `½` (a cusped manifold's CS is
   defined mod `½`), and both lifts mod 1, `0` and `½`, are this class.
6. **The carrier counts.** From Furey's relative charges `(0,0,0,⅓,⅓,⅓,1,1)`, Lean
   computes `Tr Q = 3`, `rank Q = 5`, `dim V = 8` (defined from the vector, not typed in), the `22` charge-preserving and `42`
   charge-changing ordered pairs of `End(V)` (`64` in all), `½ Tr|ad_Q| = 13`
   (`κ_H = 13/8`), the hypercharge clocks `(2,2,2,3,3,6,0,0)`, and the integers
   `30, 10, 61, 88, 52, 59, 81, 112`, and the fractions `3/8`, `9/4`, `2/3`, `2/9`, `27/8`.

7. **Where the 5 comes from.** The only spherical triangle group with pairwise-coprime
   orders is `(2,3,5)`. Closing the trefoil's `(2,3)` by one unit twist gives third fibre
   `pq ∓ 1 = 5` or `7`, the two π-exponents of the spectrum. The `(2,3,5)` angle excess is
   exactly `1/30`, the proton's denominator.
8. **Bridges.** With `π`, `e`, `√3` as symbols in any commutative ring:
   `m_p·α_bare = ⅔e³` (the up-quark charge), and `9π⁵/e³ = 16πe·(π sin 60°/e)⁴`: the two α
   expressions differ by the fourth power of `π sin 60°/e`, which is not 1 (a rewriting only).
9. **The trefoil shell.** The S⁴ shell with eigenvalue `6 = pq` has exactly `5` states, and
   it is the only shell whose state count equals its knot's winding sum. The S³ wave of
   `T(p,q)` has frequency `pq` only for the trefoil (genus one).
10. **Hypercharges and broken generators.** The charged eigenspaces of `Q` have sizes `3` and
   `2` (the trefoil's pair). From them: gauge dimensions `12` and `9`, the broken `3`, so
   `61 = d² - 3` and `52 = d² - 12` are read off the vector. Anomaly cancellation with the
   positron's unit charge forces every hypercharge; for `N` colours the clocks are
   `T(N-1, N)`, and `N = 3` gives the trefoil with `Y_Q = 1/6 = cs(T(2,3))`.
11. **The limit.** `6·ζ_conf(6)` after `M` terms is `2H₅ + 10H₃ - 14` within `14/(M+1)²`.

Scope. Lean checks that every integer and fraction in the formulas follows from the stated
premises with no other choice. The premises carry the physics (a stable mode is a closed
torus knot with integer `1/cs`; the carrier is Furey's; the vacuum is anomaly-free); Lean
does not and cannot assign that meaning, as no proof assistant can prove `F = ma`.
Numerical values (π, e, ζ(5) are not in core Lean) are computed by the Python check.

External certificates used alongside this file: SnapPy 3.3 gives
`cs(L6a1) = 1/24` and `cs(L9n6) = -1/12` (the mirror link gives `+1/12`), agreeing to
56 digits in quad-double precision. `-1` surgery on the trefoil is the Poincaré sphere
(classical; SnapPy's coset enumeration gives `|π₁| = 120`).
-/

namespace ShapeOfReality

-- ============================================================================
-- 1. THREE DIMENSIONS: n(n-1)(n-2)(n+1) = 24 ↔ n = 3 (for n > 2)
-- ============================================================================

/-- Past `n = 3`, `n(n-1)(n-2)(n+1) ≥ 4·3·2·5 = 120 > 24`. -/
theorem calibration_gt_24_of_ge_four (n : Nat) (h : 4 ≤ n) :
    24 < n * (n - 1) * (n - 2) * (n + 1) := by
  have h1 : 3 ≤ n - 1 := by omega
  have h2 : 2 ≤ n - 2 := by omega
  have h3 : 5 ≤ n + 1 := by omega
  have m1 : 4 * 3 ≤ n * (n - 1) := Nat.mul_le_mul h h1
  have m2 : 4 * 3 * 2 ≤ n * (n - 1) * (n - 2) := Nat.mul_le_mul m1 h2
  have m3 : 4 * 3 * 2 * 5 ≤ n * (n - 1) * (n - 2) * (n + 1) := Nat.mul_le_mul m2 h3
  omega

/-- `1/cs(T(n-1,n)) = 24/((n-2)(n+1))` equals the scalar curvature `R_{Sⁿ} = n(n-1)`
    of the unit n-sphere exactly when `n = 3`. -/
theorem dim_three_unique_calibration (n : Nat) (hn : 2 < n) :
    n * (n - 1) * (n - 2) * (n + 1) = 24 ↔ n = 3 := by
  constructor
  · intro heq
    by_cases h3 : n = 3
    · exact h3
    · have h4 : 4 ≤ n := by omega
      have hgt := calibration_gt_24_of_ge_four n h4
      omega
  · intro h3
    subst h3
    rfl

-- ============================================================================
-- 2. THE TREFOIL: (p²-1)(q²-1) ∣ 24pq ↔ (p, q) = (2, 3) FOR 2 ≤ p < q
-- ============================================================================

/-- `(x - 1)(x + 1) = x² - 1` for `x ≥ 1`. -/
theorem sq_sub_one_factor (x : Nat) (hx : 1 ≤ x) :
    (x - 1) * (x + 1) = x * x - 1 := by
  obtain ⟨k, rfl⟩ : ∃ k, x = k + 1 := ⟨x - 1, by omega⟩
  have : k * (k + 2) = (k + 1) * (k + 1) - 1 := by grind
  simpa using this

/-- For `p ≥ 5` and `q > p`, `24pq < (p² - 1)(q² - 1)`, so `1/cs < 1`. -/
theorem inv_cs_lt_one_of_p_ge_five (p q : Nat) (hp : 5 ≤ p) (hpq : p < q) :
    24 * p * q < (p * p - 1) * (q * q - 1) := by
  have hfactP : (p - 1) * (p + 1) = p * p - 1 := sq_sub_one_factor p (by omega)
  have hfactQ : (q - 1) * (q + 1) = q * q - 1 := sq_sub_one_factor q (by omega)
  have hA : p * q ≤ (p + 1) * (q - 1) := by
    obtain ⟨b, rfl⟩ : ∃ b, q = p + 1 + b := ⟨q - (p + 1), by omega⟩
    have : p * (p + 1 + b) ≤ (p + 1) * (p + b) := by grind
    simpa [Nat.add_sub_cancel] using this
  have hB : 28 ≤ (p - 1) * (q + 1) :=
    Nat.mul_le_mul (by omega : 4 ≤ p - 1) (by omega : 7 ≤ q + 1)
  have hpos : 0 < p * q := Nat.mul_pos (by omega) (by omega)
  have h28_le : 28 * (p * q) ≤ ((p - 1) * (q + 1)) * ((p + 1) * (q - 1)) :=
    Nat.mul_le_mul hB hA
  have h_reassoc :
      ((p - 1) * (q + 1)) * ((p + 1) * (q - 1)) =
      ((p - 1) * (p + 1)) * ((q - 1) * (q + 1)) := by
    simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
  rw [h_reassoc, hfactP, hfactQ] at h28_le
  have h_lhs : 24 * p * q = 24 * (p * q) := by simp [Nat.mul_assoc]
  omega

theorem inv_cs_lt_one_p2 (q : Nat) (hq : 17 ≤ q) :
    24 * 2 * q < (2 * 2 - 1) * (q * q - 1) := by
  obtain ⟨k, rfl⟩ : ∃ k, q = k + 17 := ⟨q - 17, by omega⟩
  grind

theorem inv_cs_lt_one_p3 (q : Nat) (hq : 10 ≤ q) :
    24 * 3 * q < (3 * 3 - 1) * (q * q - 1) := by
  obtain ⟨k, rfl⟩ : ∃ k, q = k + 10 := ⟨q - 10, by omega⟩
  grind

theorem inv_cs_lt_one_p4 (q : Nat) (hq : 7 ≤ q) :
    24 * 4 * q < (4 * 4 - 1) * (q * q - 1) := by
  obtain ⟨k, rfl⟩ : ∃ k, q = k + 7 := ⟨q - 7, by omega⟩
  grind

private theorem check_dvd (a b : Nat) (h : a ∣ b) (hne : b % a ≠ 0) : False := by
  have := Nat.mod_eq_zero_of_dvd h
  exact hne this

/-- **The trefoil is the only torus knot with integer inverse Chern–Simons value.**
    For `2 ≤ p < q`, `24pq / [(p²-1)(q²-1)] = pq / a₂(T(p,q))` is an integer exactly
    when `(p, q) = (2, 3)`, where it equals `6`. No coprimality hypothesis is used:
    every pair other than `(2,3)` fails the divisibility outright. -/
theorem trefoil_unique_integer_inv_cs (p q : Nat) (hp : 2 ≤ p) (hpq : p < q) :
    (p * p - 1) * (q * q - 1) ∣ 24 * p * q ↔ p = 2 ∧ q = 3 := by
  constructor
  · intro hdvd
    have hpos_num : 0 < 24 * p * q :=
      Nat.mul_pos (Nat.mul_pos (by omega) (by omega)) (by omega)
    have hle : (p * p - 1) * (q * q - 1) ≤ 24 * p * q := Nat.le_of_dvd hpos_num hdvd
    have hp_lt5 : p < 5 := by
      by_cases hlt : p < 5
      · exact hlt
      · exfalso
        have := inv_cs_lt_one_of_p_ge_five p q (by omega) hpq
        omega
    by_cases hp2 : p = 2
    · subst hp2
      have hq_lt : q < 17 := by
        by_cases hq17 : q < 17
        · exact hq17
        · exfalso; have := inv_cs_lt_one_p2 q (by omega); omega
      -- q = 3 gives 3·8 = 24 ∣ 144 (quotient 6); q = 4, …, 16 each fail the divisibility.
      by_cases h3 : q = 3; · exact ⟨rfl, h3⟩
      exfalso
      by_cases h4  : q = 4;  · subst h4;  exact check_dvd _ _ hdvd (by decide)
      by_cases h5  : q = 5;  · subst h5;  exact check_dvd _ _ hdvd (by decide)
      by_cases h6  : q = 6;  · subst h6;  exact check_dvd _ _ hdvd (by decide)
      by_cases h7  : q = 7;  · subst h7;  exact check_dvd _ _ hdvd (by decide)
      by_cases h8  : q = 8;  · subst h8;  exact check_dvd _ _ hdvd (by decide)
      by_cases h9  : q = 9;  · subst h9;  exact check_dvd _ _ hdvd (by decide)
      by_cases h10 : q = 10; · subst h10; exact check_dvd _ _ hdvd (by decide)
      by_cases h11 : q = 11; · subst h11; exact check_dvd _ _ hdvd (by decide)
      by_cases h12 : q = 12; · subst h12; exact check_dvd _ _ hdvd (by decide)
      by_cases h13 : q = 13; · subst h13; exact check_dvd _ _ hdvd (by decide)
      by_cases h14 : q = 14; · subst h14; exact check_dvd _ _ hdvd (by decide)
      by_cases h15 : q = 15; · subst h15; exact check_dvd _ _ hdvd (by decide)
      have h16 : q = 16 := by omega
      subst h16; exact check_dvd _ _ hdvd (by decide)
    · exfalso
      by_cases hp3 : p = 3
      · subst hp3
        have hq_lt : q < 10 := by
          by_cases hq10 : q < 10
          · exact hq10
          · exfalso; have := inv_cs_lt_one_p3 q (by omega); omega
        -- q = 4, …, 9 each fail the divisibility (q = 6 included).
        by_cases h4 : q = 4; · subst h4; exact check_dvd _ _ hdvd (by decide)
        by_cases h5 : q = 5; · subst h5; exact check_dvd _ _ hdvd (by decide)
        by_cases h6 : q = 6; · subst h6; exact check_dvd _ _ hdvd (by decide)
        by_cases h7 : q = 7; · subst h7; exact check_dvd _ _ hdvd (by decide)
        by_cases h8 : q = 8; · subst h8; exact check_dvd _ _ hdvd (by decide)
        have h9 : q = 9 := by omega
        subst h9; exact check_dvd _ _ hdvd (by decide)
      · have hp4 : p = 4 := by omega
        subst hp4
        have hq_lt : q < 7 := by
          by_cases hq7 : q < 7
          · exact hq7
          · exfalso; have := inv_cs_lt_one_p4 q (by omega); omega
        by_cases h5 : q = 5; · subst h5; exact check_dvd _ _ hdvd (by decide)
        have h6 : q = 6 := by omega
        subst h6; exact check_dvd _ _ hdvd (by decide)
  · intro h
    obtain ⟨hp2, hq3⟩ := h
    subst hp2; subst hq3
    exact ⟨6, rfl⟩

/-- `1/cs(T(2,3)) = 24·2·3 / (3·8) = 6`, and `a₂(T(2,3)) = 3·8/24 = 1`. -/
theorem trefoil_inv_cs_eq_six :
    (24 * 2 * 3) / ((2 * 2 - 1) * (3 * 3 - 1)) = 6 ∧
    ((2 * 2 - 1) * (3 * 3 - 1)) / 24 = 1 := by decide

/-- **The trefoil is the only torus knot with `a₂ = 1`.** Since `1/cs = pq/a₂`, it is the only
    torus knot whose inverse Chern–Simons value is its winding product `pq` itself. -/
theorem trefoil_unique_a2_one (p q : Nat) (hp : 2 ≤ p) (hpq : p < q) :
    (p * p - 1) * (q * q - 1) = 24 ↔ p = 2 ∧ q = 3 := by
  constructor
  · intro h
    have hdvd : (p * p - 1) * (q * q - 1) ∣ 24 * p * q :=
      ⟨p * q, by rw [h, Nat.mul_assoc]⟩
    exact (trefoil_unique_integer_inv_cs p q hp hpq).mp hdvd
  · rintro ⟨rfl, rfl⟩; decide

/-- **Six half-turns.** The trefoil `T(2,3)` rises and falls `3` times while it goes `2` times
    around: `3` ups and `3` downs, `6` half-turns of `π` each, `6π` of phase. Because
    `a₂(T(2,3)) = 1`, this half-turn count `2·3` is exactly `1/cs`. -/
theorem trefoil_half_turns :
    3 + 3 = 2 * 3 ∧ (24 * 2 * 3) / ((2 * 2 - 1) * (3 * 3 - 1)) = 2 * 3 := by decide

-- ============================================================================
-- 3. THE S⁴ CONFORMAL SPECTRUM: ζ_conf(3) = 1/6 AND ζ_conf(6) = (ζ(5)+5ζ(3)-7)/3
-- ============================================================================

/-- Adjacent shells differ by the multiplet size: `(m+1)² - m² = 2m + 1`. -/
theorem s4_shell_boundary_diff (m : Nat) :
    (m + 1) * (m + 1) - m * m = 2 * m + 1 := by
  grind

/-- Multiplicity of the `l`-th conformal scalar shell on S⁴. -/
def s4Mult (l : Nat) : Rat := ((l:Rat) + 1) * ((l:Rat) + 2) * (2 * (l:Rat) + 3) / 6

/-- Eigenvalue of the `l`-th conformal scalar shell on S⁴. -/
def s4Eig (l : Nat) : Rat := ((l:Rat) + 1) * ((l:Rat) + 2)

/-- Partial sums of `ζ_conf(3) = Σ_l mult(l) / eig(l)³` over the first `N` shells. -/
def zetaConf3Partial : Nat → Rat
  | 0 => 0
  | N + 1 => zetaConf3Partial N + s4Mult N / (s4Eig N * s4Eig N * s4Eig N)

/-- **`ζ_conf(3) = 1/6`, with the exact remainder.** After `N` shells the sum is
    `1/6 - 1/(6(N+1)²)`: the whole tower telescopes onto `1/6 = cs(T(2,3)) = 1/R_{S³}`. -/
theorem zetaConf3_partial (N : Nat) :
    zetaConf3Partial N = 1/6 - 1/(6 * (((N:Rat) + 1) * ((N:Rat) + 1))) := by
  induction N with
  | zero => simp [zetaConf3Partial]; grind
  | succ n ih =>
    simp only [zetaConf3Partial, ih, s4Mult, s4Eig]
    have h1 : ((n:Rat) + 1) ≠ 0 := by grind
    have h2 : ((n:Rat) + 2) ≠ 0 := by grind
    push_cast
    grind

/-- The `s = 6` summand `(2m+1)/(m(m+1))⁵` in Catalan partial fractions, cleared over ℤ.
    Coefficients at `1/m^j`: `-5, 5, -3, 1`; at `1/(m+1)^j`: `5, 5, 3, 1` (`j = 2…5`),
    the Catalan-triangle row `5, 5, 3, 1`. Even `j` carry opposite signs and cancel in the
    sum; odd `j` carry equal signs and survive. -/
theorem s4_catalan_s6_polynomial (m : Int) :
    2*m + 1 =
      (-5)*m^3*(m+1)^5 + 5*m^2*(m+1)^5 + (-3)*m*(m+1)^5 + 1*(m+1)^5
      + 5*m^5*(m+1)^3 + 5*m^5*(m+1)^2 + 3*m^5*(m+1) + 1*m^5 := by
  grind

/-- The same partial fractions over ℚ, written with `u = 1/x` and `w = 1/(x+1)`. -/
theorem s4_catalan_s6 (x u w : Rat) (hu : u * x = 1) (hw : w * (x + 1) = 1) :
    (2*x + 1) * u^5 * w^5 =
      -5*u^2 + 5*u^3 - 3*u^4 + u^5 + 5*w^2 + 5*w^3 + 3*w^4 + w^5 := by
  grind

/-- `1/(M+1)`. -/
def inv1 (M : Nat) : Rat := ((M:Rat) + 1)⁻¹

theorem inv1_spec (M : Nat) : inv1 M * ((M:Rat) + 1) = 1 := by
  unfold inv1
  have : ((M:Rat) + 1) ≠ 0 := by grind
  grind

/-- Generalized harmonic partial sums `H_j(M) = Σ_{m=1}^{M} 1/m^j` (→ `ζ(j)`). -/
def H (j : Nat) : Nat → Rat
  | 0 => 0
  | M + 1 => H j M + (inv1 M)^j

/-- Partial sums `Σ_{m=1}^{M} (2m+1)/(m(m+1))⁵ = 6·ζ_conf(6)` truncated at `M`. -/
def S6 : Nat → Rat
  | 0 => 0
  | M + 1 => S6 M + (2 * ((M:Rat) + 1) + 1) * (inv1 M)^5 * (inv1 (M + 1))^5

/-- **`ζ_conf(6) = (ζ(5) + 5ζ(3) - 7)/3`, exactly at every truncation.**
    `6·ζ_conf(6)` up to `M` equals `2·H₅(M) + 10·H₃(M) - 14` plus four tails in
    `1/(M+1)` that vanish as `M → ∞`. No `ζ(2)` or `ζ(4)` appears. -/
theorem s4_zetaConf6_partial (M : Nat) :
    S6 M = 2 * H 5 M + 10 * H 3 M - 14
      + 5 * (inv1 M)^2 + 5 * (inv1 M)^3 + 3 * (inv1 M)^4 + (inv1 M)^5 := by
  induction M with
  | zero => simp [S6, H, inv1]; grind
  | succ n ih =>
    have hu := inv1_spec n
    have hw : inv1 (n + 1) * (((n:Rat) + 1) + 1) = 1 := by
      have := inv1_spec (n + 1); push_cast at this; grind
    have key := s4_catalan_s6 ((n:Rat) + 1) (inv1 n) (inv1 (n + 1)) hu hw
    simp only [S6, H]
    rw [ih]
    grind

/-- `s = 4` partial fractions: `(2x+1)/(x(x+1))³ = -1/x² + 1/x³ + 1/(x+1)² + 1/(x+1)³`. -/
theorem s4_catalan_s4 (x u w : Rat) (hu : u * x = 1) (hw : w * (x + 1) = 1) :
    (2*x + 1) * u^3 * w^3 = -u^2 + u^3 + w^2 + w^3 := by
  grind

/-- `s = 5` partial fractions: Catalan row `2, 2, 1`. -/
theorem s4_catalan_s5 (x u w : Rat) (hu : u * x = 1) (hw : w * (x + 1) = 1) :
    (2*x + 1) * u^4 * w^4 = 2*u^2 - 2*u^3 + u^4 - 2*w^2 - 2*w^3 - w^4 := by
  grind

/-- Partial sums `Σ_{m=1}^{M} (2m+1)/(m(m+1))³ = 6·ζ_conf(4)` truncated at `M`. -/
def S4sum : Nat → Rat
  | 0 => 0
  | M + 1 => S4sum M + (2 * ((M:Rat) + 1) + 1) * (inv1 M)^3 * (inv1 (M + 1))^3

/-- Partial sums `Σ_{m=1}^{M} (2m+1)/(m(m+1))⁴ = 6·ζ_conf(5)` truncated at `M`. -/
def S5sum : Nat → Rat
  | 0 => 0
  | M + 1 => S5sum M + (2 * ((M:Rat) + 1) + 1) * (inv1 M)^4 * (inv1 (M + 1))^4

/-- **`ζ_conf(4) = (ζ(3) - 1)/3`**, exactly at every truncation. -/
theorem s4_zetaConf4_partial (M : Nat) :
    S4sum M = 2 * H 3 M - 2 + (inv1 M)^2 + (inv1 M)^3 := by
  induction M with
  | zero => simp [S4sum, H, inv1]; grind
  | succ n ih =>
    have hu := inv1_spec n
    have hw : inv1 (n + 1) * (((n:Rat) + 1) + 1) = 1 := by
      have := inv1_spec (n + 1); push_cast at this; grind
    have key := s4_catalan_s4 ((n:Rat) + 1) (inv1 n) (inv1 (n + 1)) hu hw
    simp only [S4sum, H]
    rw [ih]
    grind

/-- **`ζ_conf(5) = (5 - 4ζ(3))/6`**, exactly at every truncation. -/
theorem s4_zetaConf5_partial (M : Nat) :
    S5sum M = 5 - 4 * H 3 M - 2 * (inv1 M)^2 - 2 * (inv1 M)^3 - (inv1 M)^4 := by
  induction M with
  | zero => simp [S5sum, H, inv1]; grind
  | succ n ih =>
    have hu := inv1_spec n
    have hw : inv1 (n + 1) * (((n:Rat) + 1) + 1) = 1 := by
      have := inv1_spec (n + 1); push_cast at this; grind
    have key := s4_catalan_s5 ((n:Rat) + 1) (inv1 n) (inv1 (n + 1)) hu hw
    simp only [S5sum, H]
    rw [ih]
    grind

/-- Partial sums of `ζ_conf(s) = Σ_l mult(l)·eig(l)^(-s)` over the first `N` shells. -/
def zetaConfPartial (s : Nat) : Nat → Rat
  | 0 => 0
  | N + 1 => zetaConfPartial s N + s4Mult N * ((s4Eig N)⁻¹)^s

/-- `1/eig(l) = 1/(l+1) · 1/(l+2)`. -/
theorem s4_eig_inv (n : Nat) : (s4Eig n)⁻¹ = inv1 n * inv1 (n + 1) := by
  unfold s4Eig inv1
  have h1 : ((n:Rat) + 1) ≠ 0 := by grind
  have h2 : ((n:Rat) + 2) ≠ 0 := by grind
  push_cast
  grind

private theorem inv1_succ_spec (n : Nat) : inv1 (n + 1) * (((n:Rat) + 1) + 1) = 1 := by
  have := inv1_spec (n + 1); push_cast at this; grind

/-- Shell `l` of `ζ_conf(s)`, times `6`, is the reduced summand `(2m+1)/(m(m+1))^(s-1)`,
    `m = l + 1` (here `s = 4, 5, 6`). -/
theorem s4_summand (n : Nat) :
    6 * (s4Mult n * ((s4Eig n)⁻¹)^4) = (2 * ((n:Rat) + 1) + 1) * (inv1 n)^3 * (inv1 (n + 1))^3 ∧
    6 * (s4Mult n * ((s4Eig n)⁻¹)^5) = (2 * ((n:Rat) + 1) + 1) * (inv1 n)^4 * (inv1 (n + 1))^4 ∧
    6 * (s4Mult n * ((s4Eig n)⁻¹)^6) = (2 * ((n:Rat) + 1) + 1) * (inv1 n)^5 * (inv1 (n + 1))^5 := by
  rw [s4_eig_inv]
  have hu := inv1_spec n
  have hw := inv1_succ_spec n
  unfold s4Mult
  refine ⟨?_, ?_, ?_⟩ <;> grind

/-- **The reduced sums are the spectrum.** `6·ζ_conf(s)` truncated at `N` shells is exactly
    `S4sum`, `S5sum`, `S6` above, so the three closed forms are statements about the S⁴
    conformal spectrum itself. -/
theorem zetaConf_eq_reduced (N : Nat) :
    6 * zetaConfPartial 4 N = S4sum N ∧ 6 * zetaConfPartial 5 N = S5sum N ∧
    6 * zetaConfPartial 6 N = S6 N := by
  induction N with
  | zero => simp [zetaConfPartial, S4sum, S5sum, S6]
  | succ n ih =>
    obtain ⟨i4, i5, i6⟩ := ih
    obtain ⟨k4, k5, k6⟩ := s4_summand n
    simp only [zetaConfPartial, S4sum, S5sum, S6]
    refine ⟨?_, ?_, ?_⟩ <;> grind

/-- **The proton's correction.** The weight-5 coefficient of `ζ_conf(6)` is `2/6 = 1/3`;
    over `2·rank Q = 10` oriented charge directions it is `1/30`. With `1/cs = 2·Tr Q = 6`
    and `w = rank Q = 5`, `30 = 2·Tr Q·rank Q = (1/cs)·w`, and the shell read is
    `s = 1/cs = w + 1 = 6`. Gravity sums the `Tr Q = 3` sectors: `3/30 = 1/10 = 1/(2·rank Q)`. -/
theorem proton_correction_counts :
    (2 : Rat) / 6 = 1/3 ∧ (1 : Rat) / 3 / 10 = 1/30 ∧
    2 * 3 * 5 = 30 ∧ 6 * 5 = 30 ∧ 6 = 5 + 1 ∧ (3 : Rat) / 30 = 1/10 := by
  refine ⟨?_, ?_, by decide, by decide, by decide, ?_⟩ <;> grind

-- ============================================================================
-- 4. KOIDE AS A TRIAD: SYMMETRY AXIS ⊥ DIFFERENCE PLANE, 45°
-- ============================================================================

section Koide
variable {R : Type} [Lean.Grind.CommRing R]

/-- The three perpendicular components `D_k = 3v_k - S` sum to zero: they live in the plane
    perpendicular to `(1,1,1)`. -/
theorem koide_perp_orthogonality (v₀ v₁ v₂ : R) :
    (3*v₀ - (v₀+v₁+v₂)) + (3*v₁ - (v₀+v₁+v₂)) + (3*v₂ - (v₀+v₁+v₂)) = 0 := by
  grind

/-- Pythagoras on the triad: `9|v|² = 3S² + |D|²` (symmetry part `S²/3`, perpendicular
    part `|D|²/9`, each scaled by 9). -/
theorem koide_pythagorean_split (v₀ v₁ v₂ : R) :
    9 * (v₀*v₀ + v₁*v₁ + v₂*v₂) =
      3 * ((v₀+v₁+v₂)*(v₀+v₁+v₂)) +
      ((3*v₀ - (v₀+v₁+v₂))*(3*v₀ - (v₀+v₁+v₂)) +
       (3*v₁ - (v₀+v₁+v₂))*(3*v₁ - (v₀+v₁+v₂)) +
       (3*v₂ - (v₀+v₁+v₂))*(3*v₂ - (v₀+v₁+v₂))) := by
  grind

/-- **Equal parts ⟺ `Q = 2/3`.** The perpendicular part equals the symmetry part
    (`θ = 45°`) exactly when `3(v₀² + v₁² + v₂²) = 2(v₀ + v₁ + v₂)²`.
    Holds in any commutative ring without additive torsion, so in ℝ. -/
theorem koide_triad_balance_iff [Lean.Grind.NoNatZeroDivisors R] (v₀ v₁ v₂ : R) :
    ((3*v₀ - (v₀+v₁+v₂))*(3*v₀ - (v₀+v₁+v₂)) +
     (3*v₁ - (v₀+v₁+v₂))*(3*v₁ - (v₀+v₁+v₂)) +
     (3*v₂ - (v₀+v₁+v₂))*(3*v₂ - (v₀+v₁+v₂)) = 3 * ((v₀+v₁+v₂)*(v₀+v₁+v₂))) ↔
    (3 * (v₀*v₀ + v₁*v₁ + v₂*v₂) = 2 * ((v₀+v₁+v₂)*(v₀+v₁+v₂))) := by
  constructor <;> intro h <;> grind

/-- **The parts of the triad.** Any `√m_k = M(1 + y_k)` with `Σ y_k = 0` and
    `Σ y_k² = 3` satisfies Koide exactly. `y_k = √2 cos(δ + 2πk/3)` meets both conditions
    for every phase `δ`, so the 45° cone fixes the shape and leaves two free parts:
    the scale `M` and the phase `δ`. -/
theorem koide_triad_parametrization (M y₀ y₁ y₂ : R)
    (h1 : y₀ + y₁ + y₂ = 0) (h2 : y₀*y₀ + y₁*y₁ + y₂*y₂ = 3) :
    3 * ((M*(1+y₀))*(M*(1+y₀)) + (M*(1+y₁))*(M*(1+y₁)) + (M*(1+y₂))*(M*(1+y₂)))
      = 2 * ((M*(1+y₀) + M*(1+y₁) + M*(1+y₂)) * (M*(1+y₀) + M*(1+y₁) + M*(1+y₂))) := by
  grind

end Koide

-- ============================================================================
-- 5. AMPHICHIRAL KNOTS: cs ≡ -cs (mod 1) WITH cs ≢ 0 FORCES cs = 1/2
-- ============================================================================

/-- Write `cs = a/b`. Mirror invariance `cs ≡ -cs (mod 1)` is `b ∣ 2a`, i.e. `2a = k·b`.
    Then either `b ∣ a` (`cs ≡ 0`) or `2a = (odd)·b` (`cs ≡ ½`). -/
theorem amphichiral_cs_quantization (a b k : Int) (heq : 2 * a = k * b) :
    (∃ m : Int, a = m * b) ∨ (∃ m : Int, 2 * a = (2 * m + 1) * b) := by
  by_cases hpar : k % 2 = 0
  · left
    refine ⟨k / 2, ?_⟩
    have hk : k = 2 * (k / 2) := by omega
    rw [hk, Int.mul_assoc] at heq
    omega
  · right
    refine ⟨(k - 1) / 2, ?_⟩
    have hk : k = 2 * ((k - 1) / 2) + 1 := by omega
    rw [hk] at heq
    exact heq

/-- A non-vanishing amphichiral value is a half-integer: `cs ≡ ½ (mod 1)`. -/
theorem amphichiral_nonzero_is_half (a b : Int) (hamph : b ∣ 2 * a) (hne : ¬ b ∣ a) :
    ∃ m : Int, 2 * a = (2 * m + 1) * b := by
  obtain ⟨k, hk⟩ := hamph
  rcases amphichiral_cs_quantization a b k (by rw [hk, Int.mul_comm]) with ⟨m, hm⟩ | h
  · exact absurd ⟨m, by rw [hm, Int.mul_comm]⟩ hne
  · exact h

/-- **The figure-eight sits at ½.** The only amphichiral value strictly between `0` and `1`
    is `½`: if `0 < a < b` and `b ∣ 2a`, then `2a = b`, so `1/cs = b/a = 2`. -/
theorem amphichiral_minimal_lift (a b : Int) (hb : 0 < b) (ha : 0 < a) (hab : a < b)
    (hamph : b ∣ 2 * a) : 2 * a = b := by
  obtain ⟨k, hk⟩ := hamph
  rcases Int.lt_or_le k 1 with h | h
  · have hk0 : k ≤ 0 := by omega
    have : b * k ≤ b * 0 := Int.mul_le_mul_of_nonneg_left hk0 (by omega)
    omega
  · rcases Int.lt_or_le k 2 with h2 | h2
    · have : k = 1 := by omega
      subst this; omega
    · have : b * 2 ≤ b * k := Int.mul_le_mul_of_nonneg_left h2 (by omega)
      omega

-- ============================================================================
-- 6. FUREY'S CARRIER: EVERY COUNT FROM THE RELATIVE CHARGE VECTOR
-- ============================================================================

/-- Furey's relative charges `(0,0,0,⅓,⅓,⅓,1,1)`, written in thirds. -/
def relCharge3 : List Nat := [0, 0, 0, 1, 1, 1, 3, 3]

/-- `|x - y|` on naturals. -/
def absDiff (x y : Nat) : Nat := if x ≤ y then y - x else x - y

/-- `Tr Q = 9/3 = 3`, `rank Q = 5`, `dim V = 8`; of the `8² = 64` ordered pairs
    `|i⟩⟨j|` in `End(V)`, `3² + 3² + 2² = 22` preserve charge and `42` change it;
    `½ Tr|ad_Q| = ½ Σ_{i,j} |q_i - q_j| = 39/3 = 13`, giving `κ_H = 13/8`. -/
theorem carrier_counts :
    relCharge3.sum = 9 ∧
    (relCharge3.filter (· ≠ 0)).length = 5 ∧
    relCharge3.length = 8 ∧
    (relCharge3.map fun x => (relCharge3.filter (· == x)).length).sum = 22 ∧
    relCharge3.length * relCharge3.length - 22 = 42 ∧
    (relCharge3.map fun x => (relCharge3.map fun y => absDiff x y).sum).sum = 2 * 39 ∧
    39 = 3 * 13 := by
  decide

/-- Hypercharge weights `(⅓,⅓,⅓,½,½,1,0,0)` (derived from anomaly cancellation in §10)
    cleared by `6` give the clocks
    `(2,2,2,3,3,6,0,0)`; the colour and weak speeds `2, 3` are coprime (a trefoil) and
    sum to `5 = rank Q`. -/
theorem hypercharge_clocks :
    [6 / 3, 6 / 3, 6 / 3, 6 / 2, 6 / 2, 6 / 1, 0, 0] = [2, 2, 2, 3, 3, 6, 0, 0] ∧
    Nat.gcd 2 3 = 1 ∧ 2 + 3 = 5 := by
  decide

/-- The three carrier numbers, read off the charge vector (not typed in). -/
def TrQ   : Nat := relCharge3.sum / 3
def rankQ : Nat := (relCharge3.filter (· ≠ 0)).length
def dimV  : Nat := relCharge3.length

theorem carrier_values : TrQ = 3 ∧ rankQ = 5 ∧ dimV = 8 := by decide

/-- **The fractions in the three constants**, from the same vector: gravity's `t/d = 3/8`,
    light's running `(t/2)² = 9/4` (the up-quark charge `2/t = 2/3`, inverted and squared),
    Koide's `Q = 2/t = 2/3` and phase `δ = 2/t² = 2/9`, and gravity's `t³/d = 27/8`. -/
theorem rational_coefficients :
    (TrQ : Rat) / dimV = 3/8 ∧ ((TrQ : Rat) / 2)^2 = 9/4 ∧ (2 : Rat) / TrQ = 2/3 ∧
    (2 : Rat) / (TrQ * TrQ) = 2/9 ∧ (TrQ : Rat) * TrQ * TrQ / dimV = 27/8 := by
  obtain ⟨h1, -, h3⟩ := carrier_values
  rw [h1, h3]
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> (push_cast; first | rfl | grind)

/-- The integers used in the three constants and the heavy sector. -/
theorem carrier_integer_identities :
    TrQ * TrQ = 9 ∧                         -- 1/α_bare = 9π⁵/e³
    2 * TrQ = 6 ∧                           -- proton prefactor = 1/cs(T(2,3))
    2 * TrQ * rankQ = 30 ∧                  -- ζ(5)/30
    2 * rankQ = 10 ∧                        -- ζ(5)/10, and -10α³
    dimV * dimV = 64 ∧                      -- 64α² = dim End(V)
    dimV * (dimV + TrQ) = 88 ∧              -- 88α³
    dimV * dimV - (12 - 9) = 61 ∧           -- 61α²: minus the 3 broken generators
    dimV * dimV - 12 = 52 ∧                 -- W: 64 - dim g_SM
    dimV * dimV - rankQ = 59 ∧              -- Z: 64 - rank Q
    (TrQ * TrQ) * (TrQ * TrQ) = 81 ∧        -- Higgs: 9²
    7 * (2 * dimV) = 112 := by              -- top
  decide

/-- Degrees of freedom: three quarks on S³ carry `3·3 = 9` coordinates; centre of mass
    removes `3` and colour neutrality `1`, leaving `w = 5 = rank Q`. The Z adds the
    `3 + 1 = 4` electroweak generators: `w = 9`. -/
theorem dof_exponents :
    3 * 3 - 3 - 1 = 5 ∧ 3 * 3 - 3 - 1 = rankQ ∧ 5 + (3 + 1) = 9 := by
  decide

-- ============================================================================
-- 7. WHERE THE 5 COMES FROM: CLOSING THE TREFOIL GIVES (2, 3, 5)
-- ============================================================================

/-- **The only spherical closure.** For pairwise-coprime `2 ≤ p < q < r` (only `gcd(p,r) = 1`
    is needed), the triangle with angles `π/p, π/q, π/r` lives on a sphere exactly when
    `1/p + 1/q + 1/r > 1`, i.e. `pqr < qr + pr + pq`. The only such triple is `(2, 3, 5)`:
    the icosahedron, and the Poincaré sphere `Σ(2,3,5) = S³/2I`, `|2I| = 120`. -/
theorem spherical_triple_unique (p q r : Nat) (hp : 2 ≤ p) (hpq : p < q) (hqr : q < r)
    (hpr : Nat.Coprime p r) (hpos : p * q * r < q * r + p * r + p * q) :
    p = 2 ∧ q = 3 ∧ r = 5 := by
  have hp2 : p = 2 := by
    by_cases h : p = 2
    · exact h
    · exfalso
      have h3 : 3 ≤ p := by omega
      have a1 : p * r ≤ q * r := Nat.mul_le_mul_right r (by omega)
      have a2 : p * q ≤ q * r := by
        have := Nat.mul_le_mul_right q (show p ≤ r by omega); rw [Nat.mul_comm r q] at this; exact this
      have a3 : 3 * (q * r) ≤ p * (q * r) := Nat.mul_le_mul_right (q * r) h3
      have : p * q * r = p * (q * r) := Nat.mul_assoc p q r
      omega
  subst hp2
  have hq3 : q = 3 := by
    by_cases h : q = 3
    · exact h
    · exfalso
      have h4 : 4 ≤ q := by omega
      have a : 4 * r ≤ q * r := Nat.mul_le_mul_right r h4
      have : 2 * q * r = 2 * (q * r) := Nat.mul_assoc 2 q r
      omega
  subst hq3
  have hr : r < 6 := by omega
  have hr4 : r ≠ 4 := by intro h; subst h; exact absurd hpr (by decide)
  omega

/-- **The trefoil's two unit closures are 5 and 7.** Twisting the trefoil's `(2, 3)` by one
    unit gives the third fibre `r` with `|pq + qr + rp - pqr| = 1`: `r = pq - 1 = 5` (the
    Poincaré sphere; SnapPy: `-1` surgery on `3_1` has `|π₁| = 120`) or `r = pq + 1 = 7`
    (`Σ(2,3,7)`, infinite `π₁`). These are the two π-exponents of the spectrum: the proton's
    `w = 5 = 1/cs - 1` and the heavy sector's `w = 7 = 1/cs + 1`. -/
theorem trefoil_unit_closures (r : Nat) :
    (2 * 3 * r + 1 = 3 * r + 2 * r + 2 * 3 ↔ r = 5) ∧
    (3 * r + 2 * r + 2 * 3 + 1 = 2 * 3 * r ↔ r = 7) := by
  constructor <;> constructor <;> intro h <;> omega

/-- The angle excess of the `(2,3,5)` triangle is `+1/30` (area `π/30`; 120 of them tile the
    sphere), the proton's denominator in `ζ(5)/30`. The `(2,3,7)` closure has defect `-1/42`. -/
theorem curvature_excess :
    (1:Rat)/2 + 1/3 + 1/5 - 1 = 1/30 ∧ (1:Rat)/2 + 1/3 + 1/7 - 1 = -1/42 := by
  constructor <;> grind

/-- Icosahedron: 12 vertices, 30 edges, 20 equilateral faces, 5 faces at every vertex;
    each face splits into 6 `(2,3,5)` triangles, `20 · 6 = 120`. -/
theorem icosahedron_counts :
    (12 : Int) - 30 + 20 = 2 ∧ 20 * 3 = 2 * 30 ∧ 12 * 5 = 20 * 3 ∧ 20 * 6 = 120 ∧ 2 * 3 * 5 = 30 ∧
    2 * 3 - 1 = 5 ∧ 2 * 3 + 1 = 7 := by decide

-- ============================================================================
-- 8. BRIDGES: THE CONSTANTS TALK TO EACH OTHER (π, e, √3 kept symbolic)
-- ============================================================================

section Bridges
variable {R : Type} [Lean.Grind.CommRing R]

/-- **Mass times light is the up quark.** With `v = 1/(9π⁵)`,
    `(6π⁵)·(e³/(9π⁵)) = ⅔ e³`: `3·(m_p·α_bare) = 2e³`, and `⅔ = 2/t` is the up-quark charge. -/
theorem mass_times_alpha (pi e v : R) (hv : v * (9 * pi^5) = 1) :
    3 * ((6 * pi^5) * (e^3 * v)) = 2 * e^3 := by grind

/-- **How the two α expressions differ.** Let `s = √3` and `ρ = π s/(2e) = π sin 60°/e`. Then
    `16πe·ρ⁴ = 9π⁵/e³` and `16π·(π s/2) = 8√3π²`. This holds for any values, so it is a
    rewriting, not a derivation: it shows the operational `8·2π·e` and `9π⁵/e³` differ by `ρ⁴`,
    and `ρ ≠ 1` (`e ≈ 2.71828`, `π sin 60° ≈ 2.72070`). -/
theorem two_alpha_routes (pi e s ρ σ : R) (hs : s * s = 3)
    (hρ : 2 * ρ * e = pi * s) (hσ : 2 * σ = pi * s) :
    16 * pi * e * ρ^4 * e^3 = 9 * pi^5 ∧ 16 * pi * σ = 8 * s * pi^2 := by
  constructor <;> grind

end Bridges

-- ============================================================================
-- 9. THE TREFOIL SHELL: EIGENVALUE 6, FIVE STATES
-- ============================================================================

/-- **`6π⁵` is a shell of the S⁴ spectrum.** The conformal shells have eigenvalue
    `m(m+1) = pq` of the adjacent torus knot `T(m, m+1)`. The `m = 2` shell (the trefoil's)
    has eigenvalue `6 = 1/cs` and exactly `5` states: prefactor and exponent of the proton. -/
theorem trefoil_shell : s4Eig 1 = 6 ∧ s4Mult 1 = 5 := by
  unfold s4Eig s4Mult; constructor <;> (push_cast; first | rfl | grind)

/-- **Only the trefoil's shell holds `p + q` states.** The shell of `T(m, m+1)` has
    `m(m+1)(2m+1)/6` states; this equals the winding sum `2m+1` exactly when `m = 2`. -/
theorem shell_states_eq_winding_sum (m : Nat) (hm : 1 ≤ m) :
    m * (m + 1) * (2 * m + 1) = 6 * (2 * m + 1) ↔ m = 2 := by
  constructor
  · intro h
    have h6 : m * (m + 1) = 6 := Nat.eq_of_mul_eq_mul_right (by omega) h
    by_cases h3 : 3 ≤ m
    · have : 3 * 4 ≤ m * (m + 1) := Nat.mul_le_mul h3 (by omega)
      omega
    · by_cases h1 : m = 1
      · subst h1; omega
      · omega
  · rintro rfl; decide

/-- **Genus one.** The S³ wave `z^q w̄^p` has conformal frequency `p + q + 1`; it equals the
    winding product `pq` (`= 1/cs` for the trefoil) exactly for `(2, 3)`, the only torus knot
    of genus `(p-1)(q-1)/2 = 1`. -/
theorem trefoil_frequency_eq_product (p q : Nat) (hp : 2 ≤ p) (hpq : p < q) :
    p * q = p + q + 1 ↔ p = 2 ∧ q = 3 := by
  constructor
  · intro h
    by_cases h2 : p = 2
    · subst h2; omega
    · have : 3 * q ≤ p * q := Nat.mul_le_mul_right q (by omega)
      omega
  · rintro ⟨rfl, rfl⟩; decide

-- ============================================================================
-- 10. HYPERCHARGES AND THE BROKEN GENERATORS, FROM THE CARRIER
-- ============================================================================

/-- Sizes of the two charged eigenspaces of `Q`: charge `⅓` (written `1`) and charge `1`
    (written `3`). -/
def colourMult : Nat := (relCharge3.filter (· == 1)).length
def weakMult   : Nat := (relCharge3.filter (· == 3)).length

/-- **The trefoil is the shape of the charge.** The charged eigenspaces have sizes `3` and `2`:
    coprime, summing to `rank Q = 5`, multiplying to `2·Tr Q = 6`. `T(2,3)` is the pair of them. -/
theorem charged_eigenspaces :
    colourMult = 3 ∧ weakMult = 2 ∧ colourMult + weakMult = rankQ ∧
    weakMult * colourMult = 2 * TrQ ∧ Nat.gcd weakMult colourMult = 1 := by decide

/-- Gauge dimensions from the eigenspace sizes: `su(3) ⊕ su(2) ⊕ u(1)` has `8 + 3 + 1 = 12`,
    the unbroken `su(3) ⊕ u(1)` has `9`. The broken count `12 - 9 = 3` is `su(2)`, and it equals
    the neutral count `d - r` and `Tr Q`; so `61 = d² - 3` and `52 = d² - 12` are read off the
    vector. The colour algebra has the carrier's own dimension: `3² - 1 = 8 = d`. -/
theorem gauge_counts :
    let c := colourMult; let w := weakMult
    let g := (c*c - 1) + (w*w - 1) + 1; let u := (c*c - 1) + 1
    g = 12 ∧ u = 9 ∧ g - u = w*w - 1 ∧ g - u = dimV - rankQ ∧ g - u = TrQ ∧
    dimV * dimV - (g - u) = 61 ∧ dimV * dimV - g = 52 ∧ c*c - 1 = dimV := by decide

/-- **Hypercharges are forced.** With the one-generation shape `Q(3,2)`, `u(3̄)`, `d(3̄)`,
    `L(2)`, `e(1)` and the positron's unit charge, the four anomaly conditions (colour², weak²,
    gravitational, cubic) leave exactly the Standard Model values. -/
theorem hypercharges_forced (yQ yu yd yL ye : Rat)
    (h3 : 2*yQ + yu + yd = 0) (h2 : 3*yQ + yL = 0)
    (hg : 6*yQ + 3*yu + 3*yd + 2*yL + ye = 0)
    (hc : 6*yQ^3 + 3*yu^3 + 3*yd^3 + 2*yL^3 + ye^3 = 0) (hn : ye = 1) :
    yQ = 1/6 ∧ yL = -1/2 ∧ ((yu = -2/3 ∧ yd = 1/3) ∨ (yu = 1/3 ∧ yd = -2/3)) := by
  have hQ : yQ = 1/6 := by grind
  have hL : yL = -1/2 := by grind
  have hs : yd = -1/3 - yu := by grind
  have key : (yu + 2/3) * (yu - 1/3) = 0 := by subst hQ hL hn hs; grind
  refine ⟨hQ, hL, ?_⟩
  rcases Rat.mul_eq_zero.mp key with h | h
  · left; constructor <;> grind
  · right; constructor <;> grind

/-- **The clocks for any number of colours.** With `N` colours the same conditions give
    `Y_Q = 1/(2N)`, `Y_L = -½` and `2N·Y_d ∈ {N-1, -(N+1)}`. Over one shared cycle `2N` the
    down singlet and the lepton doublet turn `N - 1` and `N` times: the adjacent torus knot
    `T(N-1, N)`, the family of §1. `N = 3` gives the trefoil, and `Y_Q = 1/6 = cs(T(2,3))`. -/
theorem clocks_general (N yQ yu yd yL ye : Rat)
    (h3 : 2*yQ + yu + yd = 0) (h2 : N*yQ + yL = 0)
    (hg : 2*N*yQ + N*yu + N*yd + 2*yL + ye = 0)
    (hc : 2*N*yQ^3 + N*yu^3 + N*yd^3 + 2*yL^3 + ye^3 = 0) (hn : ye = 1) :
    2*N*yQ = 1 ∧ 2*yL = -1 ∧ (2*(N*yu) + 1 - N) * (2*(N*yu) + 1 + N) = 0 := by
  have hQ : 2*N*yQ = 1 := by grind
  have hL : 2*yL = -1 := by grind
  refine ⟨hQ, hL, ?_⟩
  have hd : N*yd = -1 - N*yu := by grind
  have e1 : 16*N^3*yQ^3 = 2 := by
    have : (2*N*yQ)^3 = 1 := by rw [hQ]; grind
    grind
  have e2 : 16*N^2*yL^3 = -2*N^2 := by
    have : (2*yL)^3 = -1 := by rw [hL]; grind
    grind
  have e3 : N^3*yd^3 = (-1 - N*yu)^3 := by
    have : (N*yd)^3 = (-1 - N*yu)^3 := by rw [hd]
    grind
  have E : 8*N^2*(2*N*yQ^3 + N*yu^3 + N*yd^3 + 2*yL^3 + ye^3) = 0 := by rw [hc]; grind
  grind

/-- The forced hypercharges, cleared by the cycle `6 = 1/Y_Q`, are the clocks of §6:
    `6·⅓ = 2`, `6·½ = 3`, `6·1 = 6`. -/
theorem clocks_from_hypercharges :
    (6 : Rat) * (1/3) = 2 ∧ (6 : Rat) * (1/2) = 3 ∧ (6 : Rat) * 1 = 6 ∧ (1 : Rat) / (1/6) = 6 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> (first | rfl | grind)

-- ============================================================================
-- 11. THE LIMIT, WITH AN EXPLICIT BOUND
-- ============================================================================

theorem inv1_bounds (M : Nat) : 0 ≤ inv1 M ∧ inv1 M ≤ 1 := by
  have h := inv1_spec M
  have hM : (0 : Rat) ≤ (M : Rat) := by exact_mod_cast Nat.zero_le M
  have h0 : 0 ≤ inv1 M := by
    unfold inv1; exact Rat.le_of_lt (Rat.inv_pos.mpr (by grind))
  refine ⟨h0, ?_⟩
  have := Rat.mul_nonneg h0 hM
  grind

private theorem tail_le (u : Rat) (h0 : 0 ≤ u) (h1 : u ≤ 1) :
    0 ≤ 5*u^2 + 5*u^3 + 3*u^4 + u^5 ∧ 5*u^2 + 5*u^3 + 3*u^4 + u^5 ≤ 14*u^2 := by
  have p2 := Rat.mul_nonneg h0 h0
  have p3 := Rat.mul_nonneg p2 h0
  have p4 := Rat.mul_nonneg p3 h0
  have p5 := Rat.mul_nonneg p4 h0
  have a := Rat.mul_le_mul_of_nonneg_left h1 p2
  have b := Rat.mul_le_mul_of_nonneg_left h1 p3
  have c := Rat.mul_le_mul_of_nonneg_left h1 p4
  constructor <;> grind

/-- **`ζ_conf(6)` converges, with the error in hand.** After `M` terms,
    `6·ζ_conf(6) = 2·H₅(M) + 10·H₃(M) - 14 + ε` with `0 ≤ ε ≤ 14/(M+1)²`. Since `H_j(M) → ζ(j)`,
    this is the limit `ζ_conf(6) = (ζ(5) + 5ζ(3) - 7)/3` in ε-form. -/
theorem s4_zetaConf6_error (M : Nat) :
    0 ≤ S6 M - (2 * H 5 M + 10 * H 3 M - 14) ∧
    S6 M - (2 * H 5 M + 10 * H 3 M - 14) ≤ 14 * (inv1 M)^2 := by
  rw [s4_zetaConf6_partial]
  obtain ⟨h0, h1⟩ := inv1_bounds M
  have := tail_le (inv1 M) h0 h1
  constructor <;> grind

end ShapeOfReality

#print axioms ShapeOfReality.dim_three_unique_calibration
#print axioms ShapeOfReality.trefoil_unique_integer_inv_cs
#print axioms ShapeOfReality.trefoil_unique_a2_one
#print axioms ShapeOfReality.trefoil_half_turns
#print axioms ShapeOfReality.zetaConf3_partial
#print axioms ShapeOfReality.s4_zetaConf4_partial
#print axioms ShapeOfReality.s4_zetaConf5_partial
#print axioms ShapeOfReality.s4_zetaConf6_partial
#print axioms ShapeOfReality.zetaConf_eq_reduced
#print axioms ShapeOfReality.proton_correction_counts
#print axioms ShapeOfReality.koide_triad_balance_iff
#print axioms ShapeOfReality.koide_triad_parametrization
#print axioms ShapeOfReality.amphichiral_nonzero_is_half
#print axioms ShapeOfReality.amphichiral_minimal_lift
#print axioms ShapeOfReality.carrier_counts
#print axioms ShapeOfReality.hypercharge_clocks
#print axioms ShapeOfReality.carrier_values
#print axioms ShapeOfReality.rational_coefficients
#print axioms ShapeOfReality.carrier_integer_identities
#print axioms ShapeOfReality.dof_exponents
#print axioms ShapeOfReality.spherical_triple_unique
#print axioms ShapeOfReality.trefoil_unit_closures
#print axioms ShapeOfReality.curvature_excess
#print axioms ShapeOfReality.icosahedron_counts
#print axioms ShapeOfReality.mass_times_alpha
#print axioms ShapeOfReality.two_alpha_routes
#print axioms ShapeOfReality.trefoil_shell
#print axioms ShapeOfReality.shell_states_eq_winding_sum
#print axioms ShapeOfReality.trefoil_frequency_eq_product
#print axioms ShapeOfReality.charged_eigenspaces
#print axioms ShapeOfReality.gauge_counts
#print axioms ShapeOfReality.hypercharges_forced
#print axioms ShapeOfReality.clocks_general
#print axioms ShapeOfReality.clocks_from_hypercharges
#print axioms ShapeOfReality.s4_zetaConf6_error
