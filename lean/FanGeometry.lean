import ParticleZooTheorems

/-!
The rotating triangle and three perpendicular half-turns.
All tensor calculations use coordinates, with denominators cleared.
No masses, couplings or charge list enter the geometric definitions.
-/
namespace ShapeOfReality.Fan
section Moments
variable {R : Type} [Lean.Grind.CommRing R]

/-- Three unit spokes in a plane, in coordinates (u,v) and its two
120 degree rotations. First and second moments, multiplied by 2 and 4. -/
theorem three_spokes (u v s : R) (unit : u*u + v*v = 1) (root : s*s = 3) :
    let a := -u-s*v
    let b := s*u-v
    let c := -u+s*v
    let d := -s*u-v
    2*u+a+c = 0 ∧ 2*v+b+d = 0 ∧
    4*u*u+a*a+c*c = 6 ∧ 4*v*v+b*b+d*d = 6 ∧ 4*u*v+a*b+c*d = 0 := by
  dsimp
  grind

/-- For A with diagonal a,b,c and off-diagonal x=xy, y=yz, z=zx,
the sum of (3 nᵀ A n)² over the 20 unit face normals. Eight normals
are cube corners, twelve have cyclic squared coordinates (p,q,0)/3.
The two signs of each cross term occur with the same multiplicity. -/
def normalEnergy (a b c x y z p q : R) : R :=
  2 * ((2*(x+y+z))^2 + (2*(x-y-z))^2 + (2*(-x+y-z))^2 + (2*(-x-y+z))^2) +
  2 * ((p*a+q*b+2*x)^2 + (p*a+q*b-2*x)^2 +
       (p*b+q*c+2*y)^2 + (p*b+q*c-2*y)^2 +
       (p*c+q*a+2*z)^2 + (p*c+q*a-2*z)^2)

/-- On traceless tensors this is exactly 24 times the squared Frobenius norm.
Divide by 9 for unit normals, and by 36 for the planar fan measurements. -/
theorem normal_energy (a b c x y z p q : R)
    (tr : a+b+c = 0) (h : p+q = 3) (k : p*q = 1) :
    normalEnergy a b c x y z p q =
      24*(a^2+b^2+c^2+2*(x^2+y^2+z^2)) := by
  unfold normalEnergy
  grind

/-- Tetrahedral normals and octahedral normals up to sign.
The two independent diagonal coordinates are invisible. -/
theorem cube_directions (a b c x y z : R) (tr : a+b+c = 0) :
    (a+b+c+2*(x+y+z))^2 + (a+b+c+2*(x-y-z))^2 +
    (a+b+c+2*(-x+y-z))^2 + (a+b+c+2*(-x-y+z))^2 =
    16*(x^2+y^2+z^2) := by
  grind
def energy (a b c x y z : R) := a^2+b^2+c^2+2*(x^2+y^2+z^2)

/-- Each centered fan reads -nᵀ A n / 2, so normalEnergy is 36 times
the sum of squared readings. Clearing denominators gives mean = energy/30. -/
theorem mean_square (a b c x y z p q : R)
    (tr : a+b+c = 0) (h : p+q = 3) (k : p*q = 1) :
    30 * normalEnergy a b c x y z p q = 20 * 36 * energy a b c x y z := by
  rw [normal_energy a b c x y z p q tr h k]
  unfold energy
  grind

/-- On an equal-height lift of the three spokes, h is squared height,
r is squared planar radius, and 2h-r is twice the pairwise dot product. -/
theorem perpendicular_lift (h r : R) (unit : h+r = 1) :
    2*h-r = 0 ↔ 3*h = 1 := by grind

/-- For a traceless infinitesimal linear map, vᵀ A v sees exactly
the symmetric combinations of the paired entries. -/
theorem radial_form (a b xy yx yz zy zx xz u v w : R) :
    u*(a*u+xy*v+xz*w)+v*(yx*u+b*v+yz*w)+w*(zx*u+zy*v-(a+b)*w) =
    a*(u*u-w*w)+b*(v*v-w*w)+(xy+yx)*u*v+(yz+zy)*v*w+(zx+xz)*w*u := by
  grind
end Moments

/-- Two independent traceless diagonal entries, three symmetric
pairs and three skew pairs. The third diagonal is minus the first two. -/
inductive Mode where
  | skew (i j : Fin 3)
  | mixed (i j : Fin 3)
  | diagonal (i : Fin 2)

def basis : List Mode :=
  [.skew 0 1, .skew 1 2, .skew 2 0, .mixed 0 1, .mixed 1 2, .mixed 2 0,
   .diagonal 0, .diagonal 1]

-- Half-turn about axis k fixes k and reverses the other two axes.
def sign (k i : Fin 3) : Int := if k = i then 1 else -1

def survives (k : Fin 3) : Mode → Bool
  | .skew _ _ => false  -- vᵀ A v vanishes for skew A
  | .mixed i j => sign k i * sign k j == 1
  | .diagonal i => sign k i.castSucc * sign k i.castSucc == 1

def thirds (m : Mode) : Nat := ([0,1,2].filter (fun k => survives k m)).length

theorem geometric_spectrum : basis.map thirds = relCharge3 := by decide
theorem fixed_ranks : [0,1,2].map (fun k => (basis.filter (survives k)).length) =
    [3,3,3] := by decide

/-- For n ≥ 2 the fixed part has (n-1) diagonal and choose(n-1,2)
mixed components. Twice its size is n(n-1). -/
theorem trace_equals_dimension (n : Nat) (hn : 2 ≤ n) :
    n * (n - 1) = 2*n ↔ n = 3 := by
  constructor
  · intro h
    rw [Nat.mul_comm 2 n] at h
    have := Nat.eq_of_mul_eq_mul_left (by omega : 0 < n) h
    omega
  · intro h
    subst n
    decide

end ShapeOfReality.Fan
#print axioms ShapeOfReality.Fan.three_spokes
#print axioms ShapeOfReality.Fan.normal_energy
#print axioms ShapeOfReality.Fan.cube_directions
#print axioms ShapeOfReality.Fan.geometric_spectrum
#print axioms ShapeOfReality.Fan.fixed_ranks
#print axioms ShapeOfReality.Fan.trace_equals_dimension
#print axioms ShapeOfReality.Fan.mean_square
#print axioms ShapeOfReality.Fan.perpendicular_lift
#print axioms ShapeOfReality.Fan.radial_form
