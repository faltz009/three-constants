# What survives when the blades disappear?

Take a picture of a spinning fan. With a short exposure you see the blades. With a long exposure you see a circle. Now stretch that circle sideways. **Could you tell that it had been stretched even if you could no longer see a single blade?**

Here is a way to make that question precise for the trefoil in [The Shape of Reality](../README.md). Put the fan in the plane of each triangular face of a regular solid. For each face keep just one number, the mean fractional change in the length of its blades. Can you reconstruct every small change of shape of the sphere that preserves volume?

| Triangular tiling | Faces | Faces at a corner | Independent changes detected |
|---|---:|---:|---:|
| Tetrahedron | 4 | 3 | 3 of 5 |
| Octahedron | 8 | 4 | 3 of 5 |
| Icosahedron | 20 | 5 | **5 of 5** |

The extra requirement is **no invisible change of shape**. Among the three regular triangular tilings it selects the icosahedron. And the mean square reading over its twenty faces is exactly **1/30** for every unit traceless symmetric deformation, in the normalization below.

The second result concerns the [three constants](../paper/three-constants.pdf). Lift the three blades into three perpendicular directions. Measure which changes of shape survive a half-turn about each direction. This gives the eight relative weights used in the paper, including their multiplicities. There is a precise way to lose this agreement by averaging too early.

## 1. Where is the triangle on the trefoil?

The balanced curve in [the charge calculation](../checks/reference_closure.py) is
$$
T(s)=\frac1{\sqrt2}(e^{2is},e^{3is})\in S^3.
$$
Freeze the second clock. During one trip around the knot the second clock shows that same reading three times, at $s,s+2\pi/3,s+4\pi/3$. The first clock advances by $4\pi/3$ between readings. Those three positions are the corners of an equilateral triangle. The three tips can be three samples of **one** path.

The Hopf map $h(z,w)=(2z\bar w,|z|^2-|w|^2)$ gives $h(T(s))=(e^{-is},0)$. The three tips travel around the equator. Write their planar coordinates as $w_k=e^{-i(s+2\pi k/3)}$. Averaging $w_k$ or $w_k^2$ over the three tips gives zero. Averaging $w_k^3$ gives $e^{-3is}$. So the third moment remembers where the blades are. A uniform exposure over one blade interval erases it. The second moment of the real coordinates remains the same at **every** shutter speed.

### How to put one triangle in each place

A single lap draws a circle. To cover a sphere we must also change the direction the fan faces. For a regular solid centred at the origin, project its triangular faces radially onto the unit sphere. Each interior point belongs to one patch. Neighbours share boundaries. The patches tile the sphere of directions $S^2$, distinct from the $S^3$ containing the knot.

For a face with unit normal $n$, take the unit spokes $u_k$ in its plane, aligned with the corners from its centre. The actual corners on the unit sphere are
$$
v_k=c n+\sqrt{1-c^2}\,u_k,\qquad v_i\cdot v_j=(3c^2-1)/2\quad(i\ne j).
$$
Here $c$ is the distance from the sphere's centre to the face plane. The unit fan is obtained by subtracting the face centre and dividing by the face radius. At the aligned instant the tips mark the corners. During the exposure we measure the spinning fan in that plane. The triangles tile at the aligned instants.

For the icosahedron adjacent vertices have dot product $1/\sqrt5$, hence $c^2=(1+2/\sqrt5)/3$. The balanced Hopf image has $c=0$. The placement above explicitly supplies the offset and reorientation. Changing the torus radii in the original curve would also change its accumulated fibre phase.

For a regular, edge-to-edge spherical tiling by congruent equilateral triangles, at least three faces meet at a vertex. Each interior angle exceeds $\pi/3$, so fewer than six meet. This gives the three rows in the table. The next calculation explains the selection.

## 2. What can the blurred image measure?

Let $v\mapsto v+\epsilon A v$ be a small linear deformation. Volume stays fixed to first order when $\mathrm{tr}\,A=0$. The first-order change in squared length is $2\epsilon v^T A v$. The skew part of $A$ contributes zero since it moves each vector perpendicularly to itself. Write $S=(A+A^T)/2$. It has six entries subject to one trace constraint.

Use as the reading $m_n$ the average fractional change in **length** per unit $\epsilon$ of the three unit spokes. Equivalently it is half the derivative of the mean squared radius. This fixes the factor of two.
$$
\frac13\sum_k u_k u_k^T=\frac{I-nn^T}{2},\qquad
m_n=\frac13\sum_k u_k^T S u_k=-\frac12 n^T S n.
$$
The first identity follows by rotating a unit vector through $0,120,240$ degrees and adding its three outer products. The right side has no blade angle. The same reading comes from a uniformly lit ring.

Try $S=\mathrm{diag}(1,-1,0)$. One axis lengthens as the other shortens. Every tetrahedral and octahedral face normal has $n_x^2=n_y^2=n_z^2=1/3$ in suitable coordinates. **Every reading is zero.** Both traceless diagonal changes disappear. The remaining three mixed entries are recovered from the four sign patterns, as the sum of squares in `cube_directions` shows.

The icosahedron adds twelve normals with unequal squared coordinates. For this particular stretch the eight old readings still vanish and the other twelve detect it. For every real traceless symmetric $S$ the exact result is
$$
\boxed{\frac1{20}\sum_{f=1}^{20}m_{n_f}^2=\frac{\mathrm{tr}(S^2)}{30}.}
$$

### Proof and reconstruction

Write $a,b,c$ for the diagonal with $a+b+c=0$, and $x,y,z$ for entries $xy,yz,zx$. Let $\phi=(1+\sqrt5)/2$. The normals multiplied by $\sqrt3$ are the eight $(\pm1,\pm1,\pm1)$ and the twelve cyclic permutations of $(\pm\phi,\pm\phi^{-1},0)$ in a suitable orientation.

The first eight contribute $32(x^2+y^2+z^2)$ to $\sum(3n^T S n)^2$. Set $p=\phi^2$ and $q=\phi^{-2}$. The other twelve contribute
$$
4\big[(pa+qb)^2+(pb+qc)^2+(pc+qa)^2\big]+16(x^2+y^2+z^2).
$$
Using $p+q=3$, $pq=1$ and $a+b+c=0$, the bracket reduces to $6(a^2+b^2+c^2)$. Thus the total is $24\,\mathrm{tr}(S^2)$. Divide by $36$ for the squared readings and by $20$ for the mean.

Set $B_f=-\tfrac12(n_fn_f^T-I/3)$. Then $m_f=\mathrm{tr}(S B_f)$. Applying the identity to a sum of two shapes and subtracting their individual identities gives the inverse
$$
\boxed{S=\tfrac32\sum_f m_f B_f.}
$$
The [exact coordinate check](../checks/fan_geometry.py) constructs the faces from vertices and checks this inverse on all five basis elements. Opposite faces give equal readings. Twenty patches do not mean twenty independent numbers.

### What does the 30 count?

Each $B_f$ has squared length $\mathrm{tr}(B_f^2)=1/6$. The equal sensitivity in five independent directions divides that squared length by five. This gives $1/(6\cdot5)$, with the same two factors as the proton formula. Integrating over **all** directions gives exactly the same coefficient. The fourth moments of the twenty normals suffice for this integral, an instance of [spherical design theory](https://neilsloane.com/sphdesigns/index.html).

There is a second calculation. Divide an icosahedral face into six triangles by its centre, edge midpoints and vertices. A small triangle has angles $\pi/2,\pi/3,\pi/5$. Its spherical excess divided by $\pi$ is $1/30$. There are $120$ such pieces. The twenty original triangles are equilateral. The 120 smaller triangles have three different angles.

These equal numbers have different definitions. The sensitivity depends on the observable. Using the full squared-radius derivative would quadruple it. The angular excess is fixed by the tiling. A mass theory still has to explain why the spectral term $\zeta(5)$ couples to this particular normalized response. The equality alone cannot select a mass correction.

## 3. How can three perpendicular axes come from a flat fan?

Look straight down a body diagonal of a cube. The three coordinate axes project to three equally long spokes separated by $120$ degrees. Reverse this operation. Give all three unit directions the same height above the fan plane. Their mutual dot product is $(3c^2-1)/2$, so perpendicularity forces
$$
e_k=\sqrt{2/3}\,u_k+n/\sqrt3 .
$$
This step builds the **measuring axes**. Its height $1/\sqrt3$ differs from the height of the icosahedron's vertices. The axes may rotate with the instantaneous fan.

### A half-turn test with no charges as inputs

Choose one such frame. A half-turn about $z$ takes $(x,y,z)$ to $(-x,-y,z)$. The term $xy$ survives while $yz$ and $zx$ reverse sign. Compare the original pattern with the turned one by averaging the two. Terms that reverse sign cancel.

| Part of the deformation | Number of components | What a radial measurement keeps | Weight |
|---|---:|---|---:|
| Infinitesimal rotations | 3 | Nothing | 0 |
| $xy,yz,zx$ | 3 | One of three tests | $1/3$ |
| $x^2-y^2,y^2-z^2$ | 2 | All three tests | 1 |

The operator implementing this rule on traceless matrices is
$$
Q_{\rm geom}(A)=\frac13\sum_{k=1}^3\frac{S+R_k S R_k^T}{2},
\qquad R_k=2e_ke_k^T-I.
$$
Each term projects onto a three-dimensional space. Trace counts the mean dimension preserved, so $\mathrm{Tr}\,Q_{\rm geom}=3$. The union of the visible components spans five dimensions. On complexifying we get the same eigenvalues with the same multiplicities as the [relative charge operator](../checks/reference_closure.py) constructed from [Furey's equations 40–45](https://arxiv.org/pdf/2607.18450#page=8). Furey's paper supplies the comparison. The fan model and the half-turn test are proposed here. Spectral agreement establishes equivalence of these two Hermitian operators up to a basis change. It leaves the particle assignments and their joint transformation laws to be explained.

There is a useful dimensional check. In $d$ dimensions use a sign change of all axes but one. For even $d$ this is a reflection composed with a rotation. The invariant shape components consist of $d-1$ independent diagonal terms and $\binom{d-1}{2}$ mixed terms. The total $d(d-1)/2$ equals the spatial dimension only at $d=3$ for $d\ge2$. The coincidence of the two threes has a reason **within this test**.

## 4. Does the model have to remember a frame?

Yes, to resolve the individual weights. The answer changes with the order of two operations.

First choose one of the icosahedron's fifteen axes through opposite edge midpoints. Its two perpendicular partners among those axes complete a unique triple. There are five such triples in total. The [exact check](../checks/fan_geometry.py) verifies this directly and tests every rotation against the vertices. See also the [icosahedral symmetry counts](https://courses.physics.ucsd.edu/2021/Winter/physics211b/LECTURES/CONDMAT.pdf#page=108). For example, with vertices cyclically arranged as $(0,\pm1,\pm\phi)$, one triple consists of the coordinate axes. The face with vertices cyclically arranged as $(0,1,\phi)$ has normal $(1,1,1)/\sqrt3$. The three projected coordinate axes are a phase of the fan in this plane.

If the half-turn test happens in a single frame, all five possible choices give the same spectrum. The response for $xy$ is $1/3$ when that frame defines $x,y,z$. If the five operators are averaged before the measurement, direct summation gives $\bar Q=3I/5$ on all five shape components. Every component now responds equally. The average over frames mixes spatial orientations. Blurring the three tips within one fixed plane in section 2 is a different operation.

| Quantity | One frame | Average operator over five frames |
|---|---:|---:|
| Rank | 5 | 5 |
| Trace | 3 | 3 |
| Trace of the square | $7/3$ | $9/5$ |
| Maps preserving the weights, in the eight-dimensional space | $3^2+3^2+2^2=22$ | $3^2+5^2=34$ |

This gives a concrete question for the particle model. **What physical interaction retains the frame long enough to distinguish $1/3$ from $1$?** The leading Gaussian cannot decide it. A quantity sensitive to two successive measurements can.

## 5. Why does the exponential have a three?

Give each visible component a complex amplitude $z_j$. Choose the ordinary area measure on each complex plane. Suppose the coefficient $w_j$ of $|z_j|^2$ accumulates at a constant fractional rate equal to its weight $q_j$. Then
$$
w_j(0)=1,\quad w'_j=q_j w_j,\quad w_j(s)=e^{s q_j}.
$$
This is the model's accumulation rule. Polar coordinates give
$$
\int_\mathbb C e^{-w|z|^2}\,d^2z
=2\pi\int_0^\infty e^{-w r^2}r\,dr=\frac{\pi}{w}.
$$
Over the five visible modes the result is
$$
I(s)=\frac{\pi^5}{\det(e^{sQ}|_{\mathrm{im}\,Q})}=\pi^5e^{-3s}.
$$
At zero steps, $I(0)=\pi^5$. After one step, $I(1)=\pi^5/e^3$. A continuous check is $-d\log I/ds=3$ throughout. The paper assigns zero steps to matter and one to the interactions. This assignment, the normalization of the amplitudes, and the physical choice of rate need a dynamics. Changing the step to $s$ changes the answer by $e^{-3(s-1)}$ relative to the one-step formula.

## 6. What the trefoil contributes

The trefoil gives the three samples and their phases. The second-moment calculation works for any centered equilateral fan. A blurred photograph alone cannot identify the knot.

There is also a separate topological route to five. A spherical triangle with angles $\pi/2,\pi/3,\pi/r$ requires $r<6$. Requiring an integer $r>3$ coprime to $2$ leaves $5$. The hypothesis on common factors is what excludes $4$ in [the earlier Lean proof](../lean/ParticleZooTheorems.lean). For the fan, reconstructing all five shape changes plays the selecting role instead.

The trefoil is already a closed curve. The [surgery calculation](../checks/particle_zoo_snappy_certificates.py) chooses a way to fill its exterior. The two unit choices give third orders $6-1$ and $6+1$. The spherical choice gives the Poincaré homology sphere, with fundamental group of order $120$. For background see [Kirby and Scharlemann on the Poincaré sphere](https://math.berkeley.edu/~kirby/papers/Kirby%20and%20Scharlemann%20-%20Eight%20faces%20of%20the%20Poincar%C3%A9%20homology%203-sphere%20-%20MR0537730.pdf). The choice of surgery, the orientation scan and the accumulation rule are separate inputs. Identifying them physically would require more than matching integers.

## Reproduce the checks

From this directory with Lean 4.37.1 and Python 3 on the path, run the following commands. The temporary directory keeps the working tree free of compiled objects.

```sh
python3 fan_geometry.py
build=$(mktemp -d)
cp ParticleZooTheorems.lean FanGeometry.lean "$build/"
(
  cd "$build" || exit 1
  export LEAN_PATH=.
  lean -o ParticleZooTheorems.olean ParticleZooTheorems.lean &&
  lean -o FanGeometry.olean FanGeometry.lean &&
  leanchecker -v ParticleZooTheorems &&
  leanchecker -v FanGeometry
)
```

[FanGeometry.lean](../lean/FanGeometry.lean) checks the spoke moments, the equal-height lift, the radial form, the normal sums and their normalization, the perpendicular sign tests against the earlier charge list, the three fixed ranks and the dimension arithmetic. [fan_geometry.py](../checks/fan_geometry.py) constructs the actual regular solids over the exact ring $\mathbb Z[\phi]$ and checks the reconstruction and the average over the fifteen axes. The geometric interpretation, Gaussian integral and physical proposals are written arguments.
