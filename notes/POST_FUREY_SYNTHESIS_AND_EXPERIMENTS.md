# Post-Furey Synthesis and Physics Experiment Program

> Historical record. The [19 December calculations](THREE_CONSTANTS.md) now solve for the coupling internally, construct the endpoint trace and oriented projection, and compare to CODATA 2022. Earlier inputs and intermediate conclusions are preserved below.

**Working note — 24 July 2026**

This note condenses what changed after reading C. Furey's *Standard Model
Symmetries and the Nested Embeddings of*
\(\mathbb R\subset\mathbb C\subset\mathbb H\subset\mathbb O\). It separates
Furey's established construction from our proposed bridge to *The Shape of
Reality*, records the normalization issue found during review, and defines the
experiments needed to turn the numerical correspondences into physics.

## Plain-language summary

Furey supplied the missing *container*: one eight-complex-dimensional object
in which the Standard Model's charge symmetries can be built from the nested
number systems. Our formulas had independently been returning the counts
\(3,5,8\). Her construction explains where those counts can live:

- eight directions in the full carrier;
- five directions touched by the displayed charged projectors;
- three as the sum of the displayed charge weights in Furey's standard
  convention.

This makes the repeated numbers substantially less arbitrary, but it does not
yet derive a mass or a coupling. Charge is one way of sorting the internal
directions. Mass needs a second compatible operation, and quantum corrections
need an operator whose spectrum actually generates their coefficients.

The immediate scientific result is therefore a much narrower question:

> Can one symmetry-compatible mass/spectral operator on Furey's carrier
> produce the proton correction, the alpha and gravity channel counts, and
> then a particle mass that was not used to construct it?

The proton remains the strongest numerical result. With current 2022 CODATA,

\[
\frac{m_p}{m_e}
=6\pi^5+\frac{\zeta(5)}{30}
=1836.152672970193\ldots
\]

is low by \(4.56\times10^{-7}\), or about \(0.248\) parts per billion. The
updated alpha expression is about \(0.496\) parts per billion from the current
central value. The gravity expression is about \(0.51\) ppm from the current
central value, while the experimental uncertainty in \(G\) is roughly
\(22\) ppm. These agreements are excellent targets. They become predictions
only when the same operator produces the coefficients without reading them
off the measured values.

The most important new warning is equally concrete: electric charge is
unchanged when the charge matrix is shifted by a multiple of the identity.
Any proposed observable built from its raw trace must either survive that
shift or derive an independent convention that fixes the shift. The first
experiment below tests exactly this before more coefficients are added.

## 1. The common object

Furey's construction begins with the nested division-algebra carrier

\[
\mathbb O\oplus\mathbb H\oplus\mathbb C\oplus\mathbb R
\hookrightarrow V,
\qquad
\dim_{\mathbb R}V=16,\quad \dim_{\mathbb C}V=8.
\]

The multiplication algebra acting on this carrier produces the Standard
Model's internal symmetries before and after electroweak symmetry breaking:

\[
\mathfrak g_{\rm SM}
=\mathfrak{su}(3)\oplus\mathfrak{su}(2)\oplus\mathfrak u(1),
\qquad
\mathfrak g_{\rm LE}
=\mathfrak{su}(3)\oplus\mathfrak u(1)_Q.
\]

The post-Higgs electric-charge operator has the simple projector form

\[
Q=\frac13P_{\mathbb O2}+P_{\mathbb H2}+P_{\mathbb C}.
\]

In the standard representative used by Furey, the three projectors have
complex ranks \(3,1,1\). In a basis adapted to the decomposition, the
corresponding weights are

\[
\left(
\frac13,\frac13,\frac13,1,1,0,0,0
\right).
\]

This gives three useful counts:

\[
\dim_{\mathbb C}V=8,\qquad
\operatorname{rank}P_{\rm ch}=5,\qquad
P_{\rm ch}:=P_{\mathbb O2}+P_{\mathbb H2}+P_{\mathbb C},
\]

and, for Furey's standard normalization,

\[
\operatorname{Tr}Q=3,\qquad
\frac{\operatorname{Tr}Q}{\dim_{\mathbb C}V}=\frac38.
\]

The physical meaning of \(Q\) is relational. It decomposes the internal state
space into directions that transform at different rates under electromagnetic
phase rotation. It does not by itself determine a particle's mass or its
spatial charge density.

## 2. The normalization wall

Furey shows that the particle action is unchanged by adding a multiple of the
identity:

\[
[Q+cI,X]=[Q,X].
\]

Equivalently, \(Q+cI\) changes all phases equally and therefore leaves charge
differences unchanged. Her traceless representative is

\[
Q_0=Q-\frac38I.
\]

Consequently, the raw quantities \(\operatorname{Tr}Q\) and
\(\operatorname{rank}Q\) are not invariants of the physical commutator action:
for \(Q_0\), the trace is zero and the ordinary matrix rank is eight.

The post-Furey bridge must therefore be rewritten using data that survive the
allowed shift. Suitable candidates are:

- the nested projectors themselves and their ranks;
- the support projector \(P_{\rm ch}\), whose rank is five;
- eigenvalue differences and multiplicities;
- the centered operator \(Q_0\) and its moments
  \(\operatorname{Tr}(Q_0^n)\);
- the commutator superoperator \(\operatorname{ad}_Q:X\mapsto[Q,X]\);
- dimensions of centralizers, images, kernels, and symmetry-breaking blocks.

Until this rewrite is complete, the tuple \((3,5,8)\) is a natural feature of
Furey's standard representative, not a representation-independent physical
invariant.

## 3. What the bridge currently explains

### 3.1 Proton

The strongest current proton formula remains

\[
\frac{m_p}{m_e}
=6\pi^5+\frac{\zeta(5)}{30}
=1836.152672970193\ldots
\]

against the 2022 CODATA value

\[
\frac{m_p}{m_e}=1836.152673426(32).
\]

The residual is \(-4.5581\times10^{-7}\), or \(-0.248\) parts per
billion. This is about \(75{,}800\) times smaller than the residual of the bare
\(6\pi^5\) term, although it is not inside the quoted experimental
uncertainty.

The current geometric reading is layered:

- \(2\): spin and the first trefoil winding;
- \(3\): color, the quark simplex, and the second trefoil winding;
- \(6=2\cdot3\): spin-color multiplicity and inverse trefoil
  Chern--Simons value;
- \(5\): configuration freedom and fivefold/icosahedral closure;
- \(30=2\cdot3\cdot5\): the thirty icosahedral edges and the sixfold
  prefactor distributed over five fluctuation modes;
- \(\pi^5\): the closure-volume face;
- \(\zeta(5)\): the proposed fluctuation sum over the same five-mode sector.

Furey's construction adds a possible internal-algebra realization:
\(P_{\rm ch}\) selects five complex directions, while the standard charge
weights sum to three. This is an independent echo of the existing \(3,5,8\)
and \(2,3,5\) structure. It is not yet a mass derivation.

### 3.2 The \(S^4\) spectral connection

For the conformal scalar on \(S^4\), the spectral zeta calculation gives the
exact rational value

\[
\zeta_{\mathrm{conf},S^4}(3)=\frac16,
\]

matching the trefoil's proposed inverse mass prefactor. At \(s=6\), its
highest odd-weight contribution is

\[
\frac{\zeta(5)}{3}.
\]

Dividing this term by \(10=2\cdot5\) reproduces
\(\zeta(5)/30\). The open step is to derive that division from a boundary
operator or projector trace. Writing \(10=2\operatorname{rank}P_{\rm ch}\) is
a structural candidate, not yet the result of a determinant or heat-kernel
calculation.

### 3.3 Fine-structure constant

The bare expression

\[
\alpha_{\rm bare}^{-1}=\frac{9\pi^5}{e^3}
\]

can be written in the standard \(Q\) representative as

\[
\alpha_{\rm bare}^{-1}
=(\operatorname{Tr}Q)^2
\frac{\pi^{\operatorname{rank}P_{\rm ch}}}
{e^{\operatorname{Tr}Q}}.
\]

The proposed corrections use the carrier dimensions

\[
64=\dim_{\mathbb C}\operatorname{End}_{\mathbb C}(V),
\qquad
88=8(8+3).
\]

They produce

\[
\alpha^{-1}_{\rm candidate}=137.035999109013\ldots,
\]

about \(0.496\) parts per billion below the current CODATA central value
\(137.035999177(21)\). This is not yet a zero-parameter prediction:
the measured \(\alpha\) is presently inserted inside the correction terms, and
the coefficients \(64\) and \(88\) have not been generated by an explicit
loop operator.

### 3.4 Gravitational hierarchy

The normalized standard charge trace reproduces the recurring ratio

\[
\frac{\operatorname{Tr}Q}{\dim_{\mathbb C}V}=\frac38.
\]

The proposed logarithmic hierarchy is

\[
\ln\frac{m_{\rm Pl}}{m_e}
=
\frac38\alpha_{\rm bare}^{-1}
+\frac{\zeta(5)}{10}
+61\alpha^2
-10\alpha^3.
\]

The counts have candidate multiplication-algebra readings

\[
61=64-(12-9),\qquad -10=-2\operatorname{rank}P_{\rm ch}.
\]

Using current CODATA central values, the result corresponds to a \(G\) value
about \(0.51\) ppm from the central measurement. The experimental uncertainty
of \(G\) is about \(22\) ppm, so this is presently an agreement inside the
error bar, not a measured sub-ppm confirmation. The \(61\) and \(-10\)
coefficients remain to be produced by the gravitational operator.

### 3.5 Heavy sector

The existing integer coefficients factor through Furey's multiplication
algebra:

\[
\begin{aligned}
112&=7\cdot16,\\
52&=64-12,\\
59&=64-5,\\
81&=9^2.
\end{aligned}
\]

The proposed multiplicative correction factors also align with carrier
dimensions:

\[
\kappa_t=\frac23,\qquad
\kappa_W=\frac43,\qquad
\kappa_H=\frac{13}{8},\qquad
\lambda_Z=\frac7{12}.
\]

These are exact algebraic factorizations of coefficients already identified
from the mass spectrum. The missing physics is a mass matrix whose
eigenvalues produce the coefficients before comparison with measured masses.

## 4. What is closed and what remains open

### Established or exactly reproducible

- Furey's nested carrier, multiplication algebras, centralizers, and
  pre-/post-Higgs symmetry construction;
- the projector formulas for \(Y\) and \(Q\);
- the dimensions \(8,64,12,9,15,13\);
- the support rank \(5\) of the displayed post-Higgs projector block;
- the exact \(S^4\) spectral-zeta identities;
- the numerical values and residuals of the proposed formulas;
- the algebraic coefficient factorizations listed above.

### Proposed bridge

- identifying the five charge-supported directions with the five powers of
  \(\pi\) in the proton;
- identifying the charge-weight sum with the proton's threefold/color sector;
- deriving the proton denominator from an oriented support trace;
- interpreting the \(64,88,61,-10\) counts as successive loop channels;
- interpreting heavy-sector rational factors as multiplication-algebra
  corrections.

### Missing physical mechanism

- a canonical mass/Dirac operator \(D\);
- its relation to Furey's symmetry-breaking construction;
- a derived spectral action, determinant, or heat kernel;
- the \(S^4\to S^3\) boundary map selecting the trefoil/proton block;
- a generation/Yukawa mechanism;
- a renormalization scale and scheme;
- out-of-sample masses derived without searching for coefficients.

## 5. Ranked experiment program

Each experiment has a pass/fail condition. A beautiful factorization is not a
pass unless the required object produces it.

### P0 — Structural falsification tests

#### Experiment 1: charge-shift invariance audit

**Question.** Can every claimed observable be expressed invariantly under
\(Q\mapsto Q+cI\)?

**Method.**

1. Construct explicit matrices for \(Q\), \(Q_0\), and
   \(\operatorname{ad}_Q\).
2. Recalculate every candidate using support-projector ranks, centered
   moments, eigenvalue gaps, or commutator spectra.
3. Apply random identity shifts \(cI\) and verify numerical invariance.

**Pass.** Proton, \(\alpha\), and \(G\) counts survive without choosing a
preferred overall phase.

**Fail.** A result changes under an electromagnetically invisible identity
shift and no independent geometric normalization selects one representative.

#### Experiment 2: explicit multiplication-algebra reconstruction

**Question.** Do the claimed dimensions and block counts arise from one
explicit carrier rather than separate arithmetic readings?

**Method.**

1. Choose one concrete \(V\), initially \(\mathbb C\otimes\mathbb O\).
2. Build the left/right multiplication matrices and nested projectors.
3. Compute the pre-Higgs and post-Higgs centralizers.
4. Verify the spectra, kernels, images, and commutator blocks of \(Y\) and
   \(Q\).

**Pass.** One reproducible matrix model returns all advertised dimensions and
physical charge differences.

#### Experiment 3: construct the mass operator

**Question.** What second measurement axis distinguishes states that have the
same electric charge but different masses?

**Required constraints.**

\[
D=D^\dagger,\qquad [D,Q]=0
\]

after electromagnetic symmetry breaking, together with the appropriate
chirality, reality, and pre-Higgs covariance conditions.

**Pass.** The allowed form of \(D\) has a finite set of blocks fixed by the
nested algebra and produces nontrivial mass ratios without inserting measured
masses.

**Fail.** The most general allowed \(D\) contains the ordinary free Yukawa
parameters unchanged.

### P1 — Proton and coupling calculations

#### Experiment 4: projected \(S^4\) heat kernel

**Question.** Does the actual proton block produce \(\zeta(5)/30\)?

**Method.**

1. Define the \(S^4\) conformal operator and its boundary restriction.
2. Insert the canonical charge-support projector and trefoil boundary
   condition.
3. Compute the projected zeta trace or determinant.
4. Read the coefficient of \(\zeta(5)\) before numerical comparison.

**Pass.**

\[
\Delta_p=\frac{\zeta(5)}{30}
\]

with the \(30\) arising from the trace calculation.

#### Experiment 5: proton multipole prediction

**Question.** Does the spun-simplex/icosahedral model predict a new observable?

**Method.** Derive the first non-spherical form-factor contribution. The
icosahedral model predicts silence below spherical-harmonic degree
\(\ell=6\), followed by a specific \(\ell=6\) pattern. Compare the predicted
angular coefficients with lattice-QCD or scattering form-factor data.

**Pass.** A pre-registered coefficient ratio or selection rule agrees with
data not used to construct the model.

#### Experiment 6: self-consistent \(\alpha\)

**Question.** Can the correction be a prediction rather than an evaluation
using measured \(\alpha\)?

**Method.** Replace the measured coupling inside the correction by an unknown
and solve the resulting fixed-point/renormalization equation. Derive the loop
coefficients from the operator trace.

**Pass.** A unique stable solution gives the observed low-energy coupling,
with a declared scale and no measured \(\alpha\) on the right-hand side.

#### Experiment 7: \(G\) as a genuine prediction

**Question.** Does the same operator derive \(61\) and \(-10\)?

**Method.** Compute the gravitational heat-kernel coefficients on the same
carrier, propagate the experimental uncertainties, and output a predicted
value and uncertainty for \(G\).

**Pass.** The coefficients arise before fitting and the prediction is precise
enough to be distinguished by future measurements.

### P2 — Out-of-sample particle tests

#### Experiment 8: neutron first

The neutron is the decisive first new mass: almost the same baryonic carrier
as the proton, but with a different charge/isospin arrangement.

**Pass.** The operator predicts the neutron-proton splitting, including its
sign, without inserting \(\ln(4\pi)\) or the measured splitting.

#### Experiment 9: electroweak block

Construct the \(W,Z,H,\) and top blocks directly from the pre-/post-Higgs
centralizers.

**Pass.** The coefficients \(52,59,81,112\) and their mixing corrections
emerge as eigenvalue multiplicities or determinant coefficients.

#### Experiment 10: generations

Test whether the carrier naturally admits three inequivalent but
charge-identical fermion blocks.

**Pass.** Electron, muon, and tau are distinguished by a derived generation
operator. Electric charge \(Q\) alone cannot do this.

## 6. Immediate implementation order

1. Run the charge-shift invariance audit.
2. Build the explicit finite-dimensional matrix carrier.
3. Classify all admissible \(D\) satisfying the symmetry constraints.
4. Compute the projected proton spectral trace.
5. Use the neutron as the first out-of-sample mass.

This order tests the foundation before extending the numerical inventory. If
the bridge is real, one operator should generate the recurring integers. If it
is not, the shift audit or the mass-operator classification should expose the
failure early.
