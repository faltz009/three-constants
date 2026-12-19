# \(S^4\) Spectral Zeta Proof Notes

This note extracts the reusable proof structure from `s4_zeta_coefficients.py`.

## 1. Definition

For the conformal scalar on \(S^4\),
\[
\zeta_{\mathrm{conf}}(s)
=
\frac16\sum_{m=1}^{\infty}
\frac{2m+1}{[m(m+1)]^{s-1}}.
\]
Write \(n=s-1\):
\[
F_n(m)=\frac{2m+1}{m^n(m+1)^n}.
\]

This note should be read as the harmonic counterpart to the \(S^3\) carrier calculus.  The \(S^3\) side uses carriers, Hamilton products, knots, and projections.  The \(S^4\) side uses modes, degeneracies, spectral traces, and zeta regularization.  The shared value
\[
\zeta_{\mathrm{conf},S^4}(3)=\mathrm{cs}_{S^3}(T(2,3))=\frac16
\]
is therefore a wave/topology bridge rather than a second way of writing the same calculation.

The factors in the summand already carry harmonic meaning.  The denominator
\[
m(m+1)
\]
is angular-momentum/Casimir structure, while the numerator
\[
2m+1
\]
is the size of the \(m\)-th harmonic multiplet and also the adjacent shell difference
\[
(m+1)^2-m^2=2m+1.
\]
At \(s=3\), the spectral trace becomes an adjacent-shell cancellation.

## 2. Partial fractions and Catalan triangle

Around \(m=0\), the partial fraction coefficients are
\[
F_n(m)=\sum_{j=2}^{n}\frac{A_{n,j}}{m^j}
+ \sum_{j=2}^{n}\frac{B_{n,j}}{(m+1)^j},
\]
where symmetry gives
\[
B_{n,j}=(-1)^{j+1} A_{n,j}.
\]
The explicit coefficient is
\[
A_{n,j}
=
(-1)^{n-j}
\frac{j-1}{2n-j-1}
\binom{2n-j-1}{n-j},
\qquad j=2,\ldots,n.
\]
The absolute values form Catalan-triangle rows:
\[
1;\quad
1,1;\quad
2,2,1;\quad
5,5,3,1;\quad
14,14,9,4,1;\quad\ldots
\]

This matters because Catalan numbers count binary composition trees. The spectral correction series produces zeta constants through the same recursive-composition combinatorics that the calculus uses for self-application.

## 3. Why even zeta values cancel

For each \(j\), summing its two terms gives
\[
 A_{n,j}\big[\zeta(j)+(-1)^{j+1}(\zeta(j)-1)\big].
\]
For even \(j\) this reduces to \(A_{n,j}\). For odd \(j\) the result is
\(A_{n,j}(2\zeta(j)-1)\). The sign comes from reflecting \(m\) to
\(-1-m\), which flips the numerator and preserves the denominator.

The first values are
\[
\zeta_{\mathrm{conf}}(3)=\frac16,
\]
\[
\zeta_{\mathrm{conf}}(4)=\frac{\zeta(3)-1}{3},
\]
\[
\zeta_{\mathrm{conf}}(5)=\frac{5-4\zeta(3)}{6},
\]
\[
\zeta_{\mathrm{conf}}(6)=\frac{5\zeta(3)+\zeta(5)-7}{3}.
\]

## 4. Why \(s=3\) is the rational closure point

At \(s=3\), \(n=2\), and
\[
\frac{2m+1}{m^2(m+1)^2}
=
\frac{1}{m^2}-\frac{1}{(m+1)^2}.
\]
The entire infinite sum telescopes to \(1\), so
\[
\zeta_{\mathrm{conf}}(3)=\frac16.
\]

The telescoping should be interpreted as spectral closure.  Neighboring harmonic shells cancel by their boundary difference, and the whole infinite mode tower leaves one rational residue.  That residue is the same value as the trefoil Chern-Simons invariant on the \(S^3\) carrier side, making the proton result the point where a bulk harmonic closure and a boundary topological closure return the same invariant.

For \(n>2\), the coefficient formula at \(j=3\) is nonzero. This proves that an odd zeta term survives in the expansion. Irrationality of the value of an entire linear combination would be a separate result.

The [sixth-difference calculation](THREE_CONSTANTS.md) isolates the fifth power by combining the \(s=4,5,6\) sums. See [ShellCheck.lean](../lean/ShellCheck.lean) for the exact finite identity and [CarrierOperators.lean](../lean/CarrierOperators.lean) for the normalization over the reference maps.

## 5. Proton correction from the nested charge carrier

At \(s=6\),
\[
\zeta_{\mathrm{conf}}(6)
=
\frac{5\zeta(3)+\zeta(5)-7}{3}.
\]
The \(\zeta(5)\) coefficient is \(1/3\), while the proton one-loop correction is
\[
\frac{\zeta(5)}{30}.
\]
Furey's post-Higgs charge operator on the eight-complex-dimensional carrier is
\[
Q=\frac13P_{\mathbb O2}+P_{\mathbb H2}+P_{\mathbb C}.
\]
The projector ranks are \(3,1,1\), so
\[
\tau:=\operatorname{Tr}_{\mathbb C}Q=3,
\qquad
r:=\operatorname{rank}_{\mathbb C}Q=5.
\]
Let \(\Pi_r\) project the spectral expression onto transcendental weight
\(r\), matching the rank-\(r\) support of the charge operator.  The rational
and \(\zeta(3)\) pieces belong to lower-rank subcarriers.  The proton block
therefore selects
\[
\Pi_5\zeta_{\mathrm{conf}}(6)
=\frac{\zeta(5)}{3}
=\frac{\zeta(5)}{\tau}.
\]
The charged support has \(r\) complex directions.  The quaternionic
electroweak split \(M_2(\mathbb C)\rightarrow\mathbb C\oplus\mathbb C\)
supplies the two idempotent orientations.  Normalizing over this oriented
support gives
\[
\frac{1}{2r}
\Pi_5\zeta_{\mathrm{conf}}(6)
=
\frac{\zeta(5)}{2r\tau}
=
\frac{\zeta(5)}{30}.
\]
Thus
\[
30
=
2\,
\operatorname{Tr}Q\,
\operatorname{rank}Q.
\]
The same calculation gives the gravitational spectral correction by
aggregating the \(\tau\) charge-trace sectors:
\[
\tau\frac{\zeta(5)}{30}
=
\frac{\zeta(5)}{2r}
=
\frac{\zeta(5)}{10}.
\]
The earlier factor of three is therefore the trace of the charge operator,
not an independently inserted count of spatial dimensions.

## 6. The sixfold mode

The \(1/6\) result also points to the base-3/hexagonal slicing of the circle.  The geometric calculus paper already distinguishes the right-angle mode
\[
180^\circ/2=90^\circ
\]
from the triangular mode
\[
180^\circ/3=60^\circ.
\]
The \(90^\circ\) mode supports binary distinction, square geometry, and perpendicular computation.  The \(60^\circ\) mode supports sixfold closure:
\[
6\cdot60^\circ=360^\circ.
\]
This is the stable packing mode seen in triangular lattices and hexagonal structures.

The same six appears in three May 22 structures:
\[
R_{S^3}=3(3-1)=6,
\]
\[
\frac{1}{\mathrm{cs}(T(2,3))}=6,
\]
\[
\zeta_{\mathrm{conf},S^4}(3)=\frac16.
\]
The current working interpretation is that \(3\cdot2\) counts the six oriented curvature channels of \(S^3\): three spatial directions, each with two transverse oriented couplings, or equivalently three coordinate planes with two orientations each.  This sixfold curvature count matches the inverse trefoil cost and the reciprocal \(S^4\) spectral residue.

This remains a derivation target.  The closed claim requires showing that the curvature-channel count, the \(60^\circ\) circle slicing, and the trefoil CS denominator are the same object under the relevant projection.
