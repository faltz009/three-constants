# Three constants from one charge operator

**19 December 2026 · Derivations and checks for [the one-page paper](../paper/three-constants.pdf)**

Take eight directions. Pick one neutral direction as a reference. Five directions carry charge, with three units of charge between them. Ask two questions about the maps between directions.

- What do we get if we count **every input and output**? There are 64 maps. Weight each by one plus the mean charge at its two ends and the total is **88**.
- What do we get if we count only **the maps between the reference and the charged directions**? There are ten. The same weighting gives **13**.

The ten maps also give a concrete space over which to average the proton correction. This note connects the algebra, the spectrum and the measured numbers. Run [the checks](../checks/check_three_constants.sh) with `./check_three_constants.sh` from this directory. The script builds in a temporary directory with Lean 4.37.1, replays each module with Lean's kernel and runs the Python checks using only the standard library.

## Where each number comes from

The starting point is the relative charge operator on the eight-dimensional complex space $V$. If $u$ is a unit neutral singlet and $Q_F u=q_0u$, then
$$
Qv=[Q_F,|v\rangle\langle u|]u=(Q_F-q_0I)v.
$$
A common shift of all charges cancels. We keep the neutral reference and the elementary charge unit fixed. [Furey's equations 40–45](https://arxiv.org/pdf/2607.18450#page=8) supply the charge action. [reference_closure.py](../checks/reference_closure.py) works out the reference and the two clocks. The assignment of these counts to physical constants belongs to *The Shape of Reality*.

| Number | Construction | Check |
|---|---|---|
| $t=3$, $r=5$, $d=8$ | Sum, nonzero count and length of $(0,0,0,1/3,1/3,1/3,1,1)$ | [carrier_counts](../lean/ParticleZooTheorems.lean) |
| $2,3,5$ | Two and three turns in the common cycle. The positive unit excess gives $r=2\cdot3-1$. | [calibrated_counts](../lean/ShellCheck.lean) |
| $6$ | Two orientations times $t$. Also the integer reciprocal of the model's trefoil invariant. | [trefoil_unique_integer_inv_cs](../lean/ParticleZooTheorems.lean) |
| $9,9/4$ | Bilinear factor $t^2$ and inverse square of the up-charge projection $2/t$ | [Spectral bridge](https://github.com/faltz009/whitepapers/blob/main/The%20Shape%20of%20Reality/v2-drafts/furey_spectral_bridge.tex) |
| $3/8,27/8$ | Mean relative charge $t/d$ and its product with $t^2$ | [Charge spectra](../checks/furey_bridge_calculations.py) |
| $10,30$ | Two orientations of $r$ directions and $t$ times that count | [per_reference_map](../lean/CarrierOperators.lean) |
| $22,42,64$ | $3^2+3^2+2^2$ maps preserve charge. The other 42 change it. | [carrier_counts](../lean/ParticleZooTheorems.lean) |
| $88$ | Total weight of all 64 maps | [endpoint_trace](../lean/CarrierOperators.lean) |
| $61$ | Remove the $12-9$ broken symmetry directions from 64 | [Explicit generators](../checks/p0_experiments_and_proofs.py) |
| $-10$ | Subtract one contribution per oriented reference map | [Projection and count](../lean/CarrierOperators.lean), sign comparison below |

For a spatial construction of the same eight weights, see [the rotating triangle](TREFOIL_TRIANGLE_AND_CHARGE.md). It uses three perpendicular half-turns in a single frame. Averaging the operators over the five frames preserves the trace and changes the spectrum.

## Why the cubic electromagnetic count is 88

Write $E_{ij}=|i\rangle\langle j|$. For an input of charge $b$ and output of charge $a$, suppose the weight is affine in both charges, stays unchanged when the ends are exchanged, and gives $1+q$ for equal charges $q$. These conditions fix
$$
w(a,b)=1+\frac{a+b}{2}.
$$
Indeed, for $w=A+Ba+Cb$, symmetry gives $B=C$, and the equal-charge tests at zero and one give $A=1$ and $B+C=1$. This is the uniqueness statement in `endpoint_rule`.

The corresponding operator is
$$
K(X)=X+\frac{QX+XQ}{2},\qquad K(E_{ij})=w(q_i,q_j) E_{ij}.
$$
Every charge appears $d$ times as an input and $d$ times as an output. The two half contributions add to one. Hence
$$
\operatorname{Tr}_{\mathrm{End}(V)} K
=d^2+d\operatorname{Tr}Q=64+24=88
=64\left(1+\frac38\right).
$$
Thus the fractional increase from 64 to 88 is the same mean charge that scales the leading gravitational term. The model counts the maps once at second order and uses their endpoint weights at third order. The coefficients were first investigated through residuals. This derivation computes them without inserting a measured coupling.

## The ten maps and the second appearance of 13

Let $P$ project onto the charged space, $U=|u\rangle\langle u|$ onto one neutral singlet. Since $PU=UP=0$, the operation
$$
T(X)=PXU+UXP
$$
satisfies $T^2=T$. Its image $W$ contains one map in each direction for each charged axis. A basis consists of $|i\rangle\langle u|$ and $|u\rangle\langle i|$ for $q_i\ne0$.

Any low-energy generator $g$ commuting with both projections satisfies $T([g,X])=[g,T(X)]$. Every generator annihilating the reference on both sides satisfies $T(g)=0$. Hence the ten maps survive as an identifiable subspace after the three broken directions are removed. The same projection commutes with $K$ because $Q$ commutes with $P$ and $U$.

[CarrierOperators.lean](../lean/CarrierOperators.lean) proves the projection and multiplication identities without assuming commutative multiplication. [Experiment 2](../checks/p0_experiments_and_proofs.py) also builds the matrices over the Gaussian rationals. For **each** of the two singlet basis choices, indices 0 and 7, it verifies
$$
\dim W=\dim(W+[\mathfrak g_{\rm LE},W])=10,\qquad
\dim(W+\mathfrak g_{\rm SM})=22=10+12.
$$
Here dimensions refer to complex spans. Choosing one reference is part of the construction. The two runs check independence of the choice of singlet basis line.

The two orientations of charge $q_i$ weigh $2+q_i$ together. Therefore
$$
\operatorname{Tr}_W K=2r+t=13
=\frac12\sum_{i,j}|q_i-q_j|.
$$
The last equality holds for this spectrum. Among unordered pairs the nonzero differences contribute $9(1/3)+6(1)+6(2/3)=13$. The earlier calculation counted charge differences across the entire carrier. Here 13 comes from weighting just the ten reference maps. The theorem `oriented_gap_identity` checks their equality exactly.

## Five Gaussian factors and three units of accumulation

Use one complex amplitude for each charged direction. The model associates composition with multiplication of the Gaussian coefficient, $A(a+b)=A(a)A(b)$, and uses $A(1)=e$. Then $A(1/3)^3=e$. The three fractional directions together accumulate one unit, and the two unit directions add two more. With the ordinary area measure on each plane,
$$
I(s)=\prod_{q_j>0}\int_{\mathbb C} e^{-e^{s q_j}|z|^2}\,d^2z
=\prod_{q_j>0}\frac{\pi}{e^{s q_j}}
=\pi^r e^{-st}.
$$
The standing-wave assignment is $I(0)=\pi^5$. One propagation step gives $I(1)=\pi^5/e^3$. The continuous interpolation uses a constant fractional growth rate $q_j$. The leading terms are $2tI(0)$ for matter, $B=t^2I(1)$ for electromagnetism and $(t/d)B$ for the log mass hierarchy.

## Isolating the fifth power in the proton correction

For the conformal scalar on the unit four-sphere write $\lambda=m(m+1)$ and $C_s=\tfrac16\sum_{m\ge1}(2m+1)/\lambda^{s-1}$. The adjacent layers give
$$
(m+1)^6-m^6=(2m+1)(1+\lambda)(1+3\lambda).
$$
So the combination $C_6+4C_5+3C_4$ has a direct interpretation as a difference of consecutive sixth powers. With the coefficient of $C_6$ fixed to one, $4$ and $3$ are the unique coefficients cancelling both the third harmonic sum and the constant in these three expansions.

The contribution per reference map after $M$ shells is exactly
$$
\frac{1}{60}\sum_{m=1}^{M}
\frac{(m+1)^6-m^6}{[m(m+1)]^5}
=\frac{1}{30}\sum_{m=1}^{M}\frac1{m^5}
-\frac{M}{60(M+1)^5}.
$$
[ShellCheck.lean](../lean/ShellCheck.lean) proves the finite identities directly from the eigenvalues and multiplicities. [per_reference_map](../lean/CarrierOperators.lean) supplies the ten maps as the denominator. The remainder tends to zero, giving $\Delta_p=\zeta(5)/30$. Summing over the three sectors gives $\Delta_G=\zeta(5)/10$. The physical assignment is the use of this shell combination per oriented map. The angular excess and the fan's mean square give the same fraction under [their own normalizations](TREFOIL_TRIANGLE_AND_CHARGE.md).

## Which solution and which sign?

Write $x=1/\alpha$ and
$$
F(x)=B-\frac{\log(9/4)+64/x^2+88/x^3}{3\pi}.
$$
On $x\ge1$, $F$ increases from $120.90866\ldots$ to a limit below $138$. Every iterate enters $[100,140]$ in one step. On this interval,
$$
0<F'(x)=\frac{128/x^3+264/x^4}{3\pi}\le F'(100)<0.000014.
$$
The contraction theorem gives a unique fixed point in this interval, hence a unique solution for $0<\alpha\le1$. There is also a positive root at $x\approx0.449295$ outside this domain. The derivative bound concerns the full interval. The slope at the physical solution is $5.357\times10^{-6}$.

The model uses $H=\log(m_{\rm Pl}/m_e)=(3/8)B+\zeta(5)/10+61\alpha^2+c\alpha^3$. The projection fixes ten as the magnitude for one contribution per map. Both signs respect the same symmetries. Holding the other terms fixed gives the following comparison.

| $c$ | $H$ | Relative difference in $G$ |
|---:|---:|---:|
| $-10$ | 51.527839740270 | +0.5082 ppm |
| $0$ | 51.527843626209 | −7.2636 ppm |
| $+10$ | 51.527847512148 | −15.0354 ppm |

Subtraction is closest to the central value. The [CODATA 2022](https://physics.nist.gov/cuu/pdf/all.pdf) relative standard uncertainty in $G$ is 22.47 ppm, so all three fall inside it. The calculation uses $G_{\rm model}/G_{\rm ref}-1=\exp(2(H_{\rm ref}-H))-1$.

## Reproducing the comparison

[furey_bridge_calculations.py](../checks/furey_bridge_calculations.py) starts at $B$ and performs four updates. Measurements enter the comparison after solving. The results agree with the one-page paper.

| Quantity | Model | CODATA 2022 comparison |
|---|---:|---:|
| $1/\alpha$ | 137.035999109012 | 137.035999177(21) |
| $m_p/m_e$ | 1836.152672970193 | 1836.152673426(32) |
| $H$ | 51.527839740270 | 51.527839994390 with uncertainty about 0.0000112 |

Two earlier comparisons explain the differing numbers in the discovery notes.

- With 64 fixed, solving the truncated electromagnetic expression backwards for the cubic coefficient gives $88.61\pm0.51$ using [CODATA 2018](https://physics.nist.gov/cuu/pdf/all_2018.pdf) and $86.35\pm0.51$ using [CODATA 2022](https://physics.nist.gov/cuu/pdf/all.pdf). These uncertainties propagate the reported error on $1/\alpha$ alone. The forward trace is 88 in both cases.
- The older hard-coded $H_{\rm ref}=51.52783983692$ gave about $+0.193$ ppm. Computing $H_{\rm ref}=\log(\sqrt{\hbar c/G}/m_e)$ from the 2022 central values gives $+0.508$ ppm. The model equation is unchanged.
