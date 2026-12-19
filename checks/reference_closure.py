#!/usr/bin/env python3
"""Retain the reference in Furey's charge action, then compose its faithful codes.

The input is Furey's displayed block action, not measured masses or couplings.
Source: https://arxiv.org/html/2607.18450v2, equations (3), (4), (40)--(45).

REFERENCE RECONSTRUCTION (valid over a complex Hilbert space)
Let D(X) = [Q, X], r != 0, and lambda_r = <r,Qr>/<r,r>. Then

    A v := D(|v><r|) r / <r,r> = (Q - lambda_r I) v.

Thus (D,r) determines A uniquely. Replacing Q by Q+cI leaves A unchanged.
Changing frame by U sends (D,r,A) to (Ad_U D Ad_U^-1, Ur, UAU^-1).
If r is a neutral eigenvector, Ar=0. The reference is part of the input;
the particle commutator action alone does not select it. Its unit of charge
is also an input. Exact rational orthogonal frame changes are checked below.

For the displayed carrier, A has eigenvalues 1/3 (3 times), 1 (2 times),
and 0 (3 times). Consequently its relative trace and support rank are 3 and 5.
The projectors can be recovered polynomially:

    P_0 = I - 4A + 3A^2,
    P_1/3 = (9/2)(A - A^2),
    P_1 = (3A^2 - A)/2.

SHARED RETURN, on this carrier's connected block action
Write the pre-breaking representation as

    rho(g,h,z) = (z^2 g) + (z^3 h) + (z^6) + I_2

on the 3+2+1+2 complex blocks. Its complete kernel consists of
    (omega^-k I_3, (-1)^k I_2, exp(i*pi*k/3)),  k = 0,...,5.
Indeed the one-dimensional charged block forces z^6=1; the other blocks
then force exactly the stated g and h. The faithful image is therefore
(SU(3) x SU(2) x U(1))/Z6. After breaking, the corresponding kernel is Z3.
These quotient groups have prior physics literature; the code implements
these actions and their reference reconstruction, not a new mass law.

THE FIFTH AND THE CHANGE OF DESCRIPTION
The primitive hypercharge clock has integer block weights (2,3,6,0,0).
Its colour/weak phase path is (exp(2it),exp(3it)), t in [0,2pi]: the
(2,3) torus knot. Their frequency ratio is exactly 3/2. This is a knot in
the torus of representation phases, not a derivation of a spatial proton.
On the balanced Hopf torus it has the explicit lift
    z(t) = (exp(2it),exp(3it))/sqrt(2)
         = exp(5it/2) * (exp(-it/2),exp(it/2))/sqrt(2).
The second factor is horizontal: <h,h'>=0. At t=2pi it is -h(0), while
exp(5it/2)=-1 as well. The whole curve closes because the two mirrors
compose to +1. The Hopf base winds once, while the fibre supplies five
half-turns. This derives the role of the retained sign on this same loop.

The continuous post-breaking action is (zg) + 1 + z^3 + z^3 + I_2.
It embeds in the pre-breaking action by
    (g,z) -> (g, diag(z^-3/2,z^3/2), sqrt(z)).
The two choices of sqrt differ by the third power of the pre-breaking
kernel generator, so the embedding is single-valued in the quotient.
Thus the same action has exactly compatible descriptions before and after
breaking; the finite embedding below checks every product in its alphabet.

The executable instance uses Delta(27) <= SU(3), Q8 <= SU(2), and the 12th
roots of unity. It is a restriction of the continuous construction above.
A monomial matrix is stored by its column permutation and exact phase
exponents: no floating point, matrix rounding, or tolerance is used.

The quotient multiplication is derived from its central kernel, not from an
enumerated multiplication table. The exhaustive checks validate every pair
of the 432 pre-breaking codes, all 54 post-breaking codes, and their embedding.
They establish minimum fixed-length codes for these specified finite actions,
not minimum descriptions of arbitrary programs. No runtime speedup is claimed.

Run: python3 reference_closure.py
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import ceil, lcm, log2, prod


def eye(n):
    return tuple(tuple(F(i == j) for j in range(n)) for i in range(n))


def diag(values):
    return tuple(tuple(F(v) if i == j else F(0) for j in range(len(values)))
                 for i, v in enumerate(values))


def add(a, b):
    return tuple(tuple(x + y for x, y in zip(ar, br)) for ar, br in zip(a, b))


def scale(a, s):
    return tuple(tuple(s * x for x in row) for row in a)


def transpose(a):
    return tuple(zip(*a))


def mul(a, b):
    columns = transpose(b)
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in columns)
                 for row in a)


def mv(a, v):
    return tuple(sum(x * y for x, y in zip(row, v)) for row in a)


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def recover_reference(action, r):
    """Recover the relative generator using only the commutator oracle and r."""
    n = len(r)
    norm2 = sum(x * x for x in r)
    if not norm2:
        raise ValueError("the reference must be nonzero")
    columns = []
    for j in range(n):
        comparison = tuple(tuple(r[k] if i == j else F(0) for k in range(n))
                           for i in range(n))
        columns.append(tuple(x / norm2 for x in mv(action(comparison), r)))
    return transpose(columns)


def commutator_action(q):
    return lambda x: add(mul(q, x), scale(mul(x, q), -1))


# A joint basis for Y and Q: colour triplet, weak doublet, charged singlet,
# octonionic singlet, and the distinguished real/reference line.
Y = diag([F(1, 3)] * 3 + [F(1, 2)] * 2 + [1, 0, 0])
T3 = diag([0, 0, 0, F(-1, 2), F(1, 2), 0, 0, 0])
Q = add(Y, T3)
I8 = eye(8)
REFERENCE = tuple(F(i == 7) for i in range(8))


@dataclass(frozen=True)
class Action:
    """Column j is zeta_12**phase[j] times basis vector permutation[j]."""

    permutation: tuple
    phase: tuple

    def __matmul__(self, other):
        return Action(tuple(self.permutation[k] for k in other.permutation),
                      tuple((other.phase[j] + self.phase[k]) % 12
                            for j, k in enumerate(other.permutation)))


IDENTITY = Action(tuple(range(8)), (0,) * 8)
def integer_weights(generator):
    """Clear this rational diagonal generator's charge denominators."""
    denominator = lcm(*(generator[i][i].denominator for i in range(len(generator))))
    return tuple(int(denominator * generator[i][i]) for i in range(len(generator)))


Y_WEIGHTS = integer_weights(Y)
Q_WEIGHTS = integer_weights(Q)


def pre_action(x):
    c, a, b, u, v, t = x
    p, phases = list(range(8)), [t * w for w in Y_WEIGHTS]
    for j in range(3):
        p[j] = (j + a) % 3
        phases[j] += 4 * (c + b * j)
    if v:
        p[3], p[4] = 4, 3
        phases[3] += 6 - 3 * u
        phases[4] += 3 * u
    else:
        phases[3] += 3 * u
        phases[4] -= 3 * u
    return Action(tuple(p), tuple(x % 12 for x in phases))


def pre_product(x, y):
    """Delta(27)'s ZX=omega*XZ and Q8's ji=i^-1*j give the carries."""
    c, a, b, u, v, t = x
    d, f, g, w, s, r = y
    return ((c + d + b * f) % 3, (a + f) % 3, (b + g) % 3,
            (u + (-1 if v else 1) * w + 2 * v * s) % 4,
            (v + s) % 2, (t + r) % 12)


def pre_canonical(x):
    """Remove powers of the kernel generator (omega^-1, -I, zeta_12^2)."""
    c, a, b, u, v, t = x
    turns, remainder = divmod(t, 2)
    return ((c + turns) % 3, a, b, (u + 2 * turns) % 4, v, remainder)


def post_action(x):
    c, a, b, t = x
    p, phases = list(range(8)), [2 * t * w for w in Q_WEIGHTS]
    for j in range(3):
        p[j] = (j + a) % 3
        phases[j] += 4 * (c + b * j)
    return Action(tuple(p), tuple(x % 12 for x in phases))


def post_product(x, y):
    c, a, b, t = x
    d, f, g, r = y
    return ((c + d + b * f) % 3, (a + f) % 3, (b + g) % 3, (t + r) % 6)


def post_canonical(x):
    c, a, b, t = x
    turns, remainder = divmod(t, 2)
    return ((c + turns) % 3, a, b, remainder)


def embed_post(x):
    """Q=Y+T3: an electromagnetic turn becomes a joint weak/hypercharge turn."""
    c, a, b, t = x
    return pre_canonical((c, a, b, -t % 4, 0, t))


def encode_pre(x):
    c, a, b, u, v, t = pre_canonical(x)
    return (((((c * 3 + a) * 3 + b) * 4 + u) * 2 + v) * 2 + t)


def encode_post(x):
    c, a, b, t = post_canonical(x)
    return (((c * 3 + a) * 3 + b) * 2 + t)


def decode(code, radices):
    if not isinstance(code, int) or not 0 <= code < prod(radices):
        raise ValueError("code outside this action alphabet")
    digits = []
    for radix in reversed(radices):
        code, digit = divmod(code, radix)
        digits.append(digit)
    return tuple(reversed(digits))


def compose_pre(left, right):
    """Execute directly on canonical codes; no frame matrices or search."""
    radices = (3, 3, 3, 4, 2, 2)
    return encode_pre(pre_product(decode(left, radices), decode(right, radices)))


def compose_post(left, right):
    radices = (3, 3, 3, 2)
    return encode_post(post_product(decode(left, radices), decode(right, radices)))


# Coefficients in Q[zeta_12], with zeta_12^4=zeta_12^2-1.
ROOTS = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
         (-1, 0, 1, 0), (0, -1, 0, 1), (-1, 0, 0, 0), (0, -1, 0, 0),
         (0, 0, -1, 0), (0, 0, 0, -1), (1, 0, -1, 0), (0, 1, 0, -1))


def action_trace(a):
    return tuple(sum(ROOTS[a.phase[j]][k] for j in range(8)
                     if a.permutation[j] == j) for k in range(4))


def check_reference():
    recovered = recover_reference(commutator_action(Q), REFERENCE)
    assert recovered == Q and mv(recovered, REFERENCE) == (0,) * 8
    q2 = mul(recovered, recovered)
    projectors = (add(add(I8, scale(recovered, -4)), scale(q2, 3)),
                  scale(add(recovered, scale(q2, -1)), F(9, 2)),
                  scale(add(scale(q2, 3), scale(recovered, -1)), F(1, 2)))
    assert tuple(trace(p) for p in projectors) == (3, 3, 2)
    assert all(mul(p, p) == p for p in projectors)
    assert add(add(*projectors[:2]), projectors[2]) == I8
    assert mul(Q, mul(add(Q, scale(I8, F(-1, 3))), add(Q, scale(I8, -1)))) == scale(I8, 0)
    # Move both the operator and its reference through a dense rational frame.
    u = I8
    for i, j in ((0, 7), (1, 5), (2, 6), (3, 4), (0, 2), (4, 7)):
        turn = [list(row) for row in I8]
        turn[i][i] = turn[j][j] = F(3, 5)
        turn[i][j], turn[j][i] = F(-4, 5), F(4, 5)
        u = mul(tuple(map(tuple, turn)), u)
    assert mul(u, transpose(u)) == I8
    for frame in (I8, u):
        expected = mul(mul(frame, Q), transpose(frame))
        reference = mv(frame, REFERENCE)
        for shift in (F(-7, 3), F(-3, 8), F(0), F(11, 5)):
            description = add(expected, scale(I8, shift))
            assert recover_reference(commutator_action(description), reference) == expected
    assert trace(recovered) == 3 and 8 - trace(projectors[0]) == 5
    assert Y_WEIGHTS == (2, 2, 2, 3, 3, 6, 0, 0)
    traceless = add(Q, scale(I8, F(-3, 8)))
    assert trace(traceless) == 0
    assert sum(traceless[i][i] != 0 for i in range(8)) == 8
    print("Reference reconstructed exactly, including from traceless Q0: raw trace/rank=0/8 -> relative=3/5.")
    print("Checks under changes of zero and rational frame passed.")
    print("Relative trace=3; support rank=5; dimension=8; neutral/third/unit ranks=3/3/2.")
    print(f"Colour/weak clock: {Y_WEIGHTS[0]}:{Y_WEIGHTS[3]}; ratio={F(Y_WEIGHTS[3], Y_WEIGHTS[0])}; phase-torus knot=(2,3).")


def check_protocol():
    raw_pre = tuple(product(range(3), range(3), range(3), range(4), range(2), range(12)))
    raw_post = tuple(product(range(3), range(3), range(3), range(6)))
    pre = tuple(sorted({pre_canonical(x) for x in raw_pre}))
    post = tuple(sorted({post_canonical(x) for x in raw_post}))
    pa, qa = {x: pre_action(x) for x in pre}, {x: post_action(x) for x in post}
    assert len(set(pa.values())) == len(pre) == 432
    assert len(set(qa.values())) == len(post) == 54
    assert set(Counter(pre_canonical(x) for x in raw_pre).values()) == {6}
    assert set(Counter(post_canonical(x) for x in raw_post).values()) == {3}
    assert {encode_pre(x) for x in raw_pre} == set(range(432))
    assert {encode_post(x) for x in raw_post} == set(range(54))
    assert all(decode(encode_pre(x), (3, 3, 3, 4, 2, 2)) == x for x in pre)
    assert all(decode(encode_post(x), (3, 3, 3, 2)) == x for x in post)
    for x in raw_pre:
        assert pre_action(x) == pa[pre_canonical(x)]
    for x in raw_post:
        assert post_action(x) == qa[post_canonical(x)]
    pre_kernel = tuple(x for x in raw_pre if pre_action(x) == IDENTITY)
    post_kernel = tuple(x for x in raw_post if post_action(x) == IDENTITY)
    assert len(pre_kernel) == 6 and len(post_kernel) == 3
    print(f"Before breaking: {len(raw_pre)} descriptions -> {len(pre)} distinct full-frame actions.")
    print(f"After breaking: {len(raw_post)} descriptions -> {len(post)} distinct full-frame actions.")
    print(f"Complete identity codes: {ceil(log2(len(pre)))} and {ceil(log2(len(post)))} bits.")
    pre_traces = {x: action_trace(a) for x, a in pa.items()}
    checked = 0
    for x, ax in pa.items():
        for y, ay in pa.items():
            xy = pre_canonical(pre_product(x, y))
            assert pa[xy] == ax @ ay
            assert compose_pre(encode_pre(x), encode_pre(y)) == encode_pre(xy)
            # The noise theorem's moved residual has exactly zero complex trace.
            yx = pre_canonical(pre_product(y, x))
            assert pre_traces[xy] == pre_traces[yx]
            checked += 1
    for x, ax in qa.items():
        assert pa[embed_post(x)] == ax
        for y, ay in qa.items():
            xy = post_canonical(post_product(x, y))
            assert qa[xy] == ax @ ay
            assert compose_post(encode_post(x), encode_post(y)) == encode_post(xy)
            assert embed_post(xy) == pre_canonical(pre_product(embed_post(x), embed_post(y)))
    # A full electromagnetic turn leaves the colour centre, not identity.
    colour_centre = pre_action((1, 0, 0, 0, 0, 0))
    assert post_action((0, 0, 0, 2)) == colour_centre != IDENTITY
    assert colour_centre @ colour_centre @ colour_centre == IDENTITY
    print(f"All {checked} pre-breaking products preserve the action and moved trace exactly.")
    print("All 2916 post-breaking products and their embedding preserve the same action.")
    print("One electromagnetic turn = colour centre; three close the full frame.")


def check_hopf_return():
    # At t=2*pi*k/12, phases of the half-speed lift are integers modulo 24.
    # Multiplication of phases is addition, so this check is exact.
    for k in range(13):
        fibre, horizontal = 5 * k % 24, (-k % 24, k % 24)
        composed = tuple((fibre + a) % 24 for a in horizontal)
        assert composed == (4 * k % 24, 6 * k % 24)
    assert horizontal == (12, 12) and fibre == 12 and composed == (0, 0)
    print("Hopf return: horizontal lift ends at -1; five fibre half-turns end at -1; together +1.")


if __name__ == "__main__":
    check_reference()
    check_hopf_return()
    check_protocol()
