"""SnapPy numerical checks for the particle-zoo topology table.

Run:  pip install snappy==3.3.2 snappy-manifolds==1.4 sympy==1.14.0   then   python particle_zoo_snappy_certificates.py

Checks, against SnapPy's own link tables:
  1. CS(4_1) = 0 mod 1/2 (cusped CS is defined mod 1/2), approached by closed
     Dehn fillings from both sides; amphichiral, so CS mod 1 is 0 or 1/2.
  2. CS(L6a1) = 1/24 and CS(L9n6) agrees with -1/12 to numerical precision; both links are chiral
     (CS differs from -CS even mod 1/2), 4_1 is amphichiral.
  3. The simplest-shape rule: among positive triangulations through 10
     crossings, the fewest-crossing exterior carrying CS = 1/c (mod 1/2) is
     4_1 for c = 2, L6a1 for c = 24, and L9n6 for c = 12 (L9n8, also 9
     crossings, has an isometric exterior: the same space).
  4. Closing the trefoil by a -1 twist gives the Poincare sphere: |pi1| = 120.
"""
from collections import Counter
from fractions import Fraction
import snappy

def cs(name):
    return float(snappy.Manifold(name).chern_simons())

print("1. Figure-eight 4_1")
print("   CS(4_1) =", round(cs('4_1'), 12))
for f in [(20, 1), (80, 1), (-80, 1), (160, 1)]:
    N = snappy.Manifold('4_1'); N.chern_simons(); N.dehn_fill(f)
    print("   filling", f, "CS =", round(float(N.chern_simons()), 10))

print("2. Numerical CS values")
for name, target in [('L6a1', Fraction(1, 24)), ('L9n6', Fraction(-1, 12))]:
    v = cs(name)
    hp = snappy.Manifold(name).high_precision().chern_simons()
    err = abs(hp*target.denominator - target.numerator)
    print(f"   quad-double: {hp}  (|{target.denominator}*CS - ({target.numerator})| = {float(err):.1e})")
    print(f"   CS({name}) = {v:+.12f}   target {target}   chiral: {abs((2*v) % 0.5) > 1e-8 and abs((2*v) % 0.5 - 0.5) > 1e-8}")

print("3. Simplest shape carrying each 1/CS")
targets = {2: 0.0, 24: 1/24, 12: 1/12}
best = {c: None for c in targets}
counts = Counter()
for k in range(3, 11):
    for M in snappy.HTLinkExteriors(crossings=k):
        status = M.solution_type()
        counts[status] += 1
        if status != 'all tetrahedra positively oriented':
            continue
        # A computational failure here must surface, not discard a candidate.
        x = float(M.chern_simons()) % 0.5
        for c, t in targets.items():
            distance = min(abs((x - sign*t + 0.25) % 0.5 - 0.25) for sign in (1, -1))
            if distance < 1e-8:
                if best[c] is None:
                    best[c] = (k, [])
                if k == best[c][0]:
                    best[c][1].append(M.name())
print("   Table entries:", sum(counts.values()), dict(counts))
print("   Tested positive triangulations only, tolerance 1e-8 modulo 1/2, either orientation.")
for c, (k, names) in best.items():
    names = sorted(set(names))
    same = all(snappy.Manifold(n).is_isometric_to(snappy.Manifold(names[0])) for n in names[1:])
    assert (k, names) == {2:(4,['K4a1']), 24:(6,['L6a1']), 12:(9,['L9n6','L9n8'])}[c] and same
    print(f"   1/CS = {c:2d}: {k} crossings -> {names}  (one space: {same})")
print("   Isometric L9n6 ~ L9n8:", snappy.Manifold('L9n6').is_isometric_to(snappy.Manifold('L9n8')))

print("4. Closing the trefoil: the two unit surgeries")
from sympy.combinatorics.fp_groups import FpGroup
from sympy.combinatorics.free_groups import free_group
M = snappy.Manifold('3_1'); M.dehn_fill((-1, 1))
G = M.fundamental_group(); gens = G.generators()
Fg = free_group(','.join(gens)); fg = Fg[0]; sym = dict(zip(gens, Fg[1:]))
def word(w):
    r = fg.identity
    for ch in w:
        r = r * (sym[ch] if ch.islower() else sym[ch.lower()] ** -1)
    return r
print("   -1 surgery on 3_1: H1 =", M.homology(), " |pi1| =",
      FpGroup(fg, [word(w) for w in G.relators()]).order(), "(Poincare sphere, 2I)")
print("   +1 surgery on 3_1 is Sigma(2,3,7), whose pi1 is infinite (not enumerated)")
