"""Exact checks of the face scans and the half-turn averages. Python 3, no packages.
Run with python3 fan_geometry.py. All coordinates use Z[phi], phi^2=phi+1.
The geometry, including every face, edge axis and frame, comes from vertices.
"""
from dataclasses import dataclass
from itertools import combinations, product
from collections import Counter


@dataclass(frozen=True)
class Golden:
    a: int
    b: int = 0

    def __add__(self, other):
        if isinstance(other, int):
            other = Golden(other)
        return Golden(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Golden(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if isinstance(other, int):
            other = Golden(other)
        a, b, c, d = self.a, self.b, other.a, other.b
        return Golden(a*c+b*d, a*d+b*c+b*d)

    __rmul__ = __mul__


phi = Golden(0, 1)
zero = Golden(0)
signs = (-1, 1)
ij = list(product(range(3), repeat=2))


def cyclic(v):
    return [v[k:] + v[:k] for k in range(3)]


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def plus(*vectors):
    return tuple(map(sum, zip(*vectors)))


def times(c, v):
    return tuple(c*x for x in v)


def outer(v):
    return tuple(v[i]*v[j] for i, j in ij)


def mul(m, n):
    return tuple(sum(m[3*i+k]*n[3*k+j] for k in range(3)) for i, j in ij)


identity = tuple(int(i == j) for i, j in ij)
diagonal = [(1,0,0, 0,-1,0, 0,0,0), (0,0,0, 0,1,0, 0,0,-1)]
mixed = [tuple(int({i,j} == pair) for i,j in ij) for pair in ({0,1},{1,2},{2,0})]
basis = diagonal + mixed


def check_frames(vertices, edges):
    # Twice the midpoint specifies its line. Every line occurs at opposite edges.
    mids = {plus(vertices[i], vertices[j]) for i,j in edges}
    assert len(mids) == 30 and all(times(-1, v) in mids for v in mids)
    axes = []
    for v in mids:
        if times(-1, v) not in axes:
            axes.append(v)
    frames = [f for f in combinations(axes, 3)
              if all(dot(a,b) == zero for a,b in combinations(f, 2))]
    assert len(frames) == 5 and Counter(sum(frames, ())) == Counter(axes)
    norm = dot(axes[0], axes[0])
    assert all(dot(a, a) == norm for a in axes)
    # H/|a|² rotates by pi. Verify it really permutes all twelve vertices.
    rotations = [plus(times(2, outer(a)), times(-norm, identity)) for a in axes]
    for h in rotations:
        assert {tuple(dot(h[k:k+3], v) for k in (0,3,6)) for v in vertices} == {
            times(norm, v) for v in vertices}
    # Q = (I + average Ad_H)/2 on symmetric traceless tensors.
    # Across all fifteen directions, average Ad_H = I/5.
    for a in basis:
        assert plus(*(mul(mul(h, a), h) for h in rotations)) == times(3*norm*norm, a)
    print('15 edge axes, 5 disjoint perpendicular triples. Mean Q on shape = 3/5 I.')


def check(name, coords, neighbor, valence):
    v = [tuple(x if isinstance(x, Golden) else Golden(x) for x in w) for w in coords]
    edges = {(i,j) for i,j in combinations(range(len(v)), 2) if dot(v[i],v[j]) == neighbor}
    faces = [f for f in combinations(range(len(v)), 3) if set(combinations(f, 2)) <= edges]
    assert Counter(e for f in faces for e in combinations(f, 2)) == Counter({e:2 for e in edges})
    assert Counter(i for f in faces for i in f) == Counter({i:valence for i in range(len(v))})
    assert len(v)-len(edges)+len(faces) == 2
    normals = [plus(*(v[i] for i in f)) for f in faces]
    norm = dot(normals[0], normals[0])
    assert norm != zero and all(dot(n,n) == norm for n in normals)
    # Check the concrete quadratic reconstruction matrix on a basis.
    # With B = -1/2 (n nᵀ - I/3) for *unit* n, blocks below are 6|n|² B.
    blocks = [plus(times(norm, identity), times(-3, outer(n))) for n in normals]
    complete = valence == 5
    for a in basis:
        lhs = plus(*(times(dot(b,a), b) for b in blocks))
        # Normalized eigenvalues are 2/3 for all five icosahedral modes,
        # or F/18 for the three mixed modes and zero on the two diagonal ones.
        coeff = 24 if complete else (0 if a in diagonal else 2*len(faces))
        assert lhs == times(coeff*norm*norm, a)
    print(f'{name}: V,E,F = {len(v)},{len(edges)},{len(faces)}. '
          f'Centered scans recover {5 if complete else 3}/5 modes.')
    if complete:
        check_frames(v, edges)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to enable exact checks')
    check('Tetrahedron', [(a,b,a*b) for a,b in product(signs,repeat=2)], Golden(-1), 3)
    check('Octahedron', [v for s in signs for v in cyclic((s,0,0))], zero, 4)
    check('Icosahedron', [v for a,b in product(signs,repeat=2)
                          for v in cyclic((0,a,b*phi))], phi, 5)
