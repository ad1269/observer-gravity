"""T51. Dynamical source, exact full-sector quadratic response on small quotients.
Run python check.py dressed_source. No cutoff on the number of source excitations.
"""
from itertools import combinations
from fractions import Fraction as F
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import cg
import sympy as sy


def contacts(d, mixed):
    r = list(np.eye(d, dtype=int))
    if mixed:
        r += [a+s*b for a, b in combinations(r, 2) for s in (1, -1)]
    g = np.ones(len(r))
    if mixed:
        g[:d] = np.sqrt(.5)
        g[d:] = .5/np.sqrt(d-1)
    r = np.asarray(r)
    np.testing.assert_allclose(r.T@np.diag(g*g)@r, np.eye(d), atol=1e-14)
    return r, g


def symbolic():
    e, s = sy.ones(3, 1), sy.Matrix([5, 3, 1])
    A, B = sy.eye(3)-e*e.T/4, 5*sy.eye(3)-s*s.T/10
    cert = 20*(8*B-19*A-2*sy.eye(3))
    minors = [cert[:j, :j].det() for j in (1, 2, 3)]
    assert minors == [75, 3800, 1299600]
    print("All-direction comparison, positive minors", minors)
    for q in [F(3, 4), F(5, 2)]:
        print("3D first-axis interval:", [float(9*u*q-F(1, 16*u)) for u in (8, 19)])
    # Independent change: split every unoriented link into two orientations
    # with g/sqrt(2). The frozen tensor stays I but both ownership sums vanish.
    for mixed in (False, True):
        r, g = contacts(3, mixed)
        mirror = np.vstack([r, -r])
        weights = np.tile(g*g/2, 2)
        np.testing.assert_allclose(mirror.T@np.diag(weights)@mirror,
                                   np.eye(3), atol=1e-14)
        assert np.all(mirror.sum(0) == 0)
        assert np.array_equal(mirror.T@mirror, (10 if mixed else 2)*np.eye(3))


def sample(d, mixed):
    # Z^d modulo the kernel of x -> v.x mod N. Representatives of
    # 0 and all oriented r_a remain distinct. Theta is a continuous twist.
    n, v = (5, [1, 2]) if d == 2 else (10, [1, 2, 4])
    r, g = contacts(d, mixed)
    offsets = r@v % n
    assert len(set([0, *offsets])) == len(r)+1
    dim = 2**n
    bits = np.arange(dim)
    ident = sp.eye(dim, format="csr")
    def perm(target):
        return sp.csr_matrix((np.ones(dim), (target, bits)), shape=(dim, dim))
    def shift(a):
        a = int(a)
        return perm(((bits << a) | (bits >> (n-a))) % dim)
    # Reference frame of probe cell or link origin. Bit x is a -X defect.
    source = sp.diags([12*int(s).bit_count() for s in bits], dtype=float, format="csr")
    for x in range(n):
        for u in v:
            y = (x+u) % n
            different = ((bits >> x) ^ (bits >> y)) & 1
            source += .25*(ident-perm(bits ^ (different*((1 << x)+(1 << y)))))
    control = .75*ident-.25*perm(bits ^ 1)
    shifts = [shift(k) for k in offsets]
    D = sp.vstack([w*control@(S-ident) for w, S in zip(g, shifts)], format="csr")
    H = sp.bmat([[source, D.T], [D, sp.kron(sp.eye(len(r)), source)]], format="csr")
    assert H.getcol(0).nnz == 0
    p = np.arange(0, H.shape[0], dim)
    q = np.setdiff1d(np.arange(H.shape[0]), p)
    B = H[q, :][:, p[1:]].toarray()
    gram = np.diag(g*g)+np.outer(g, g)
    np.testing.assert_allclose(B.T@B, gram/16, atol=1e-14)
    # Real coefficient of i theta when differentiating the uniform cell column.
    V = np.zeros((H.shape[0], d))
    V[p[1:], :] = .75*g[:, None]*r
    V[p[1:]+1, :] = -.25*g[:, None]*r
    Q = H[q, :][:, q]
    def solve(b):
        x, status = cg(Q, b, rtol=1e-13, atol=1e-14)
        assert status == 0 and np.linalg.norm(Q@x-b) < 2e-12
        return x
    Y, Z = V[p[1:]], V[q]
    R = np.column_stack([solve(b) for b in np.hstack([B, Z]).T])
    RB, RZ = R[:, :len(r)], R[:, len(r):]
    # - V^T H_perp^{-1} V, using the exact complement of all source sectors.
    W = Y-B.T@RZ
    links = -np.linalg.solve(B.T@RB, W)
    rest = RZ-RB@links
    sol = np.zeros_like(V)
    sol[q], sol[p[1:]] = rest, links
    assert np.linalg.norm(H@sol-V) < 2e-9
    tensor = -V.T@sol
    assert np.linalg.norm(tensor-tensor.T) < 1e-8
    s = r.sum(0)
    shape = r.T@r-np.outer(s, s)/(len(r)+1)
    def bound(U):
        return 9*U*shape-np.eye(d)/(16*U)
    assert np.min(np.linalg.eigvalsh(tensor-bound(8))) > 0
    assert np.min(np.linalg.eigvalsh(bound(19)-tensor)) > 0
    # Direct eigenvalue control on the small 2D torus.
    if d == 2:
        for h in (1e-5, 5e-6):
            twisted = H.toarray().astype(complex)
            for a, (w, S) in enumerate(zip(g, shifts)):
                block = slice(p[a+1], p[a+1]+dim)
                twisted[block, :dim] += w*np.expm1(1j*h*r[a, 0])*(control@S).toarray()
                twisted[:dim, block] = twisted[block, :dim].conj().T
            eig = np.linalg.eigvalsh(twisted)
            assert abs(eig[len(r)]/h**2-tensor[0, 0]) < .005
    print("d", d, "directions", len(r), "dimension", len(H.indptr)-1,
          "quadratic coefficients", np.round(tensor.diagonal(), 6))
    return tensor


if __name__ == "__main__":
    symbolic()
    for d in (2, 3):
        first, second = (sample(d, mixed) for mixed in (False, True))
        gap = np.linalg.eigvalsh(second-first)[0]
        print("Smallest difference", round(gap, 6))
        if d == 3:
            assert gap > 17.99
