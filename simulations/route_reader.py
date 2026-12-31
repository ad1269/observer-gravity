"""T48, A51. Two delayed readers, a paid route and the two lag residuals.

Run python check.py route_reader. All checks use exact symbolic arithmetic.
"""
from itertools import product
from sympy import I, Matrix, Rational, diag, eye, simplify, sqrt, symbols, zeros

D = eye(2)
X = Matrix([[0, 1], [1, 0]])
Y = Matrix([[0, -I], [I, 0]])
Z = diag(1, -1)
M = (X+Z)/sqrt(2)  # balanced mixer inside one excitation
P = (D+Z)/2
F = (1, 1)
T = (2, 2)


def comm(A, B):
    return A*B-B*A


def readers():
    # W after factoring out the second arm and a scalar phase.
    a, x, y, z = symbols("a x y z", real=True)
    W = a*D+I*(x*X+y*Y+z*Z)
    assert (W.H*W).expand() == (a*a+x*x+y*y+z*z)*D
    assert M.H*P*M == (D+X)/2
    for axis, val in ((Z, x*x+y*y), (X, y*y+z*z), (Y, x*x+z*z)):
        # ||W^dag E W - E|| = ||[E,W]|| for unitary W.
        gap = comm((D+axis)/2, W)
        assert (gap.H*gap).expand() == val*D
    assert (x*x+y*y)+(y*y+z*z)-(x*x+y*y+z*z) == y*y
    plus = M[:, 0]
    minus = Z*plus
    assert (plus.H*P*plus)[0] == (minus.H*P*minus)[0] == Rational(1, 2)
    assert (plus.H*M.H*P*M*plus)[0] == 1
    assert (minus.H*M.H*P*M*minus)[0] == 0
    print("Occupation blind, balanced mixer perfect. Symbolic three-axis bounds passed.")


def runner():
    # Basis r = route, m = right-site occupation in the one-excitation
    # sector, p = optional compensating parity, o = local occupation record.
    basis = list(product((0, 1), repeat=4))
    n = len(basis)
    gate, copy = zeros(n), zeros(n)
    for k, (r, m, p, o) in enumerate(basis):
        gate[basis.index((r, m ^ r, p ^ r, o)), k] = 1
        copy[basis.index((r, m, p, o ^ m)), k] = 1
    parity = diag(*[(-1)**(m+p) for _, m, p, _ in basis])
    assert gate*gate == copy*copy == eye(n)
    assert comm(gate, parity) == comm(copy, parity) == zeros(n)
    # Runner levels 0..2. For bare level spacing e the paired battery
    # holds 2-h, giving constant bare energy 2e (plus the carrier gap).
    step = zeros(3*n)
    step[n:2*n, :n] = gate
    step[2*n:, n:2*n] = copy
    walk = step+step.H
    H = 2*eye(3*n)-walk  # units of J
    assert walk**3 == 2*walk
    # Spectral projectors of the adjacency; each gives scalar ready weight.
    projs = [walk**2/4+walk/(2*sqrt(2)), eye(3*n)-walk**2/2,
             walk**2/4-walk/(2*sqrt(2))]
    for q, eig, weight in zip(projs, (sqrt(2), 0, -sqrt(2)), (1, 2, 1)):
        assert q*q == q and H*q == ((2-eig)*q).expand()
        assert q[:n, :n] == eye(n)*Rational(weight, 4)
    # At pi/(sqrt(2) J), after removing the scalar phase, the phases
    # on these three projectors are (-1,1,-1).
    evolve = -projs[0]+projs[1]-projs[2]
    assert evolve[2*n:, :n] == -copy*gate
    for r in (0, 1):
        start, end = basis.index((r, 0, 0, 0)), basis.index((r, r, r, r))
        assert evolve[2*n+end, start] == -1
    print("Perfect route and later read at fixed old clocks. Weights (1,2,1)/4.")


def lag(A, B, weighted):
    # Legal height window [0,2]^2. Unit edge labels except the two
    # finishing edges A (chronological ji) and B (ij), and first raises.
    cuts = [(u, v) for u, v in product(range(3), repeat=2) if abs(u-v) <= 1]
    size = 2*len(cuts)

    def sl(h):
        q = 2*cuts.index(h)
        return slice(q, q+2)

    def Q(s):
        out = zeros(size)
        for h in cuts:
            g = (h[0]+(s == 0), h[1]+(s == 1))
            if g not in cuts:
                continue
            U = (A if s == 0 else B) if g == T else D
            if g == F:
                U = X if s == 0 else Z
            assert U.H*U == D
            strength = 1+h[0]+2*h[1]+s if weighted else 1
            out[sl(h), sl(h)] += strength*D
            out[sl(g), sl(g)] += strength*D
            out[sl(g), sl(h)] -= strength*U
            out[sl(h), sl(g)] -= strength*U.H
        # Add cut-preserving terms to both generators. No projection inside.
        if weighted:
            for h in cuts:
                out[sl(h), sl(h)] += (1+h[s])*(D+(X if s else Z))
        return out

    Qi, Qj = Q(0), Q(1)
    a, b = (30, 24) if weighted else (1, 1)
    # a = (1+1+2+1)(1+1+4), b = (1+1+2)(1+2+2+1)
    C = comm(Qi, Qj)
    H = Qi+Qj
    signals = []
    # U_j requires j first (strength 3), U_i requires i first (strength 3).
    for start, first, forced, other, target in (
            ((1, 0), Z, Qj, Qi, 2*b*B-a*A), ((0, 1), X, Qi, Qj, b*B-2*a*A)):
        R = (3 if weighted else 1)*first
        result = comm(C, H)[sl(T), sl(start)]
        assert result == comm(C, forced)[sl(T), sl(start)] == target*R
        assert comm(C, other)[sl(T), sl(start)] == zeros(2)
        signals.append(result*R.inv())
    L, K = signals
    diff = b*B-a*A
    assert (L.H*L+K.H*K-(a*a+b*b)*D-4*diff.H*diff).applyfunc(simplify) == zeros(2)
    return (L.H*L)[0, 0]


if __name__ == "__main__":
    readers()
    runner()
    for A, B in product((D, X, -D, I*Z, M), repeat=2):
        lag(A, B, True)
        lag(A, B, False)
    control = [lag(A, D, False) for A in (D, X, -D)]
    assert control == [1, 5, 9]
    print("50 lag checks. One-lag squared residues for I, SWAP, -I:", control)
