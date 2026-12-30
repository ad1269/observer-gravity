"""T23. How accurately can a separate field copy local Ising energies?"""
from math import sqrt
import numpy as np
import sympy as sy

X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])
TOL = 3e-11


def symbolic():
    f, g = sy.symbols("f g", commutative=False)
    c = sy.Matrix([[g, f], [f, -g]])
    assert (c*c).expand() == (f*f + g*g)*sy.eye(2) + sy.Matrix(
        [[0, g*f - f*g], [f*g - g*f, 0]])
    a, b, s, q = sy.symbols("a b s q", real=True)
    err = (1-a)**2 + (1-b)**2
    assert sy.expand(err - (1-2*a*b) - (a+b-1)**2) == 0
    assert sy.expand(err.subs({a: s, b: s}) - 2*(1-s)**2) == 0
    target = 2*(1-s)**2
    assert sy.expand(1-2*s*s+(q-1)**2 - target - (q-2*s)*(q+2*s-2)) == 0
    assert sy.expand((q-2)**2/2 - target - (2*s-q)*(4-2*s-q)/2) == 0


def site(m, i, n):
    return np.kron(np.kron(np.eye(2**i), m), np.eye(2**(n-i-1)))


def terms(n):
    x = [site(X, i, n) for i in range(n)]
    z = [site(Z, i, n) for i in range(n)]
    return x + [u @ v for u, v in zip(z, z[1:])]


def floor2(gamma):
    return 0.5-gamma if gamma <= 0.25 else (1-sqrt(gamma))**2


def path(n):
    ps = terms(n)
    d = 2**n
    ident = np.eye(d)
    # At full noncommutativity omit the flag. The common kernel of
    # P^T on the field minus P on matter is the vectorized commutant.
    residuals = [np.kron(p.T, ident)-np.kron(ident, p) for p in ps]
    eig, vec = np.linalg.eigh(sum(r.T @ r for r in residuals))
    assert np.sum(abs(eig) < TOL) == 2
    code = vec[:, :2]
    for p in ps:
        assert np.linalg.norm(code.T @ np.kron(ident, p) @ code) < TOL
    current = 1j*(ps[0] @ ps[n] - ps[n] @ ps[0])
    assert abs(np.linalg.norm(current, 2)-2) < TOL
    assert np.linalg.norm(code.T @ np.kron(ident, current) @ code) < TOL
    # Negative control: the ground state cannot be a bare exact marginal.
    assert np.linalg.eigvalsh(sum(ps))[0] <= -n + TOL
    # Logical flag basis for the two possible uniform flag strings.
    state = np.kron(np.ones(2), ident.ravel())/sqrt(2*d)
    for gamma in (0., 0.01, 0.16, 0.249, 0.25, 0.36, 0.81, 1.):
        if gamma <= 0.25:
            a = 0.5+sqrt(0.25-gamma)
            b = 1-a
        else:
            a = b = sqrt(gamma)
        # If a bond's flags differ, shut that bond off. Check both
        # endpoint products including all unused flag sectors.
        for u in (0, 1):
            for v in (0, 1):
                bond = [b, a][u] if u == v else 0.
                assert max([a, b][u], [a, b][v])*bond <= gamma + TOL
        fields = [np.kron(np.diag([a,b] if i < n else [b,a]), p.T)
                  for i, p in enumerate(ps)]
        norms = [np.linalg.norm(f@g - g@f, 2) for f in fields for g in fields]
        assert abs(max(norms)-2*gamma) < TOL
        errors = [np.linalg.norm((np.kron(f, ident)-np.kron(np.eye(2*d), p)) @ state)**2
                  for f, p in zip(fields, ps)]
        assert max(abs(e-floor2(gamma)) for e in errors) < TOL
        if n == 4:
            print(f"gamma={gamma:.3f}  max RMS={sqrt(max(errors)):.8f}")
    print(f"n={n}  mirror kernel={code.shape[1]}  current compression zero")


def stress():
    rng = np.random.default_rng(904)
    for _ in range(64):
        def field():
            z = rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3))
            m = z + z.conj().T
            return m / np.linalg.norm(m, 2)
        f, g = field(), field()
        gamma = np.linalg.norm(f@g-g@f, 2)/2
        r = np.kron(f, np.eye(2))-np.kron(np.eye(3), X)
        t = np.kron(g, np.eye(2))-np.kron(np.eye(3), Z)
        # Lowest eigenvalue tests every joint state at once for these fields.
        assert np.linalg.eigvalsh(r@r+t@t)[0] >= 2*floor2(gamma)-TOL


if __name__ == "__main__":
    symbolic()
    for n in (2, 3, 4):
        path(n)
    stress()
    print("Exact identities and 64 complex-field controls passed.")
