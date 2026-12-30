"""T22. Deformation response on a periodic two-orbital chain, deterministic."""
import numpy as np
import sympy as sy

I = np.eye(2)
X = np.array([[0., 1.], [1., 0.]])
Y = np.array([[0., -1j], [1j, 0.]])
Z = np.diag([1., -1.])


def exact():
    x, y = sy.symbols("x y", positive=True)  # lattice eigenvalue, Euclidean frequency
    R = x/(x + y**2)
    assert sy.limit(sy.limit(R, y, 0), x, 0) == 1
    assert sy.limit(sy.limit(R, x, 0), y, 0) == 0
    for a, b in ((x, y), (y, x)):
        assert sy.limit(sy.limit(x*R, a, 0), b, 0) == 0
    # At each energy argument s test Tr(B) and h_vector dot B_vector
    # for the residual B in Pauli coordinates (M0,Mx,My,Mz,L0,Lx,Ly,Lz).
    om, d = sy.symbols("omega d", nonzero=True)
    def rows(s):
        return [[1, 0, 0, 0, s, 0, 0, 0], [0, om, 0, s*d, 0, s*om, 0, s*s*d]]
    A = sy.Matrix(rows(0) + rows(1) + rows(3))
    # Columns are i[S,h] with S = X,Y,Z.
    G = sy.Matrix([[0,0,0,0,0,0,2*d,0], [0,0,0,2*om,0,-2*d,0,0],
                   [0,0,-2*om,0,0,0,0,0]]).T
    assert A*G == sy.zeros(6, 3) and G.rank() == 3
    assert A.rank() == 5 and A[:4, :].rank() == 4
    # (D^T D)^2 inverse strain energy sum for the two equal source bonds.
    n = sy.symbols("n", positive=True)
    assert sy.simplify((n*n-1)/12 - (n-1)/4 - (n-1)*(n-2)/12) == 0
    print("band test rank 5 of 8, two-point rank 4, rotation rank 3")


def band_coefficients(A, T, M, L, p):
    """Compute energy, group velocity and first-order fractional sensitivities."""
    e, g = 2-2*np.cos(p), 2*np.sin(p)
    E, V = np.linalg.eigh(A+e*T)
    b, t, ell = [V.conj().T @ op @ V for op in (M+e*L, T, L)]
    speed = t.diagonal().real * g
    assert min(speed) > 0 and min(E) > 0
    df = b.diagonal().real/E
    db = ell.diagonal().real.copy()
    if E[0] != E[1]:
        for a in (0, 1):
            r = 1-a
            db[a] += 2*(b[a,r]*t[r,a]).real/(E[a]-E[r])
    else:
        assert np.allclose(M, I) and np.allclose(L, I) and np.allclose(T, I)
    dv = db*g/speed

    def read(z):
        w, U = np.linalg.eigh(A+e*T-z*(M+e*L))
        return np.array([w, g*(U.conj().T @ (T-z*L) @ U).diagonal().real])
    h = 1e-5
    slopes = (read(-h)-read(h))/(2*h*read(0))
    assert np.max(abs(slopes-[df,dv])) < 3e-9
    return df, dv


def source_and_probe(A, T, M, L):
    """Compute both source columns and probe rows at p = pi/3."""
    E, U = np.linalg.eigh(A+2*T)
    s = (U.conj().T @ (M+2*L) @ U).diagonal().real / E
    df, dv = band_coefficients(A, T, M, L, np.pi/3)
    # Independent one-particle matrix check for the localized source and
    # the finite-momentum transfer of the frequency vertex.
    n = 24
    D = np.roll(np.eye(n), -1, axis=0) - np.eye(n)
    def site(z):
        return np.diag((z + np.roll(z, 1))/2)
    def op(z, M, L):
        return np.kron(site(z), M) + np.kron(D.T @ np.diag(z) @ D, L)
    loc = np.kron(np.eye(n)[:, :1], U)
    assert np.linalg.norm(loc.conj().T @ op(np.ones(n), A, T) @ loc - np.diag(E)) < 1e-11
    j = np.arange(n)
    p, k = np.pi/3, 4*np.pi/n
    plane = lambda q: np.kron(np.exp(1j*q*j[:, None])/np.sqrt(n), I)
    V = op(np.exp(1j*k*(j+0.5)), M, L)
    diagonal = (loc.conj().T @ V @ loc).diagonal()/E
    assert np.max(abs(diagonal-s*np.cos(k/2))) < 1e-11
    W = plane(p+k/2).conj().T @ V @ plane(p-k/2)
    assert np.linalg.norm(W-(M*np.cos(k/2) + 2*(np.cos(k/2)-np.cos(p))*L)) < 1e-11
    return np.outer(df, s), np.outer(dv, s)


def bands():
    for name, omega, t in (("exchange", 0., I), ("convert", 0.5, I),
                           ("split", 0.5, np.diag([1.5, 0.5]))):
        A = 3*I+omega*X
        f, v = source_and_probe(A, t, I, I)
        if name == "exchange":
            assert np.ptp(f) < 1e-12 and np.ptp(v) < 1e-12
        else:
            assert np.ptp(f) > 0.01 and np.ptp(v) > 0.01
        print(name, "fractional frequency and speed matrices per strain kernel")
        print(np.round(f, 6), np.round(v, 6))
    for q in (0., 0.5, -0.5):
        M, L = A + 1j*q*(Y@A-A@Y), t + 1j*q*(Y@t-t@Y)
        for p in (0.21, np.pi/3, np.pi/2, 2.9):
            assert np.max(abs(np.array(band_coefficients(A, t, M, L, p))-1)) < 1e-12
        assert np.max(abs(np.array(source_and_probe(A, t, M, L))-1)) < 1e-12
        if q:
            assert abs((M+2*L)[0,0] / (A+2*t)[0,0] - 1) > 0.05


def field():
    print("N    bare acoustic C/2   bending C/2   bending |energy|")
    for n in (8, 16, 32, 64, 128):
        D = np.roll(np.eye(n), -1, axis=0) - np.eye(n)
        G = D.T @ D
        m = np.zeros(n)
        m[[0, -1]] = 0.5
        m -= np.mean(m)  # localized minus uniform, same total particle number
        x = 4*np.sin(np.pi*np.arange(n)/n)**2
        for power in (1, 2):
            for y in (0., 0.125):
                K = np.linalg.matrix_power(G, power) + y*y*np.eye(n)
                sol = np.linalg.solve(K+np.ones((n,n))/n, D.T @ m)
                strain = D @ sol
                R = np.zeros(n)
                R[1:] = x[1:]/(x[1:]**power + y*y)
                assert np.max(abs(np.fft.fft(strain) - R*np.fft.fft(m))) < 2e-7
                if y == 0.:
                    if power == 1:
                        assert np.max(abs(strain-m)) < 1e-12
                    else:
                        cost = 0.5*m@strain
                        assert abs(cost - (n-1)*(n-2)/(24*n)) < 2e-8
        print(f"{n:3d} {x[1]:19.9f} {1.:12.6f} {cost:16.9f}")


if __name__ == "__main__":
    exact()
    bands()
    field()
