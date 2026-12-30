"""T24. Bare one-particle charge, energy-density improvements and a local gauge control."""
import numpy as np
import sympy as sy

TOL = 5e-11


def algebra():
    # Gauge transformation A -> A + grad chi, theta -> theta + chi.
    # D = i k in the continuum or a centered link Fourier difference i d.
    d, m, rho, a = sy.symbols('d m rho a', positive=True)
    # After a phase choice Gauss is d E + P = rho on one real longitudinal mode.
    E = d*rho/(d*d + m*m)
    P = m*m*rho/(d*d + m*m)
    assert sy.simplify(d*E+P-rho) == 0
    assert sy.simplify(E**2+P**2/m**2-rho**2/(d*d+m*m)) == 0
    # Shift only the split of the energy on each hopping bond.
    z, r, t, gap = sy.symbols('z r t gap', real=True)
    p, k = sy.symbols('p k', real=True)
    e = gap-2*t*sy.cos(p)
    vertex = gap-t*(sy.exp(sy.I*p)+sy.exp(-sy.I*(p+k)))*(r+(1-r)*sy.exp(sy.I*k))
    assert sy.simplify(sy.expand_complex(vertex.subs(k, 0))-e) == 0
    slope = sy.diff((e.subs(p, p+k)-e)*vertex, k).subs(k, 0)
    assert sy.simplify(sy.expand_complex(slope)-e*e.diff(p)) == 0
    assert sy.diff((z+a*e)**2/2, p).expand() == ((z+a*e)*a*e.diff(p)).expand()

    print("Static screening kernel and improvement-independent commutator verified.")


def ring(n, r):
    # Each local term allocates r of the forward bond and 1-r of the preceding one.
    # No gauge field basis truncation in this one-particle calculation.
    h, number = [], []
    eye = np.eye(n)
    def edge(i):
        u = np.outer(eye[i % n], eye[(i+1) % n])
        return -(u+u.T)
    for i in range(n):
        number.append(np.outer(eye[i], eye[i]))
        h.append(3*number[-1] + r*edge(i)+(1-r)*edge(i-1))
    H = sum(h)
    assert abs(np.linalg.norm(3*eye-H, 2)-2) < TOL
    j = np.arange(n)
    p, k = np.pi/2, 2*np.pi/n
    def ket(x):
        return np.exp(1j*x*j)/np.sqrt(n)
    for terms, expected in ((number, 0.), (h, 6.)):
        q = sum(terms)
        op = sum(phase*m for phase, m in zip(np.exp(1j*k*j), terms))
        z = ket(p+k).conj() @ (q @ op - op @ q) @ ket(p) / k
        if expected == 0:
            assert abs(z) < TOL
        else:
            form = 3 - (np.exp(1j*p)+np.exp(-1j*(p+k)))*(r+(1-r)*np.exp(1j*k))
            assert abs(z - 2*np.sin(k)/k*form) < TOL
            assert abs(z-expected) < 2*k
    return z


def lattice():
    # Two species have identical gauge transport charge but different energies.
    # A site phase sends psi_x -> exp(i chi_x) psi_x and
    # A_xy -> A_xy + chi_y - chi_x. Include conversion and unequal hoppings.
    n = 12
    H0 = np.array([[4., .5], [.5, 6.]])
    b = np.diag([.75, 1.25])
    def matter(A):
        U = np.roll(np.eye(n), 1, axis=0) @ np.diag(np.exp(1j*A))
        return np.kron(np.eye(n), H0)-np.kron(U+U.conj().T, b)
    chi = np.sin(np.arange(n)*.43)
    A = np.cos(np.arange(n)*.37)
    U = np.diag(np.repeat(np.exp(1j*chi), 2))
    assert np.linalg.norm(matter(A+np.roll(chi, -1)-chi) - U@matter(A)@U.conj().T) < TOL
    E = np.linalg.eigvalsh(matter(np.zeros(n)))
    assert E.min() > 0 and np.ptp(E) > 5
    print("Two converting bands, same unit charge, energies", E[0], E[-1])
    # Nonzero momentum modes of a 3D cubic Maxwell field.
    for n in (8, 32, 128, 512):
        d = 2*np.sin(np.pi*np.array([1., 1., 0.])/n)
        x = d@d
        C = np.array([[0., -d[2], d[1]], [d[2], 0., -d[0]], [-d[1], d[0], 0.]])
        assert np.linalg.norm(C@d) < TOL
        for m in (0., .5):
            K = C.T@C + m*m*np.eye(3)
            assert np.max(abs(np.linalg.eigvalsh(K)-np.array([m*m, x+m*m, x+m*m]))) < TOL
            # Minimize 1/2 ||(E,P/m)||^2 subject to d.E + P = 1.
            row = d if not m else np.append(d, m)
            f = np.linalg.lstsq(row[None, :], np.ones(1), rcond=None)[0]
            assert abs((x+m*m)*(f@f)-1.) < TOL
        print(f"N={n:3d} normalized residues massless=1 screened={x/(x+.25):.8f}")


if __name__ == "__main__":
    algebra()
    for n in (16, 32, 64, 128):
        data = [ring(n, r) for r in (0., .5, 1.)]
        print(f"N={n:3} [H,h(k)]/k matrix elements", np.round(data, 7))
    lattice()
