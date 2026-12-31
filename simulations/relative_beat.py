"""T52b. Relative clocks and the nonlinear charge test. Run python check.py relative_beat."""
import numpy as np
from scipy.special import i0e
from scipy.integrate import quad
from record_force import hamiltonian, charge, states, N


def clocks():
    omega, j, b, a = 1., .5, .25, .75
    H = hamiltonian(omega, j).toarray()
    one = 1 << np.arange(N)
    G = np.linalg.inv(H[one][:, one])
    Z = np.array([charge(i).toarray() for i in range(N)])
    defect = np.array([[(q >> i) & 1 for q in states] for i in range(N)])
    x, y, z = 0, 1, 2
    d = b*b/a
    def eig(M):
        v, U = np.linalg.eigh(M)
        return v[0], U[:, 0]

    def compare(k):
        out = []
        for diff in [Z[x], Z[x]-Z[y]]:
            u = eig(H-b*k*diff)[1]
            v = eig(H+b*k*diff)[1]
            out.append((1-abs(u@v))/k**2)
        u = eig(H-b*k*(Z[z]+Z[x]-Z[y]))[0]
        v = eig(H-b*k*(Z[z]-Z[x]+Z[y]))[0]
        return np.array(out+[(u-v)/k**2])

    actual = (4*compare(.01)-compare(.02))/3
    expected = [2*b*b*np.linalg.norm(G[:, x])**2,
                2*b*b*np.linalg.norm(G[:, x]-G[:, y])**2,
                -4*b*b*(G[x, z]-G[y, z])]
    np.testing.assert_allclose(actual, expected, atol=2e-9, rtol=0)
    print("Single and relative visibility loss, relative energy", actual)

    def response(k):
        e, psi = eig(H+k*(d*np.diag(defect[0])-b*Z[0]))
        # Physical source flux versus the same calibrated contact applied everywhere.
        pop = defect@abs(psi)**2
        spin = psi@Z@psi
        # Local spin torque including exchange of spin with every neighbor.
        torque = np.zeros(N)
        for i in range(N):
            for n in ((i+1) % N, (i-1) % N):
                torque[i] += 2*j*psi@(Z[i]@(defect[n]*psi)-Z[n]@(defect[i]*psi))
        torque[0] += 2*b*k*(1-2*pop[0])-d*k*spin[0]
        np.testing.assert_allclose(G@torque, spin, rtol=0, atol=1e-12)
        Q = omega*spin.sum()/(2*b)
        assert abs(Q-k*(1-2*pop[0])+d*k*spin[0]/(2*b)) < 1e-12
        total = Q-omega*d*pop.sum()/(2*b*b)
        diff = total-k-e/a
        return diff

    # Check the spatially resolved cubic expansion including two-defect flux.
    pairs = [(i, n) for i in range(N) for n in range(i+1, N)]
    indices = [2**i+2**n for i, n in pairs]
    rhs = np.array([G[n, 0] if i == 0 else 0 for i, n in pairs])
    values = np.linalg.solve(H[np.ix_(indices, indices)], rhs)
    flux = np.zeros(N)
    for (i, n), val in zip(pairs, values):
        assert 0 <= val <= G[i, 0]*G[n, 0]+1e-13
        if (n-i) in [1, N-1]:
            t = 4*j*b**3*(G[n, 0]-G[i, 0])*val
            flux[i] += t
            flux[n] -= t
    cubic = G@flux+2*b*G[:, 0]*(d*d-2*b*b)*G[0, 0]**2
    def local(k):
        psi = eig(H+k*(d*np.diag(defect[0])-b*Z[0]))[1]
        return psi@Z@psi
    def cubic_fd(k):
        return (local(k)-local(-k)-4*b*k*G[:, 0])/(2*k**3)
    np.testing.assert_allclose((4*cubic_fd(.02)-cubic_fd(.04))/3, cubic, atol=3e-9, rtol=0)

    def coefficients(k):
        return np.array([(response(k)+response(-k))/(2*k**2),
                         (response(k)-response(-k))/(2*k**3)])
    obs = (4*coefficients(.02)-coefficients(.04))/3
    g, h = G[0, 0], (G@G)[0, 0]
    np.testing.assert_allclose(obs, [-omega*d*h/2, -2*b*b*g*g+omega*d*d*g*h],
                               atol=3e-9, rtol=0)
    print("Finite integrated charge defect coefficients", obs)


def bulk(omega):
    # Z^3, J=1, t=exp(s). End tails <1e-15 over the tested gaps.
    def kernel(s, order):
        t = np.exp(s)
        return t**order*np.exp(-omega*t)*i0e(2*t)**3
    data = [quad(kernel, -40, np.log(80/omega), args=(k,), epsabs=1e-11,
                 epsrel=1e-10, limit=180) for k in (1, 2)]
    assert max(err for _, err in data) < 1e-7
    g, h = [r[0] for r in data]
    dipole = (g-omega*h)/3
    print(f"gap={omega:g}: G00={g:.9f}, single={h:.7f}, adjacent={dipole:.9f}")
    return g, h, dipole


if __name__ == "__main__":
    clocks()
    for gap in (1e-2, 1e-4, 1e-6, 1e-8):
        g, h, pair = bulk(gap)
    assert abs(h*np.sqrt(gap)*8*np.pi-1) < .001
    assert abs(pair-.084244) < 1e-5 and gap*h < 1e-5
