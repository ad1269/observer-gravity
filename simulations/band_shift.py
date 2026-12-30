"""T28. Compare the energy current and a candidate spatial shift on a KG band."""
import numpy as np
import sympy as sy


TOL = 2e-10


def symbolic():
    a, p, k, m = sy.symbols("a p k m", positive=True)
    energy2 = m**2 + 4*sy.sin(a*p/2)**2 / a**2
    current = sy.sin(a*p)/a
    assert sy.trigsimp(energy2.diff(p)/2 - current) == 0
    assert current.diff(p) == sy.cos(a*p)
    # Exact finite-step slope after dividing by the measured form factor.
    assert sy.trigsimp((current.subs(p, p+k) - current).expand(trig=True)
                       - (2*sy.sin(a*k/2)*sy.cos(a*(p+k/2))/a).expand(trig=True)) == 0


def ring(n, r):
    # Unit lattice spacing and mass. Columns label annihilation operators.
    # Rows label sites. Vacuum-subtracted, one-particle matrix elements.
    x = np.arange(n)
    k = 2*np.pi/n
    p = k*x
    e = np.sqrt(1+4*np.sin(p/2)**2)
    d = np.sin(p)
    field = np.exp(1j*np.outer(x, p))/np.sqrt(2*n*e)
    pi = -1j*e*field
    bond = np.roll(field, -1, axis=0)-field
    center = (np.roll(field, -1, axis=0)-np.roll(field, 1, axis=0))/2
    def gram(left, right, weight):
        return left.conj().T @ (weight[:, None]*right)

    def energy(weight):
        return (gram(pi, pi, weight)+gram(field, field, weight)
                + gram(bond, bond, r*weight+(1-r)*np.roll(weight, -1)))

    ones = np.ones(n)
    q0 = energy(ones)
    d0 = -gram(pi, center, ones)-gram(center, pi, ones)
    qk = energy(np.exp(1j*k*x))
    assert np.linalg.norm(q0-np.diag(e)) < TOL
    assert np.linalg.norm(d0-np.diag(d)) < TOL
    # Both charges must act diagonally even on the equal-energy pair p,-p.
    assert abs(e[1]-e[-1]) < TOL and d[1]*d[-1] < 0
    row = (x+1) % n
    ep = np.roll(e, -1)
    form = qk[row, x]
    bond_vertex = (np.exp(-1j*(p+k))-1)*(np.exp(1j*p)-1)
    expected = (ep*e+1+bond_vertex*(r+(1-r)*np.exp(1j*k)))/(2*np.sqrt(ep*e))
    assert np.max(abs(form-expected)) < TOL and np.min(form.real) > 0
    assert np.linalg.norm(qk-np.roll(np.diag(form), 1, axis=0)) < TOL
    first = (q0@qk-qk@q0)[row, x]/k
    assert np.max(abs(first-(ep-e)*form/k)) < TOL
    mixed = (d0@qk-qk@d0)[row, x]/(k*form)
    assert np.max(abs(mixed-np.sinc(k/(2*np.pi))*np.cos(p+k/2))) < TOL
    defect = mixed-1
    rms = np.sqrt(np.mean(abs(defect)**2))
    assert abs(np.mean(defect)+1) < TOL
    assert abs(rms-np.sqrt(1+np.sinc(1/n)**2/2)) < TOL
    # Coherent pair p=0 and k. Only the transfer 0 -> k contributes.
    psi = (np.eye(n, dtype=complex)[0]+1j*np.eye(n)[1])/np.sqrt(2)
    assert abs(psi.conj()@(d0@qk-qk@d0)@psi + 0.5j*k*mixed[0]*form[0]) < TOL
    assert abs(mixed[0]-1) <= k**2/6 + TOL
    assert abs(first[n//4]-1) <= 2*k
    return abs(first[n//4]-1), abs(defect[0]), rms


def dimension_test(dim, a, radius=1.0):
    # One sample along each axis, in a fixed physical window.
    p = np.eye(dim)*radius
    current = np.sin(a*p)/a
    sigma = np.linalg.svd(current, compute_uv=False)
    assert np.allclose(sigma, np.sin(a*radius)/a, rtol=0, atol=TOL)
    assert np.max(abs(current-p)) <= a*a*radius**3/6 + TOL
    assert np.max(abs(np.cos(a*p)-1)) <= (a*radius)**2/2 + TOL
    return sigma[-1], 1-np.cos(a*radius)


if __name__ == "__main__":
    symbolic()
    for n in (8, 16, 32, 64, 128):
        tests = np.array([ring(n, r) for r in (0, .5, 1)])
        assert np.max(np.ptp(tests[:, 1:], axis=0)) < TOL
        print(f"N={n:3d} worst first error at pi/2={tests[:,0].max():.7f}"
              f" mixed at zero={tests[0,1]:.7f} mixed RMS={tests[0,2]:.7f}")
    for a in (1., .5, .25, .125):
        results = [dimension_test(dim, a) for dim in range(1, 6)]
        assert np.max(np.ptp(results, axis=0)) < TOL
        print(f"d=1..5 a={a:g} smallest singular value={results[0][0]:.7f}"
              f" edge mixed error={results[0][1]:.7f}")
