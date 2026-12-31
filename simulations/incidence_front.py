"""T37. Incidence hopping and reliable vacuum fronts.

Finite open, periodic and momentum-space checks. The analytic bounds
hold without extrapolating these particular grids. hbar = 1.
"""
from itertools import combinations, product
import numpy as np
from scipy.linalg import eigvalsh, expm
from scipy.optimize import brentq, minimize_scalar

tol = 3.e-11


def open_weight():
    # One hard-core species. Two particles in the 3x3 open box.
    g = np.array([1., 1.5])
    sites = list(product(range(3), repeat=2))
    positions = [np.array(x, float) for x in sites]
    bonds = []
    for i, x in enumerate(sites):
        for j, y in enumerate(sites):
            diff = np.array(y)-x
            if tuple(diff) in [(1, 0), (0, 1)]:
                e = len(positions)
                positions.append((positions[i]+positions[j])/2)
                bonds.append((i, j, e, g@diff))
    n = len(positions)
    hop = np.zeros((n, n))
    for i, j, e, weight in bonds:
        hop[e, i], hop[e, j] = -weight, weight
    hop += hop.T
    assert np.linalg.norm(hop, 2) <= 2*np.linalg.norm(g)+tol
    pairs = list(combinations(range(n), 2))
    H = np.zeros((len(pairs), len(pairs)))
    for j, (x, y) in enumerate(pairs):
        for i, row in enumerate(pairs):
            if y in row:
                H[i, j] += hop[row[1-row.index(y)], x]
            if x in row:
                H[i, j] += hop[row[1-row.index(x)], y]
    assert np.allclose(H, H.T)
    H += 8*np.eye(len(H))
    V = np.diag([2.*(hop[x, y] != 0) for x, y in pairs])
    assert eigvalsh(H+V)[0] >= 2*(4-2*np.linalg.norm(g))-tol
    pair = np.eye(len(H))[:, pairs.index((0, 9))]
    assert abs(np.vdot(expm(-.8j*H) @ pair, expm(-.8j*(H+V)) @ pair)) < .99
    ratios = []
    for u in ((1., 0.), (.6, -.8)):
        pos = np.array(positions) @ u
        for s in (.01, .5, 1.):
            w = np.exp(2*s*pos)
            W = np.diag([w[x]+w[y] for x, y in pairs])
            eta = 2*np.linalg.norm(g*np.sinh(s*np.array(u)/2))
            change = 1j*(H @ W-W @ H)
            assert np.max(abs(V @ W-W @ V)) == 0
            z = eigvalsh(change, W)[-1]/(2*eta)
            assert 0 < z <= 1+tol
            ratios.append(z)
    print("open pair space", len(H), "largest observed growth/bound", max(ratios))


def symbol(k, a, b):
    D = b*np.exp(1j*k)-a
    H = np.zeros((1+len(k),)*2, complex)
    H[1:, 0] = D
    H[0, 1:] = D.conj()
    return H


def packet(T, direction, size, g):
    # Periodic 3D sample. Cell Fourier convention exp(+ikx) for waves.
    # Compact cos^4 envelope times one fixed spinor. Factor the FFT by axis.
    direction = np.asarray(direction, float)
    v = g*g*direction/np.linalg.norm(g*direction)
    center = np.rint(T*v).astype(int)
    k0 = 2*T**(-1/3)*direction/np.linalg.norm(direction)
    d0 = g*(np.exp(1j*k0)-1)
    w0 = np.linalg.norm(d0)
    pol = d0/w0
    spin = np.r_[1., pol]/np.sqrt(2)
    assert np.linalg.norm(symbol(k0, g, g) @ spin-w0*spin) < tol
    k = 2*np.pi*np.fft.fftfreq(size)
    x = np.rint(size*np.fft.fftfreq(size))
    R = 2*T**.75
    assert np.max(abs(center))+R < size/2
    window = np.where(abs(x) < R, np.cos(np.pi*x/(2*R))**4, 0.)
    window /= np.linalg.norm(window)
    w = np.array([abs(np.fft.fft(window*np.exp(1j*z*x), norm="ortho"))**2 for z in k0])
    assert np.max(abs(w.sum(axis=1)-1)) < tol
    D = np.array([c*(np.exp(1j*k)-1) for c in g])
    phase = np.array([np.exp(1j*k*j) for j in center])
    overlap = 0j
    for i in range(size):
        omega = np.sqrt(abs(D[0, i])**2+abs(D[1, :, None])**2+abs(D[2, None, :])**2)
        dot = (D[0, i].conjugate()*pol[0]+D[1, :, None].conj()*pol[1]+D[2, None, :].conj()*pol[2])
        xi = np.divide(dot, omega, out=np.zeros_like(dot), where=omega > 0)
        # exp(-iHT) uses H^3=omega^2 H. The rest energy is an overall phase.
        amp = 1+(np.cos(T*omega)-1)*(1+abs(xi)**2)/2-1j*np.sin(T*omega)*xi.real
        if i == 1:
            unitary = expm(-1j*T*symbol(k[[i, 2, 3]], g, g))
            assert abs(np.vdot(spin, unitary @ spin)-amp[2, 3]) < tol
        overlap += w[0, i]*phase[0, i]*((w[1]*phase[1]) @ amp @ (w[2]*phase[2]))
    return abs(overlap)**2


def detuned():
    # Three directions. Endpoint amplitudes a=2 and b=1. Invert the
    # velocity image by a scalar convex optimization, independently
    # checking recovered points against the actual Bloch gradient.
    mass2, h = 3., 2.
    def level(v):
        # t = 1 / omega^2, optimize just a scalar. The upper endpoint is ample
        # for all in-body tests. Outside that interval t*m^2 alone rules out.
        low = max(v**2)/h**2
        if low*mass2 > 1:
            return low*mass2
        def value(t):
            return mass2*t+2*h*t*sum(1-np.sqrt(np.maximum(0, 1-v**2/(h*h*t))))
        return minimize_scalar(value, bounds=(max(low, 1.e-16), 1.),
                               method="bounded", options={"xatol": 1.e-13}).fun

    def m(x, y):
        # Solve for the intercept ray velocity (lambda*y-x)/(lambda-1).
        return brentq(lambda z: level((z*y-x)/(z-1))-1, 1+1.e-6, 10.)
    for count in (1, 2, 3):
        axis = np.array([1.]*count+[0.]*(3-count))/np.sqrt(count)
        speed = brentq(lambda c: level(c*axis)-1, .1, 1.5)
        expected = (np.sqrt(mass2/count+4*h)-np.sqrt(mass2/count))/2
        assert abs(speed-expected) < 1.e-8
        k = (axis > 0)*np.arccos(speed**2/h)
        H = symbol(k, np.full(3, 2.), np.ones(3))
        w = eigvalsh(H)[-1]
        assert np.max(abs(h*np.sin(k)/w-speed*axis)) < 1.e-8
        print("detuned active axes", count, "radial front", speed)
    o, x, y = np.zeros(3), np.array([.4, 0., 0.]), np.array([.1, .4, 0.])
    left = m(o, x)*m(x, y)*m(y, o)
    right = m(o, y)*m(y, x)*m(x, o)
    print("detuned tours", left, right, "log defect", np.log(left/right))
    assert abs(np.log(left/right)) > .001


def different_graphs():
    # Six diagonal links of weight 1/8 plus three axes of weight 1/2
    # give the same long-wave matrix as unit axes. Weights are g^2.
    axes = np.eye(3)
    diag = [axes[i]+sign*axes[j] for i, j in combinations(range(3), 2)
            for sign in (-1, 1)]
    links = np.vstack((axes, diag))
    weights = np.r_[[.5]*3, [.125]*6]
    assert np.array_equal((links.T*weights) @ links, axes)

    def omega2(R, w, k):
        return 4*w @ np.sin(R @ k/2)**2
    k = np.pi*np.array([.5, .5, 0.])
    assert abs(omega2(axes, np.ones(3), k)-4) < tol
    assert abs(omega2(links, weights, k)-3.5) < tol

    def echo(A, v):
        return 1/(1-v @ np.linalg.solve(A, v))
    v = np.array([.5, 0., 0.])
    changed = weights.copy()
    changed[0] += 3.
    assert abs(echo(axes, v)/echo((links.T*changed) @ links, v)-1.25) < tol
    print("distinct graph symbols at (pi/2,pi/2,0): 4 and 3.5; altered echo ratio 5/4")


if __name__ == "__main__":
    open_weight()
    detuned()
    different_graphs()
    for g, direction in [(np.ones(3), [1, 0, 0]),
                         (np.array([1., .75, .5]), [1, 2, 3])]:
        values = [float(packet(t, direction, 4*t+24, g)) for t in (16, 32, 64)]
        print("packet", g, direction, "fidelities", values)
        assert 0 < values[0] < values[1] < values[2] <= 1+tol
