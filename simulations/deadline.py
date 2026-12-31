"""T60. Deadlines, coherent collection and a one-qubit Gaussian readout."""
from collections import defaultdict
from itertools import product
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ive, roots_legendre, gammaln


def gather(weights, eta=1.):
    # Timed inbound tree. Store arrivals on distinct ports, mix locally, swap.
    # Weights here specify the *launched* real amplitudes, not probabilities.
    ports = defaultdict(list)
    for point, value in weights.items():
        ports[point].append(value)
        while sum(point):
            i = next(i for i in (2,1,0) if point[i])
            parent = list(point)
            parent[i] -= 1
            parent = tuple(parent)
            if parent in ports:
                break
            ports[parent]  # allocate the unused transit nodes
            point = parent
    lost = 0.
    for point in sorted(ports, key=sum, reverse=True):
        # Two-mode real rotations at a node, one per extra input.
        total = 0.
        for amplitude in ports[point]:
            r = np.hypot(total, amplitude)
            c, s = total/r, amplitude/r
            total, unused = c*total+s*amplitude, -s*total+c*amplitude
            assert abs(unused) < 1e-12
        if not sum(point):
            return total, lost
        parent = list(point)
        parent[next(i for i in (2,1,0) if point[i])] -= 1
        ports[tuple(parent)].append(total*np.sqrt(eta))
        lost += (1-eta)*total**2


def ref_distance(lam):
    # Direct block diagonalization of the U(1) twirl.
    j = np.arange(61)
    p = np.exp(-lam+j*np.log(lam)-gammaln(1+j))
    assert abs(1-p.sum()) < 1e-13
    distance = 0.
    for x, y in zip(np.sqrt(p[1:]/2), np.sqrt(p[:-1]/2)):
        u, v = np.array([x, y]), np.array([x, -y])
        distance += abs(np.linalg.eigvalsh(np.outer(u, u)-np.outer(v, v))).sum()/2
    assert abs(distance-np.sqrt(p[1:]*p[:-1]).sum()) < 1e-13
    return distance


def circuit():
    # Representative leading profiles c/r on the face. The tree identity
    # also holds for exact lattice amplitudes, and for cubes.
    for R in [4, 8, 16, 32, 64]:
        face = {(R,i,j): 1/np.sqrt(R**2+i**2+j**2)
                for i, j in product(range(R), repeat=2)}
        rows = []
        for eta in [1., np.exp(-1/R), .9]:
            received, lost = gather(face, eta)
            lam = received**2
            expected = sum(a*a*eta**sum(x) for x, a in face.items())
            assert abs(lam-expected) < 1e-12
            assert abs(lam+lost-sum(a*a for a in face.values())) < 1e-12
            D = ref_distance(lam)
            assert D < np.sqrt(-np.expm1(-4*lam))
            rows.append(D)
        print('face R, one-reference trace distance eta=1, exp(-1/R), .9',
              R, np.round(rows, 7))
    assert rows[2] < .02 < rows[1]
    for m in (1, 3, 6):
        pts = {(7+i,j,k): m**(-1.5) for i,j,k in product(range(m),repeat=3)}
        received, lost = gather(pts)
        assert abs(received-1) < 1e-12 and lost == 0


def grid(n, order):
    # Log-time heat integral. H[l,x] is exp(-2t_l) I_x(2t_l).
    x, w = roots_legendre(order)
    bounds = [-70, -20, -8, -2, 2, 6, 10, 14, np.log(1e7), 22, 36, 66]
    left, right = np.array(bounds[:-1])[:,None], np.array(bounds[1:])[:,None]
    t = np.exp(((left+right)+(right-left)*x).ravel()/2)
    weights = ((right-left)*w).ravel()/2
    u = t[:,None]
    z = np.arange(n)
    H = np.empty((len(t), n))
    use = t < 1e7
    H[use] = ive(z, 2*u[use])
    y = 4.*z**2
    v = u[~use]
    H[~use] = (1-(y-1)/(16*v)+(y-1)*(y-9)/(512*v*v))/np.sqrt(4*np.pi*v)
    return t, weights, H


def interval(H, width):
    z = np.arange(width)
    return H[:,0]+2*(H[:,1:width]@(1-z[1:]/width))


def experiment(order):
    # Infinite cubic lattice, J=a=b=d=1, one contact of strength .7.
    # The quadrature covariance update is a rank-one resolvent integral.
    t, w, H = grid(256, order)
    wx = w*np.sqrt(t)/(2*np.sqrt(np.pi))
    wp = w/(4*np.sqrt(np.pi*t))
    wk = w*t
    free = H[:,0]**3
    k = .7
    Q = k/(1+k*(wk@free))
    assert abs(wk@free-.252731009858663) < 1e-11
    nu, wt = roots_legendre(order*2)
    rows = []
    for R in (8,16,32,64,128):
        # Smooth frequencies concentrated on nu*R of order 1.
        z = ((nu+1)*6)**2/R
        dz = 72*(nu+1)*wt/R
        G = np.exp(-z[:,None]**2*t)*wk
        diag = G@free
        for width in (1,4,R):
            mean = H[:,R:R+width].sum(axis=1)*H[:,:width].sum(axis=1)**2/width**1.5
            force = G@mean
            update = dz*k/np.pi*force**2/(1+k*diag)
            h = interval(H,width)**3
            x0 = wx@h
            # The tiny-time interval contributes O(sqrt(t_min)) to P.
            rem = 1-h
            rem[t<1e-8] = 6*t[t<1e-8]/width
            p0 = wp@rem
            x, p = x0-update.sum(), p0+update@(z**2)
            assert x*p >= .25-1e-11
            tau = 1/width
            mu = np.sqrt(2*tau)*Q*(wk@mean)
            X, P = tau*x+(1-tau)/2, tau*p+(1-tau)/2
            vacuum = np.exp(-mu**2/(2*X+1))/np.sqrt((X+.5)*(P+.5))
            bit = mu*vacuum/(2*np.sqrt(2)*(X+.5))
            var = (wx@(interval(H,R)**2*interval(H,width)))/width
            rows.append([R, width, bit, var, x0-x, p-p0])
    return np.array(rows)


def trapped():
    # The absolute mass in the half-space follows by summing the two
    # transverse heat probabilities. Derive the defect again independently.
    def kernel(delta, R=0, count=2):
        def heat(t):
            return np.exp(-delta*t)*ive(R, 2*t)*ive(0, 2*t)**count
        return quad(heat, 0., np.inf, epsabs=1e-25, epsrel=1e-10)[0]
    delta = brentq(lambda z: 5*kernel(z)-1, .01, 10.)
    rate = 2*np.arcsinh(np.sqrt(delta)/2)
    rows = []
    for R in (4, 8, 16, 32):
        plane = kernel(delta, R, 0)
        np.testing.assert_allclose(plane, np.exp(-rate*R)/(2*np.sinh(rate)),
                                   atol=1e-19, rtol=1e-8)
        rows.append(R*np.exp(rate*R)*kernel(delta, R))
    print('trapped wave decay exponent, rescaled axial kernel', 2*rate, rows)
    assert abs(4*np.pi*rows[-1]-1) < .02


if __name__ == '__main__':
    circuit()
    trapped()
    low, result = experiment(48), experiment(80)
    print('R, width, bit gap on cube, scaled slab variance, X and P corrections')
    print(result)
    print('quadrature change', abs(result-low).max())
    np.testing.assert_allclose(low, result, atol=2e-8, rtol=0)
    assert .95 < result[-3,2]/result[-6,2]*2 < 1.05
    assert .95 < result[-1,2]/result[-4,2] < 1.05
    assert abs((result[-3,3]-result[-6,3])/np.log(2)-1/(2*np.pi)) < .003
