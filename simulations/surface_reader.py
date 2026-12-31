"""T55. Infinite cubic Green function on a face and three readout rules."""
import numpy as np
from scipy.integrate import quad, quad_vec
from scipy.optimize import brentq
from scipy.special import ive, ndtr
from scipy.signal import fftconvolve

# J=1, lattice spacing 1. Compare a single source with a pair.
a, b = 0.75, 0.25
g = quad(lambda t: ive(0, 2*t)**3, 0, np.inf, epsabs=1e-12, epsrel=1e-12)[0]
G = np.array([[g, g-1/6], [g-1/6, g]])
I2 = 4*quad(lambda u: np.arctan(1/np.sqrt(1+u*u))/np.sqrt(1+u*u), 0, 1)[0]
I1 = 4*quad(lambda u: np.arcsinh(1/np.sqrt(1+u*u)), 0, 1)[0]
C = (b/(4*np.pi))**2 * I2
flip = 0.1
slope = (1-2*flip)*b*I1/(8*np.pi)


def pair(d):
    def state(x, y):
        k = np.array([x, y])
        q = np.linalg.solve(np.eye(2)+d*np.diag(k)@G, k)
        return a*sum(k)-b*b*k@G@q, q
    E, q2 = state(1., 1.)
    s = brentq(lambda x: state(x, 0.)[0]-E, 0., 4., xtol=1e-14)
    E1, q1 = state(s, 0.)
    assert abs(E1-E) < 1e-12
    return np.array([q1, q2])


def face(R, cutoff):
    # Face (R,i,j), -R <= i,j <= R. Sources at origin and (1,0,0).
    # Heat integral t=exp(s). Use a scaled Bessel expansion in the far tail.
    def kernel(s):
        t = np.exp(s)
        n = np.arange(R+1)
        if t < cutoff:
            v = ive(n, 2*t)
        else:
            x = 4.*n**2
            v = (1-(x-1)/(16*t)+(x-1)*(x-9)/(512*t*t))/np.sqrt(4*np.pi*t)
        return t*v[[R, R-1], None, None]*np.outer(v, v)
    H, err = quad_vec(kernel, -32, 64, epsabs=1e-12, epsrel=1e-11,
                      points=[np.log(cutoff)])
    assert err < 1e-10
    return H


def majority(p):
    # Poisson-binomial distribution by balanced convolution. Odd sample size.
    polys = np.array([1-p, p]).T.tolist()
    while len(polys) > 1:
        result = []
        for u, v in zip(polys[::2], polys[1::2]):
            result.append((np.convolve if len(u) < 128 else fftconvolve)(u, v))
        if len(polys) % 2:
            result.append(polys[-1])
        polys = result
    mass = polys[0]
    assert abs(mass.sum()-1.) < 1e-10 and mass.min() > -1e-12
    return mass[len(mass)//2:].sum()


def read(qs, H, R):
    ij = abs(np.arange(-R, R+1))
    alpha = b*(qs@H.reshape(2, -1)).reshape(2, R+1, R+1)
    alpha = alpha[:, ij, :][:, :, ij].reshape(2, -1)
    mu = alpha**2
    empty = np.exp(-mu.sum(axis=1))
    noisy = 1-(1-flip)*np.exp(-mu)
    # Entire noisy one-shot bitstring, including sites where no click occurred.
    p, q = noisy
    chi = np.expm1(np.sum(np.log1p((p-q)**2/(q*(1-q)))))
    bias = (1-2*flip)*alpha*np.exp(-mu)
    vote = [majority((1+x)/2) for x in bias]
    loss = np.sum((alpha[0]-alpha[1])**2)/2
    return np.array([abs(empty[0]-empty[1]), np.sqrt(chi)/2,
                     abs(vote[0]-vote[1]), loss])


if __name__ == "__main__":
    print('C, signed slope', C, slope)
    for d in [0., b*b/a]:
        qs = pair(d)
        Q = qs.sum(axis=1)
        limit = np.array([abs(np.diff(np.exp(-C*Q**2))[0]), 0.,
                          abs(np.diff(ndtr(slope*Q))[0]), C*np.diff(Q)[0]**2/2])
        print('d', d, 'Q', Q, 'limits', limit)
        print('R, clean gap, noisy TV ceiling, majority gap, overlap exponent')
        for R in (4, 8, 16, 32, 64, 128):
            H = face(R, 1e7)
            if R in (4, 128):
                np.testing.assert_allclose(H, face(R, 4e7), atol=1e-12, rtol=0.)
            if R == 4:
                np.testing.assert_allclose(majority(np.full(9, .5)), .5)
            vals = read(qs, H, R)
            print(R, vals)
        assert np.all(abs(vals-limit) < [3e-5, 2e-6, 6e-5, 2e-7])
        if d:
            assert max(limit) < 1e-13
        else:
            assert limit[0] > 1e-4 and limit[2] > 2e-4
