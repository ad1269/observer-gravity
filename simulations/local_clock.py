"""T84. Local phase comparison by scattering with two T75 heads.

All energies in T75 units, no random samples. A source is specified in the
incoming comparison dynamics. Its undesired spectral weight counts as failure.
Both sharp limits and normalizable packet checks are included. The angular quadratures are numerical, not interval bounds.
"""
import numpy as np
from scipy.optimize import brentq

TAU = 2*np.pi
G = 1.65
U = .14
K = .27


def head(k):
    return 1 + .5*(1-np.cos(k))


class Contact:
    def __init__(self, loaded, n):
        self.loaded = loaded
        self.n = n
        self.phi = TAU*np.arange(n)/n

    def den(self, q, e):
        """Inverse local Green function of loaded head, below breakup."""
        if not self.loaded:
            return e-head(q)-.93
        # A and head, then B,C and excited head, with total momentum q.
        u = -np.sqrt((4-e)**2 - 4*(.75**2+.25**2+2*.75*.25*np.cos(q)))
        y = self.phi
        c = (e[..., None] if isinstance(e, np.ndarray) else e) - 8.25 + 2*np.cos(y)
        v = -np.mean(1/np.sqrt(c*c - 4*(1.25**2+.25**2
                                + 2*1.25*.25*np.cos(np.asarray(q)[..., None]-y))), axis=-1)
        return u-G**2*v

    def pole(self, q):
        level = brentq(lambda e: self.den(q, e), 1.8, 1.9999, xtol=2e-14)
        weight = 1/(self.den(q, level+1.e-15j).imag/1.e-15)
        return level, weight

    def green(self, P, E, m):
        """Principal value by cotangent subtraction. Slopes include recoil."""
        def f(q):
            return self.den(q, E-head(P-q))

        q = TAU*(np.arange(m)+.316)/m-np.pi
        real = f(q)
        hits = np.nonzero(real*np.roll(real, -1) < 0)[0]
        assert len(hits) == 2
        smooth = 1/real
        roots, inv = [], []
        for j in hits:
            x = brentq(f, q[j], q[j]+TAU/m, xtol=2.e-14)
            slope = f(x+1.e-15j).imag/1.e-15
            roots.append(x)
            inv.append(1/abs(slope))
            smooth -= .5/(slope*np.tan(.5*(q-x)))
        return np.mean(smooth)-.5j*sum(inv), np.array(roots), np.array(inv)

    def event(self, P, q, m, other=False):
        b, z = self.pole(q)
        E = b+head(P-q)
        assert E < 3 and abs(E-2.945) < .045*np.cos(P/2)
        source, roots, inv = self.green(P, E, m)
        pos = np.argmin(abs(q-roots))
        assert abs(roots[pos]-q) < 2.e-11
        # Two outgoing tagged heads, hopping .01125 each. One sign channel.
        stops = -1j/np.sqrt((.045*np.cos(P/2))**2-(E-2.945)**2)
        D = 1-U**2*source*stops
        # Flux-normalized shell vectors. Check the whole bright block.
        d = np.sqrt(-np.array([source, stops]).imag)
        t = np.array([[U**2*stops, U], [U, U**2*source]])/D
        S = np.eye(2)-2j*d[:, None]*t*d[None, :]
        assert np.linalg.norm(S.conj().T @ S-np.eye(2)) < 1.e-12
        rate = abs(S[1, 0])**2 * inv[pos]/inv.sum()
        assert 0 < rate < 1
        row = np.array([E, z, rate, z*rate])
        if not other:
            return row
        # The opposite role on the same energy shell has left momentum k'.
        j = 1-pos
        q2 = roots[j]
        k2 = P-q2
        z2 = 1/(self.den(q2, E-head(k2)+1.e-15j).imag/1.e-15)
        jac = (z/inv[pos])/(z2/inv[j])
        r2 = abs(S[1, 0])**2 * inv[j]/inv.sum() * z2
        return row[-1], k2, jac, r2, b-head(k2)



def trial(loaded, P, n, m):
    op = Contact(loaded, n)
    arms = np.array([op.event(P, q, m) for q in (K, P-K)])
    success = arms[:, 3].mean()
    # At P=0 reflection exchanges the two arms at every relative label.
    # Bare branches with identical hopping are matched at all P.
    if P == 0 or not loaded:
        assert np.max(abs(arms[0]-arms[1])) < 1.e-7
        vis = 1.
    else:
        assert abs(arms[0, 0]-arms[1, 0]) > .004
        vis = 0.
    outcomes = np.array([success*(1+vis)/2, success*(1-vis)/2, 1-success])
    return arms, outcomes


def packet(P0, order):
    """Relative phase of one load at two delays. Integrate with unit norm."""
    op = Contact(True, 48)
    # psi = cos(pi*u/2) on [-1,1], u=(k-K)/radius.
    radius = .0015
    distance = 2500
    nodes, w = np.polynomial.legendre.leggauss(order)
    vis = np.zeros(2, complex)
    yield_ = 0.
    for dp, pw in zip(nodes, w):
        P = P0+.00025*dp
        for u, kw in zip(nodes, w):
            k = K + u*radius
            amp = np.cos(.5*np.pi*u)
            r, k2, jac, r2, gap = op.event(P, k, 191, other=True)
            s = op.event(P, P-k, 191)[-1]
            weight = pw*kw/2
            yield_ += weight*amp**2*(r+s)/2
            v = (k2-K)/radius
            if abs(v) < 1:
                amp2 = np.cos(.5*np.pi*v)
                phases = (k-k2)*distance - gap*np.array([0., np.pi/.93])
                vis += (weight*amp*amp2*np.sqrt(jac*r*r2)
                        * np.exp(1j*phases))
    result = np.array([.5*(yield_+vis.real), .5*(yield_-vis.real),
                       [1-yield_]*2]).T
    assert result.min() >= -1.e-9
    return result


def main():
    for loaded in (False, True):
        rows = []
        for p in (0., .17):
            coarse, _ = trial(loaded, p, 64, 257)
            fine, y = trial(loaded, p, 128, 503)
            delta = np.max(abs(coarse-fine))
            assert delta < 1.e-7
            assert abs(y.sum()-1) < 1.e-12
            print('loaded', loaded, 'P', p, 'quadrature change', delta)
            print('energy, overlap, conversion, stopped per incident arm')
            print(fine)
            print('plus, minus, no record', y)
            rows.append(y)
        h, k = rows
        score = .5*np.maximum(h, k).sum()
        print('equal-prior accuracy including failures', score)
        if loaded:
            p, q = 1-h[-1], 1-k[-1]
            assert abs(score-(1+max(p-q/2, q/2))/2) < 1.e-12
            # Declare mismatch on any minus, inverse otherwise.
            print('one-sided error after 100 independent trials', (1-q/2)**100)
            assert .51 < score < .6
        else:
            assert np.max([h[1], k[1]]) == 0.


    for p in (0., .17):
        c = packet(p, 8)
        r = packet(p, 13)
        print('finite packet P center', p, 'max change', np.max(abs(c-r)))
        print('delays 0 and pi/.93, plus minus failure', r)
        assert np.max(abs(c-r)) < 1.e-6
        if p == 0:
            assert r[0, 0] > .1 and r[1, 1] > .1
            print('conditional delay accuracy', (r[0, 0]+r[1, 1])/r[:, :2].sum())
        else:
            assert np.max(abs(r[:, 0]-r[:, 1])) < 1.e-10


if __name__ == '__main__':
    main()
