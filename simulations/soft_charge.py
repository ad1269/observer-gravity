"""T63–65. Charge fluctuations, cubic coefficients and capture. hbar=1."""
from itertools import permutations, product
from math import pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import i0e, i1e
from matched_load import Path


def crossing(p):
    # Five-site illustration, kappa=1 and a stronger middle load than T65.
    path = Path(p)
    z, x = np.diag([1., 0.]), np.ones((2, 2))/2
    ref, a = path.ground([z, x, 0*z])

    def tune(t):
        def sample(s):
            return path.ground([t*z, s*np.eye(2), t*x])
        # Avoid the unloaded endpoint where a relative residual test can miss exact zero.
        s = brentq(lambda s: sample(s)[0][0]-ref[0], .05, 1, xtol=1e-14)
        return s, *sample(s)

    s0, zero, c = tune(0)
    s1, mid, b = tune(.2)
    assert max(abs(zero[0]-ref[0]), abs(mid[0]-ref[0])) < 1e-11
    weight = (mid[1]-zero[1])/(ref[1]-zero[1])
    assert 0 < weight < 1
    assert abs((weight*ref+(1-weight)*zero-mid)[:2]).max() < 1e-11

    def outside(v):
        m = path.cut(v)
        return m @ m.T

    diff = weight*outside(a)+(1-weight)*outside(c)-outside(b)
    dist = np.linalg.norm(np.linalg.eigvalsh(diff), 1)/2
    assert dist > 1e-6
    print("cutoff, E, three fluxes, weight, endpoint distance", p, ref[0],
          zero[1], mid[1], ref[1], weight, dist)
    return np.array([ref[0], zero[1], mid[1], ref[1], weight, dist, s0, s1])


def bounds():
    e, gap, eta, t = 1-1/sqrt(2), sqrt(2), .013, 1.e-12
    c, b = e/2, sqrt(.253*t*e/40)

    def loss(y):
        return sqrt((y/.98**2+eta*e)/((1-eta)*gap))

    retained = (sqrt(c*(1-c)*(1-loss(0)**2)*(1-loss(.03)**2))
                -(1-c)*(loss(0)+1.01*sqrt((e+2*(1+b)**2)/100))-b)
    lower = .03*t*(.12*t)**2/(481+100*t)**2
    assert .98*retained > .12 and lower > 1e-45
    assert 2*1.01**2*(1+b)*t < 3*t
    n = np.array([.253*e/(3*40**2), 3*.253*.25*(e+.25)/40**2])
    assert np.all(1-2*n > [.999969, .999871])
    assert np.all(pi**2*n < [.00016, .00064])
    print("window fraction, D lower, T64 infidelity bounds", .98*retained, lower, pi**2*n)


def hidden_symmetry():
    i, j, k = np.array([[-1,-1,0],[-1,0,-1],[-1,1,1]])
    for perm, signs in product(permutations(range(3)), product((-1,1), repeat=3)):
        for u,v in [(i,j),(j,i)]:
            if np.array_equal((j-i)[list(perm)]*signs, v-u):
                assert not np.array_equal((k-i)[list(perm)]*signs, -k-u)
    l = 5
    a = 2*np.eye(l)-np.eye(l,k=1)-np.eye(l,k=-1)
    op = sum(np.kron(np.eye(l**q), np.kron(a, np.eye(l**(2-q)))) for q in range(3))

    def delta(x):
        return np.eye(l**3)[np.ravel_multi_index(x+2, (l,)*3)]

    lam, v = np.linalg.eigh(op)
    diff = delta(k)-delta(-k)
    T = np.eye(l**3)
    for y in np.unique(lam.round(9)):
        w = v[:,lam.round(9)==y]
        s = w @ (w.T @ diff)
        if np.linalg.norm(s)>1.e-10:
            T -= 2*np.outer(s,s)/(s@s)
    for f,g in [(delta(i),delta(i)),(delta(j),delta(j)),(delta(k),delta(-k)),
                (np.ones(l**3),np.ones(l**3)),(op,op@T),(T,np.eye(l**3))]:
        np.testing.assert_allclose(T@f,g,atol=2e-11,rtol=0)


def cubic(d, mass):
    # Heat integral of lambda/(lambda+m^2)^2 in T63, evaluated on log time.
    def integrand(logt):
        t = np.exp(logt)
        a, b = i0e(2*t), i1e(2*t)
        return 2*t*t*(a-b)*a**(d-1)*np.exp(-t*mass**2)
    val, err = quad(integrand,-30,np.log(60/mass**2),epsabs=2.e-10,epsrel=1.e-9)
    assert err < 1.e-7
    return sqrt(2)*val/8


def capture():
    vals = []
    for R in [16,32,64,128,256]:
        w = np.sin(np.arange(1,R)*pi/R)**4
        w /= w.sum()
        lap = 3*np.sum(np.diff(np.r_[0,w,0])**2)*(w@w)**2
        mean = 40*R**2*lap/4  # excludes squared angle derivative
        vals.append(R**3*mean)
    print("R^3 energy prefactors", vals)
    assert abs(vals[-1]/vals[-2]-1) < .001
    # Separate finite test of the compressed readout on a two-state input.
    v = np.linalg.qr(np.random.default_rng(65).normal(size=(10,2)))[0].reshape(5,2,2)
    y = np.array([0., .1, .2, .4, 1.])
    W = .25
    kept = v[y<=W]
    loss = sum(a.T@a for a in v[y>W])
    raw1 = v[:,1].T @ v[:,1]
    success1 = kept[:,1].T @ kept[:,1]
    energy = sum(e*(a.T@a) for e,a in zip(y,v))
    np.testing.assert_allclose(sum(a.T@a for a in kept)+loss,np.eye(2),atol=1.e-13)
    for mat in [raw1-success1,loss-(raw1-success1),energy/W-loss]:
        assert np.linalg.eigvalsh(mat).min() > -1.e-13


if __name__ == "__main__":
    bounds()
    hidden_symmetry()
    capture()
    rows = [crossing(n) for n in [8,10,12]]
    np.testing.assert_allclose(rows[-2],rows[-1],rtol=0,atol=5.e-8)
    for d in range(1,6):
        row = [cubic(d,m) for m in [.1,.01,.001]]
        assert row[0]<row[1]<row[2]
        print("d, cubic coefficients for m=.1,.01,.001",d,row)
        if d==3:
            assert abs(row[2]-sqrt(2)*.252731/24)<1e-5
