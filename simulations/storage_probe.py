"""T90. Same energy in different forms, a separated clock and a held source.
Uses T83 spectral measures, T59 lattice, T88 signed detector and T89 order tape.
"""
from functools import lru_cache
from math import pi, sqrt, hypot
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import erfcx, exp1
from numpy.polynomial.legendre import leggauss
from boundary_load import green
from local_loop import distribution, encoded, signed
from common_source import clicks

K, TARGET = 40., 2.
COUPLINGS = (0., .35, .65)


def integrals(w):
    # Positive integrals of 1/(m-w), plus their derivatives.
    t,u = 2-w,3-w
    A = sqrt(pi/t)*erfcx(sqrt(t))
    B = np.exp(u)*exp1(u)
    return A,B,(.5/t-1)*A+1/t,1/u-B


@lru_cache(None)
def pole(g):
    # g=0 is a separate elementary two-unit level.
    if not g:
        return 2.,0.
    def eq(w):
        a,b,_,_ = integrals(w)
        return g*g*a*b-1
    w = brentq(eq,2-g,2-1.e-12,xtol=5.e-15)
    a,b,c,d = integrals(w)
    return w,-2/(g*(c/a+d/b))


def rest(g,reserve,x,lam):
    t = g*(lam+(1-lam)/x**2)
    return x*x*(reserve+pole(t)[0])


def match(g,lam):
    # Find a stationary branch at the requested total relaxed energy.
    def eq(x):
        _,slope = pole(g*(lam+(1-lam)/x**2))
        return K*(1-x)+(1-lam)*g*slope-TARGET
    x = brentq(eq,.8,.999,xtol=1e-14)
    w,slope = pole(g*(lam+(1-lam)/x**2))
    reserve = (TARGET-K*(1-x)**2)/x**2-w
    def energy(y):
        return K*(1-y)**2+rest(g,reserve,y,lam)
    derivative = (energy(x+1e-5)-energy(x-1e-5))/2e-5
    assert reserve>=0 and abs(derivative)<1e-7
    assert abs(energy(x)-TARGET)<1e-11
    assert abs(minimize_scalar(energy,bounds=(.7,1.3),method='bounded').x-x)<3e-6
    grid = np.linspace(.7,1.3,151)
    assert min(map(energy,grid))>=TARGET-1e-10
    flux = K*(1-x)
    assert abs(flux+(1-lam)*g*slope-TARGET)<1e-10
    return x,reserve,flux


def matrix(g,reserve,n=84):
    u,wt = leggauss(n)
    r,du = 3*(1+u),3*wt
    a,b = [np.sqrt(du*np.exp(-r*r)*w) for w in (2/sqrt(pi),2*r)]
    m = np.r_[2+r*r,3+r*r]+reserve
    V = np.outer(a,b)
    Z = np.zeros_like(V)
    return m,g*np.block([[Z,V],[V.T,Z]])


def moving(m,V,p):
    w,U = np.linalg.eigh(np.diag(m)+V)
    return (U*np.hypot(p,w))@U.T


def spectator(g,n=84):
    w,db = pole(g)
    reserve = TARGET-w
    m,V = matrix(g,reserve,n)
    H = np.diag(m)+V
    vals,U = np.linalg.eigh(H)
    state = U[:,0]
    assert abs(vals[0]-TARGET)<1e-10
    assert abs(state@V@state-g*db)<1e-10
    print('g, flat pole, stored reserve, vertex energy',g,w,reserve,g*db)
    # Clock at fixed momentum q, independent two levels. An illicit use of
    # total momentum in the moving interaction makes the pair q-dependent.
    p = 1.5
    for q in (0.,1.,3.):
        Hgood = moving(m,V,p)
        Hbad = np.diag(np.hypot(p,m)-np.hypot(p+q,m))+moving(m,V,p+q)
        good = np.linalg.eigvalsh(Hgood)[0]
        bad = np.linalg.eigvalsh(Hbad)[0]
        clock = np.hypot(q,np.array([1.,1.25]))
        levels = good+clock
        assert abs(good-hypot(TARGET,p))<1.e-10
        assert abs(np.diff(levels)[0]-np.diff(clock)[0])<1e-13
        print('spectator q, pair energy, wrong embedding, beat',q,good,bad,np.diff(clock)[0])
        assert (abs(bad-good)>1e-5)==bool(q)
    # Finite-rank change of representation mixing contact packets:
    # flat eigenvalues unchanged. An untransformed external operator can differ.
    f = V[:len(m)//2,len(m)//2]
    f = np.r_[f,np.zeros_like(f)]/np.linalg.norm(f)
    C = np.eye(len(m))-2*np.outer(f,f)
    t = C@state
    assert np.linalg.norm(C@H@C@t-TARGET*t)<1e-10
    assert abs(t@(C@V@C)@t-g*db)<1e-10
    assert abs(t@V@t+g*db)<1e-10

def frozen(g,lam):
    # Use exactly the body tested in motion. No reserve readjustment.
    r = TARGET-pole(g)[0]
    def eq(x):
        t = g*(lam+(1-lam)/x**2)
        w,slope = pole(t)
        return x*(r+w-(t-lam*g)*slope)-K*(1-x)
    x = brentq(eq,.8,1.)
    F = K*(1-x)**2+rest(g,r,x,lam)
    flux = K*(1-x)
    if lam==1.:
        assert abs(F-K*TARGET/(K+TARGET))<1e-12 and abs(F-flux)<1e-12
    else:
        assert F<K*TARGET/(K+TARGET)<flux
    print('unchanged body, g lambda, relaxed energy and flux',g,lam,F,flux)


def hopping(g,n):
    # Two frozen field values, ground energies aligned by a scalar bias.
    # Flip just the normalized channel-3 contact vector (rank one).
    w,slope = pole(g)
    pop = -g*slope*integrals(w)[1]/2
    predicted = abs(1-2*pop)
    m,V = matrix(g,TARGET-w,n)
    H = np.diag(m)+V-TARGET*np.eye(len(m))
    f = V[0]/np.linalg.norm(V[0])
    U = np.eye(len(m))-2*np.outer(f,f)
    H1 = .9**2 * U@H@U
    gap = .9**2*(2-w)
    for j in (1e-4,1e-5):
        def contrast(transport,check=False):
            L = np.block([[H,-j*transport],[-j*transport.T,H1]])
            lo,hi = np.linalg.eigvalsh(L)[:2]
            if check:
                # Bound the energy lift using the common spectral gap.
                lower = gap*j*(1-predicted)/(gap+2*j)
                assert lower-1e-12 <= lo+j <= j*(1-predicted)+1e-12
            return (hi-lo)/(2*j)
        plain,restored = contrast(np.eye(len(m)),True),contrast(U)
        print('field hop g n J, contact weight, predicted ratio, bare, dressed',g,n,j,pop,predicted,plain,restored)
        assert abs(plain-predicted)<1e-5 and abs(restored-1)<1e-8


def off_shell():
    from scipy.integrate import quad
    w,p = 5.,3.75
    h = hypot(w,p)
    def coeff(alpha):
        def integrand(t):
            m = 3+t
            l = hypot(m,p)
            d = (w+m)/(h+l)
            return np.exp(-t)*((1-d*d)/(2*h)
                               +2*alpha*d+alpha**2*(l-h))
        return quad(integrand,0,np.inf,epsabs=1e-12)[0]
    print("elastic diagonal per density, old and rotated",coeff(0.),coeff(-.1))
    assert coeff(-.1)<0<coeff(0.) and abs(coeff(0.)-.03337685)<1e-8


def readout():
    R = 8
    G = green(R,0)[:,0,0]
    ratio = G[R]/G[0]
    assert abs(ratio-green(R,0,512)[R,0,0]/G[0])<2e-11
    accepted = clicks(96)[0,0]
    p = sum(accepted)
    print('G00, G80, admitted signs',G[0],G[R],accepted)
    rates = {}
    for lam in (0.,.5,1.):
        for g in COUPLINGS:
            x,reserve,flux = match(g,lam)
            rates[lam,g] = (1-flux*ratio/K)**2
            print('lambda, g, held reserve, flux, rate',lam,g,reserve,flux,rates[lam,g])
    delta = rates[0.,.35]-rates[0.,.65]
    assert delta>0
    exposure = pi/(3*delta)
    print('exposure per clock, in inverse gap units',exposure)

    def trial(lam,g,s):
        # Differential pair of clocks, the first over a fixed weak source.
        phi = 3*exposure*(rates[lam,.35]-rates[lam,g])
        observed = distribution(s,np.exp(1j*phi/3),encoded,2)
        assert abs(signed(observed)-.25*np.cos(phi))<1e-11
        return np.r_[1-p,np.outer(accepted,[observed.get(o,0.)
                     for o in np.ndindex(6,6,6)]).ravel()]
    for s in (-1,1):
        for lam in (0.,.5,1.):
            bare = trial(lam,.35,s)
            strong = trial(lam,.65,s)
            assert abs(strong.sum()-1)<1e-12 and strong.min()>=0.
            tv = abs(bare-strong).sum()/2
            print('orientation, lambda, TV incl failure, best equal prior',s,lam,tv,.5+tv/2)
            if lam==1:
                assert tv < 1e-14
            if lam==0:
                assert abs(tv-p/4)<1e-13
                print('launches for <1 percent inconclusive',np.ceil(np.log(.01)/np.log1p(-tv)))


if __name__=='__main__':
    for g in COUPLINGS[1:]:
        for n in (84,112):
            spectator(g,n)
            hopping(g,n)
        for lam in (0.,.5,1.):
            frozen(g,lam)
    off_shell()
    readout()
