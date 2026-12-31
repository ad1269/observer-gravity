"""T71: autonomous clocks, hidden wait states, and two-arm distance measurement.
Run python3 check.py nested_clock. No random sampling or time stepping.
"""
from itertools import product
from math import comb, exp, pi, sqrt
import numpy as np
from scipy.linalg import expm
from scipy.stats import binom


def wire(m, j):
    hops = (j/m)*np.sqrt(np.arange(1, m+1)*np.arange(m, 0, -1))
    return np.diag(hops, 1) + np.diag(hops, -1)


def larmor(h, t, mask, g):
    # Full one-carrier and travelling spin Hamiltonian.
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([-1., 1.])
    a = np.kron(h, np.eye(2)) + g/2*np.kron(np.diag(mask), z)
    out = expm(-1j*t*a)[-2:, :2] @ (np.ones(2)/sqrt(2))
    return np.vdot(out, out).real, -np.vdot(out, y@out).real


def two_cuts():
    m = 10
    xlong = np.arange(m+1)
    xshort = np.array([0,1,2,3,3,3,3,3,4,5,6])
    for j in [1., .5]:
        h, t = wire(m, j), pi*m/(2*j)
        assert abs(abs(expm(-1j*t*h)[-1, 0])-1) < 1e-12
        times = t*np.array([comb(2*k,k)*comb(2*(m-k),m-k) for k in range(m+1)])/4**m
        assert abs(times.sum()-t)<1e-12
        for x in [xlong, xshort]:
            # Every move from x to x+1 sets one flux and spends one edge reserve.
            for q in [0, 1]:
                edges = np.arange(x[-1])
                d = np.diff(np.eye(x[-1]+1), axis=0).T
                field = q*(edges[:, None] < x[None, :])
                reserve = 1-field
                charges = q*(np.eye(x[-1]+1)[:,x]-np.eye(x[-1]+1)[:,[0]])
                assert np.array_equal(d@field, charges)
                assert np.all((field**2+reserve).sum(axis=0)==x[-1])
                assert np.array_equal(np.diff(field, axis=1).sum(axis=0), q*np.diff(x))
            masks = [(x>=x[c]) & (x<x[-1]) for c in [1,m-1]]
            tau = [times @ mask for mask in masks]
            print('J, annulus distance, arrival time, two clocks and difference',
                  j, x[-2]-x[1], t, *tau, tau[0]-tau[1])
            for a in [.2, .02]:
                g = a/t
                for delay, mask in zip(tau, masks):
                    pr, sig = larmor(h,t,mask,g)
                    assert pr >= 1-a*a/4-1e-13
                    assert abs(sig/g-delay) <= t*a*a/6+1e-11
                pr, sig = larmor(h,t,masks[0]^masks[1],g)
                print('gT, success, measured annulus time',a,pr,sig/g)
                assert abs(sig/g-(tau[0]-tau[1])) <= t*a*a/6+1e-11

            # One-bit tree query. Enumerate switch settings on internal bonds.
            n = x[-2]-x[1]
            p = .09
            bias = 0.
            for arm in product([0,1], repeat=n):
                marked = np.array([0,*arm,0])
                k = np.kron(h,np.eye(2))
                for u,v in enumerate(np.diff(x)):
                    if v and marked[x[u]]:
                        block = h[u,u+1]*np.array([[0.,1.],[1.,0.]])
                        k[2*u:2*u+2,2*u+2:2*u+4] = block
                        k[2*u+2:2*u+4,2*u:2*u+2] = block
                out = expm(-1j*t*k)[-2:, 0]
                assert abs(abs(out[sum(arm)%2])-1.) < 1e-11
                bias += (abs(out[0])**2-abs(out[1])**2)*p**sum(arm)*(1-p)**(n-sum(arm))
            assert abs(bias-(1-2*p)**n) < 1e-11
            print('bit bias, inferred distance', bias,np.log(bias)/np.log(1-2*p))


def cycles():
    # Diamond with pi flux. One of the four edges has a negative hopping.
    edges = [(0,1,1.), (0,2,1.), (1,3,-1.), (2,3,1.)]
    configs = np.array(list(product([1,-1],repeat=len(edges))))
    t = pi/2
    def amplitude(signs):
        h = np.zeros((4,4))
        for (u,v,k),s in zip(edges,signs):
            h[u,v] = h[v,u] = k*s
        return expm(-1j*t*h)[-1,0]
    amp = np.array([amplitude(s) for s in configs])
    assert abs(amp[0]) < 1.e-12
    def signal(lam):
        # Pair the two arm amplitudes by the chosen sign correlation.
        probs = np.prod(1+lam*configs[:,None,:]*configs[None,:,:],axis=2)/len(configs)**2
        return np.vdot(amp,probs@amp).real
    grid = np.linspace(-1,1,len(edges)+1)
    coefs = np.polynomial.polynomial.polyfit(grid,[signal(l) for l in grid],len(edges))
    print('dark unmarked probability, polynomial', abs(amp[0])**2,coefs)
    np.testing.assert_allclose(coefs,[0,0,.5,0,0],atol=1.e-12)

    # Add a direct but weaker bond. Both degrees 1 and 2 now contribute.
    # Recover the leading degree without a short-time fit.
    edges.append((0,3,.4))
    configs = np.array(list(product([1,-1],repeat=len(edges))))
    amp = np.array([amplitude(s) for s in configs])
    grid = np.linspace(-1,1,len(edges)+1)
    coefs = np.polynomial.polynomial.polyfit(grid,[signal(l) for l in grid],len(edges))
    assert abs(coefs[0]) < 1.e-12 and min(coefs)>-1.e-12
    assert coefs[1]>.0005 and coefs[2]>.01 and sum(coefs)<=1+1.e-12
    lam = .0005/16
    estimate = np.log2(signal(lam)/signal(lam/2))
    print('added contact, polynomial, estimated order', coefs,estimate)
    assert round(estimate)==1
    assert round(np.log2(signal(.1)/signal(.05)))==2


def cost():
    for d in [8,32,128,512]:
        # Equal-prior binary error with exact binomial tails, d versus d+2.
        u = exp(-1/d)
        p,q = (1-u**d)/2,(1-u**(d+2))/2
        assert (p-q)**2/(q*(1-q))<=2/d**2
        n = 8*d*d
        k = int(n*np.log((1-p)/(1-q))/np.log(q*(1-p)/(p*(1-q))))
        err = (binom.sf(k,n,p)+binom.cdf(k,n,q))*.5
        print('distance, successful trials, binary error',d,n,err)
        assert .10 < err < .21


if __name__=='__main__':
    two_cuts()
    cycles()
    cost()
