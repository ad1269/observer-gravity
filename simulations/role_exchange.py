"""T83. Two physical collision rails and separable reactions, c=hbar=m_leg=1."""
from functools import lru_cache
from math import acosh, cosh, sinh, exp, pi, sqrt, hypot, log
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import dawsn, expi
from numpy.polynomial.legendre import leggauss

I = np.eye(2)
G = 0.5
ETA = log(2)


def kinematics(y):
    # The tagged reference is the first particle of each channel.
    q, r = acosh(2.5), acosh(2)
    def legs(angles):
        return np.array([[cosh(y+a), sinh(y+a)] for a in angles])
    a, b = legs([q, -q]), legs([r, -r, 0])
    assert np.allclose(a.sum(axis=0), b.sum(axis=0))
    all_legs = np.vstack((a, b))
    assert np.allclose((all_legs * [1,-1]) @ all_legs.T,
                       np.cosh(np.subtract.outer([q,-q,r,-r,0], [q,-q,r,-r,0])))
    # At fixed total p, |dE/dp1| is the relative speed.
    e1, e2 = a[:,0]
    flux = abs(a[0,1]/e1-a[1,1]/e2)
    assert np.isclose(flux*e1*e2, sinh(2*q))
    print("rapidity, total (E,p), reference dp, relative speed", y, a.sum(axis=0),
          b[0,1]-a[0,1], flux)
    return a.sum(axis=0)


def spectral(n, w):
    t = w-n
    assert t > 0
    if n == 2:
        return exp(-t)/sqrt(pi*t), 2*dawsn(sqrt(t))/sqrt(t)
    return exp(-t), exp(-t)*expi(t)


def correction(n, w, p, dressed):
    # Rationalized PV difference, integrated against the Gaussian radial law.
    hw = hypot(w, p)
    def kernel(u):
        m = n+u*u
        hm = hypot(m, p)
        density = (2/sqrt(pi) if n==2 else 2*u)*exp(-u*u)
        return density*p*p/((w*hm+m*hw)*(-hm if dressed else w))
    return quad(kernel, 0, np.inf, epsabs=2e-13, epsrel=2e-13)[0]


def direct_pv(n, w, p, dressed):
    # Independent Cauchy quadrature in r=sqrt(m-n), tail exp(-144).
    a, hw = sqrt(w-n), hypot(w, p)
    def regular(u):
        m = n+u*u
        hm = hypot(m,p)
        density = (2/sqrt(pi) if n==2 else 2*u)*exp(-u*u)
        return -density*(m/hm if dressed else 1)*(hw+hm)/((w+m)*(a+u))
    return quad(regular, 0, 12, weight='cauchy', wvar=a,
                epsabs=1e-12, epsrel=1e-12)[0]


def cutoff(p):
    if abs(p) >= 3:
        return 0.
    if abs(p) <= 1:
        return 1.
    a = (abs(p)-1)/2
    return exp(-1/(1-a))/(exp(-1/a)+exp(-1/(1-a)))


@lru_cache(None)
def scattering(model, w, p):
    """Flux-normalized bright block. Orthogonal angular combinations see identity."""
    assert model in ('cut','bare','flux','mass','phase')
    g = G*(cutoff(p) if model=='cut' else 1.)
    if not g:
        return I
    c = p if model in ('cut','bare','flux') else 0.
    dressed = model=='flux'
    factor = 1. if dressed else hypot(w,c)/w
    D, pv = [], []
    for n in (2,3):
        rho, b = spectral(n,w)
        D.append(factor*rho)
        pv.append(factor*b + (correction(n,w,c,dressed) if c else 0))
    R = np.diag(np.sqrt(D))
    L = np.array([[0.,g],[g,0.]])
    resolvent = np.diag(np.array(pv)-1j*pi*np.array(D))
    T = np.linalg.solve(I-L@resolvent,L)
    S = I-2j*pi*R@T@R
    if model=='phase':
        U = np.diag([1.,np.exp(1j*pi*p/3.75)])
        S = U@S@U.conj().T
    assert np.linalg.norm(S.conj().T@S-I)<2e-12
    return S


def block(model, w, y):
    return scattering(model, w, w*sinh(y))


def compare(U,V,x):
    """Controlled whole-rail swap, active scattering, undo. Keep all flags."""
    ket = np.kron(x,x)
    swap = np.eye(4)[[0,2,1,3]]
    a = np.kron(U,I)@ket
    b = swap@np.kron(V,I)@swap@ket
    bright, dark = (a+b)/2, (a-b)/2
    p, q = (abs(np.vdot(ket,out))**2 for out in (bright,dark))
    lost = sum(np.linalg.norm(out-ket*np.vdot(ket,out))**2 for out in (bright,dark))
    assert np.isclose(p+q+lost,1)
    assert np.isclose(q,abs(np.vdot(x,(U-V)@x))**2/4)
    return np.array([p,q,lost])


def packets(model,center,n):
    # Factorized probability uniform in w and y, including the change dp/dy.
    nodes, weights = leggauss(n)
    amps, probs, weights2 = [], [], []
    for i,a in enumerate(nodes):
        for j,b in enumerate(nodes):
            w, y = 5+.1*a, center+.04*b
            U = block(model,w,y)
            amps.append(U[0,0])
            probs.append(abs(U[1,0])**2/2)  # one incoming direction
            weights2.append(weights[i]*weights[j]/4)
    return np.array(amps),np.array(weights2),np.dot(weights2,probs)


def table(model,n):
    a,u,p = packets(model,0.,n)
    b,v,q = packets(model,ETA,n)
    def flag(x,y):
        return u @ abs(x[:,None]-y[None,:])**2 @ v/4
    assert np.allclose(u,v)
    aa,bb,ab = flag(a,a),flag(b,b),flag(a,b)
    corrected = ab-(aa+bb)/2
    assert abs(corrected-abs(u@a-v@b)**2/4)<2e-15
    return np.array([p,q,aa,bb,ab,corrected])


def bound_mass(model,p):
    """Infer invariant mass of the pole below the open channels."""
    if model=='mass':
        p=0.
    def loop(n,w):
        hw = hypot(w,p)
        def kernel(u):
            m = n+u*u
            hm = hypot(m,p)
            density = (2/sqrt(pi) if n==2 else 2*u)*exp(-u*u)
            return density*(m/hm if model=='flux' else 1)*(hw+hm)/((w-m)*(w+m))
        return quad(kernel,0,np.inf,epsabs=1e-12,epsrel=1e-12)[0]
    return brentq(lambda w: 1-G**2*loop(2,w)*loop(3,w), .1, 1.99999)


def feedback(w,p):
    # Two independent evaluations of the mandatory second-order elastic term.
    h = hypot(w,p)
    for n in (2,3):
        def at(u,method):
            m = n+u*u
            hm = hypot(m,p)
            D = (w+m)/(h+hm)
            density = (2/sqrt(pi) if n==2 else 2*u)*exp(-u*u)
            if method:
                return density*(1-D*D)/(2*h)
            return density*p*p*(w+m)/(h*(h+hm)*(w*hm+m*h))
        a,b = [quad(at,0,np.inf,args=(j,),epsabs=1e-13,epsrel=1e-13)[0]
               for j in (0,1)]
        assert abs(a-b)<1e-13 and a>0
        print("intermediate channel, elastic correction per external density",n,a)


def finite_mass(order, p=3.75):
    """Independent finite mass matrices. Check bound pole and perturbative kernels."""
    nodes, weights = leggauss(order)
    u, du = 3*(nodes+1), 3*weights  # truncate the radial integral at u=6
    f = np.exp(-u**2/2)*np.sqrt(du)
    z = np.zeros(order)
    A = np.r_[f*sqrt(2/sqrt(pi)), z]
    B = np.r_[z, f*np.sqrt(2*u)]
    V = np.outer(A,B)+np.outer(B,A)
    m = np.r_[2+u**2, 3+u**2]
    h = np.hypot(m,p)
    def move(g):
        eig,Q = np.linalg.eigh(np.diag(m)+g*V)
        H = (Q*np.hypot(p,eig))@Q.T
        return H
    e = np.linalg.eigvalsh(move(G))[0]
    inferred = sqrt(e**2-p*p)
    # Compare moving bare and flux-dressed poles on the same grid.
    poles = []
    for scale in (np.ones_like(m),np.sqrt(m/h)):
        b = np.linalg.eigvalsh(np.diag(h)+G*scale[:,None]*V*scale)[0]
        poles.append(sqrt(b*b-p*p))
    den = h[:,None]+h
    first = V*(m[:,None]+m)/den
    second = (V@V-first@first)/den
    # Symmetric differences with Richardson cancellation.
    def dif(step):
        hi,lo = move(step),move(-step)
        return np.array([(hi-lo)/(2*step), (hi+lo-2*np.diag(h))/(2*step**2)])
    numeric = (4*dif(.01)-dif(.02))/3
    err = np.max(abs(numeric-[first,second]))
    assert err < 2e-8
    print("finite radial order, perturbative max error, inferred masses",
          order,err,*poles,inferred)
    return np.array([*poles,inferred])


def verify():
    feedback(5.,3.75)
    rest = bound_mass('mass',0.)
    check = []
    for model in ('bare','flux','mass'):
        moving = bound_mass(model,3.75)
        assert (moving < rest)==(model!='mass')
        print('bound invariant mass',model,rest,moving)
        check.append(moving)
    for order in (64,112):
        discrepancy = np.max(abs(finite_mass(order)-check))
        print("maximum pole error",discrepancy)
    assert discrepancy < 1e-8
    A,B = kinematics(0.),kinematics(ETA)
    assert np.allclose(B-A,[1.25,3.75])
    for w in (3.4,5.,7.):
        for p in (1.,3.75,9.):
            for n in (2,3):
                for dressed in (False,True):
                    a = correction(n,w,p,dressed)
                    assert (a < 0 if dressed else a > 0)
                    factor = 1. if dressed else hypot(w,p)/w
                    assert abs(factor*spectral(n,w)[1]+a-direct_pv(n,w,p,dressed))<2e-11
    print('model, sharp one-direction probabilities, bright (+,-,other), S defect')
    for model in ('cut','bare','flux','mass','phase'):
        U,V = (block(model,5.,y) for y in (0.,ETA))
        p,q = [abs(X[1,0])**2/2 for X in (U,V)]
        flags = compare(U,V,I[0])
        print(model,p,q,flags,np.linalg.norm(U-V))
        if model=='mass':
            assert np.allclose(U,V)
        elif model=='phase':
            assert abs(p-q)<1e-14 and flags[1]<1e-25
            x = np.array([1.,1.])/sqrt(2)
            mix = compare(U,V,x)
            assert abs(mix[1]-2*p)<1e-12
            print("phase test with coherent input",mix)
        else:
            assert abs(p-q)>1e-6 and flags[1]>1e-9
            if model=='cut':
                assert q==0
            else:
                # Diagonal inverse depends on PV, independently of g.
                for j,n in enumerate((2,3)):
                    rho = spectral(n,5.)[0]
                    f = 1. if model=='flux' else 1.25
                    delta = correction(n,5.,3.75,model=='flux')
                    test = 2j*pi*(np.linalg.inv(V-I)-np.linalg.inv(U-I))[j,j]*rho
                    assert abs(test-delta/f)<1e-12
        low,high = table(model,8),table(model,16)
        assert np.max(abs(low-high))<1e-11
        print("packet pA pB AA BB AB excess",high)
        assert high[2]>0
        assert (high[-1]>1e-9)==(model in ('cut','bare','flux'))
    # Two unresolved balanced rapidity offsets. The second setting removes aliasing.
    d=.3
    f=lambda y: .5+.3*np.cos(pi*y/(2*d))
    J=lambda y,s: (f(y-s)+f(y+s))/2
    for y in np.linspace(-2,2,37):
        assert abs(J(y,d)-.5)<1e-12 and abs(J(y-d,d)+J(y+d,d)-J(y,2*d)-f(y))<1e-12


if __name__=='__main__':
    np.set_printoptions(precision=11)
    verify()
