"""T75. Translation invariant junction, P=0. Infinite line integrals
and independent finite resolvents. Energies include the head's unit gap.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.sparse import bmat, diags, csr_matrix, eye, kron
from scipy.sparse.linalg import eigsh

A,B,C,U,G = .75,1.,1.25,.25,1.65
GAP = .25


def band(t,x):
    return 1+2*t*(1-np.cos(x))


def resolvents(E,t,a,b,gap):
    # Single: relative momentum k, head momentum -k.
    r = t+U
    y = E-2-2*r
    disc = y*y-4*r*r
    s = np.sign(y)/np.sqrt(disc) if disc>0 else -1j/np.sqrt(-disc)
    # Pair: average over the first daughter's momentum. Integrate
    # the second momentum exactly by adding hopping phasors.
    c = E-3-gap-2*(a+b+U)
    roots = np.roots([4*a*a,4*a*c-8*b*U,c*c-4*(b*b+U*U)])
    cuts = [0.] + sorted(np.arccos(x.real) for x in roots
                         if abs(x.imag)<1e-12 and -1<x.real<1) + [np.pi]
    p = 0j
    for lo,hi in zip(cuts,cuts[1:]):
        def integrand(z):
            k = lo + (hi-lo)*np.sin(z)**2
            x = np.cos(k)
            d = (c+2*a*x)**2-4*(b*b+U*U+2*b*U*x)
            phase = np.sign(c+2*a*x) if d>0 else -1j
            return (hi-lo)*np.sin(2*z)*phase/(np.pi*np.sqrt(abs(d)))
        p += quad(integrand,0,np.pi/2,complex_func=True,epsabs=2e-9,epsrel=2e-9)[0]
    return complex(s),p


def probability(E,t,a,b,gap):
    s,p = resolvents(E,t,a,b,gap)
    return 2*G**2*s.imag*p.imag/abs(1-G**2*s*p)**2  # one incident direction


def bound(gap):
    def secular(E):
        s,p = resolvents(E,C,A,B,gap)
        return (1-G**2*s*p).real
    top = 3+gap+4*(A+B)
    return brentq(secular,-5,2-1e-9),brentq(secular,top+1e-8,top+10)

def finite(N):
    # Periodic relative positions with common shift when the head hops.
    R = csr_matrix((np.ones(N),((np.arange(N)+1)%N,np.arange(N))),shape=(N,N))
    I = eye(N)
    s = (2+2*(C+U))*I-(C+U)*(R+R.T)
    p = ((3+GAP+2*(A+B+U))*eye(N*N) - A*kron(R+R.T,I)
         - B*kron(I,R+R.T) - U*(kron(R,R)+kron(R.T,R.T)))
    V = csr_matrix(([G],([0],[0])),shape=(N,N*N))
    H = bmat([[s,V],[V.T,p]],format='csr')
    k = 2*np.pi*np.arange(N)/N
    # Check phase and correlated hopping conventions in both free blocks.
    u = np.exp(1j*k[2]*np.arange(N))
    v = np.exp(1j*k[7]*np.arange(N))
    eps = band(A,k[2])+band(B,k[7])+band(U,k[2]+k[7])+GAP
    assert np.linalg.norm(p@np.kron(u,v)-eps*np.kron(u,v))<1e-10
    assert np.linalg.norm(s@u-(band(C,k[2])+band(U,k[2]))*u)<1e-10
    E,w = eigsh(H,1,which='SA',v0=np.ones(N+N*N),tol=1e-12)
    assert np.linalg.norm(H@w-w*E)<2e-10
    return E[0],float(np.linalg.norm(w[N:])**2)


def current():
    for sign in (-1,1):
        def j(t,k):
            return band(t,k)*2*t*np.sin(k)
        q = sign*np.pi/3
        assert abs(band(A,q)+band(B,-q)+band(U,0)+GAP-5)<1e-13
        assert abs(band(C,np.pi/2)+band(U,-np.pi/2)-5)<1e-13
        value = j(A,q)+j(B,-q)
        print("mirror",q,value)
        assert abs(value+sign*11*np.sqrt(3)/16)<1e-13
    # Fixed head momentum clock, equal versus repaired inverse curvature.
    for k in (.2,.1,.05,.025):
        for u1 in (U,U/(1+GAP)):
            e0,e1 = band(U,k),band(u1,k)+GAP
            residual = (e1-e0)*(e1+e0)-GAP*(2+GAP)
            print("k u1 squared-gap defect",k,u1,residual)
            if u1==U:
                assert .12*k*k < residual < .13*k*k
            else:
                assert abs(residual)<.024*k**4


if __name__ == '__main__':
    current()
    for gap in (GAP,1.4):
        for t,a,b in ((A,B,C),(B,A,C),(C,A,B)):
            threshold = 3+gap
            assert probability(threshold-.15,t,a,b,gap)==0
            P = probability(threshold+.15,t,a,b,gap)
            print("t, onset, one-sided P at onset+.15",t,threshold,P)
            assert 0<P<.5
        print("E=5 C and outer poles",gap,probability(5,C,A,B,gap),bound(gap))
    assert abs(probability(5,C,A,B,GAP)-.324840093)<1e-8
    lo,hi = bound(GAP)
    assert lo<2 and hi>10.25
    for N in (32,64,128):
        val,weight = finite(N)
        print("N, E_low, pair weight",N,val,weight)
        assert 0<weight<1
    assert abs(val-lo)<1e-9
