"""T87. Fit sharp moving scattering data and a bound pole, then test a band."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import dawsn, expi, erfcx, exp1
from scipy.optimize import linprog
from role_exchange import G, I, bound_mass, scattering, correction

P = 3.75
W = np.array([3.5,4.,5.,6.,7.])
E = np.hypot(W,P)
MB = bound_mass('mass',0.)
EB = np.hypot(MB,P)


def profile(u):
    return np.exp(1-1/np.maximum(1-u*u,1e-12))


def rest(n,m):
    t = np.atleast_1d(m)-n
    x = np.abs(t)
    assert np.min(x)>0
    if n==2:
        den = np.exp(-x)/np.sqrt(np.pi*x)
        hi = 2*dawsn(np.sqrt(x))/np.sqrt(x)
        lo = -np.sqrt(np.pi/x)*erfcx(np.sqrt(x))
    else:
        den = np.exp(-x)
        hi = den*expi(x)
        lo = -np.exp(x)*exp1(x)
    return np.where(t>0,hi-1j*np.pi*den,lo)


class Fit:
    """Positive density in lab energy, with independent smooth corrections."""
    background = .12
    width = .016

    def __init__(self,n,order):
        self.n = n
        u, wt = leggauss(order)
        self.u, self.weight = u, wt
        self.bump = profile(u)
        self.m = n+(3*(u+1))**2
        self.b = np.hypot(self.m,P)
        self.radial = 3*wt*np.exp(n-self.m)*(2/np.sqrt(np.pi) if n==2 else 6*(u+1))
        self.centers = np.r_[E,E-.065,E+.065,np.hypot(n+.3,P)]
        assert min(self.centers)-self.width>np.hypot(n,P)
        target = rest(n,np.r_[W,MB])
        heights = -(1-self.background)*target[:-1].imag/np.pi
        basis = self.bumps(np.r_[E,EB])
        rhs = target-self.baseline(np.r_[W,MB])-basis[:,:len(W)]@heights
        assert np.max(abs(rhs.imag))<1.e-11
        mat = basis[:,len(W):].real
        result = linprog(np.ones(mat.shape[1]), A_eq=mat, b_eq=rhs.real, bounds=(0,None))
        assert result.success
        self.coeff = np.r_[heights,result.x]
        assert self.coeff.min()>=0
        self.error = np.max(abs(self.loop(np.r_[W,MB])-target))
        assert self.error<1.e-9
        for w in W:
            check = self.background*(rest(n,w).real[0]+correction(n,w,P,True))
            assert abs(self.baseline([w])[0].real-check)<1e-10

    def baseline(self,mass):
        w = np.atleast_1d(mass)[:,None]
        den = self.b*(w*self.b+self.m*np.hypot(w,P))
        return self.background*(rest(self.n,mass)-P**2*((1/den)@self.radial))

    def bumps(self,energy):
        # Principal value with smooth subtraction.
        y = (np.atleast_1d(energy)[:,None]-self.centers)/self.width
        v = profile(y)
        logpart = np.log(np.maximum(abs(1+y),1e-300)/np.maximum(abs(1-y),1e-300))
        gap = y[...,None]-self.u
        ratio = (self.bump-v[...,None])/np.where(abs(gap)<1e-12,1.,gap)
        slope = 2*self.u*self.bump/(1-self.u**2)**2
        return np.where(abs(gap)<1e-12,slope,ratio)@self.weight + v*(logpart-1j*np.pi)

    def loop(self,mass):
        return self.baseline(mass)+self.bumps(np.hypot(mass,P))@self.coeff


def S(a,b):
    r,t = -a.imag/np.pi,-b.imag/np.pi
    assert min(r.min(),t.min())>0
    v = -2j*np.pi*G/(1-G**2*a*b)
    y = np.sqrt(r*t)
    ans = I + v[:,None,None]*np.array([[r*G*b,y],[y,t*G*a]]).transpose(2,0,1)
    assert np.max(abs(ans.conj().transpose(0,2,1)@ans-I))<1e-11
    return ans


def invariant(s):
    k = -2j*np.pi*np.linalg.inv(s-I)
    return k[:,0,0]*k[:,1,1]/abs(k[:,0,1])**2


def elastic_rebuild(s):
    a,d = s[:,0,0],s[:,1,1]
    det = a/d.conj()
    b = np.sqrt(1-abs(a)**2)
    return np.array([[a,b],[-det*b,d]]).transpose(2,0,1)


def trial(order,outer):
    A,B = (Fit(n,order) for n in (2,3))
    assert abs(1-G**2*A.loop(MB)[0]*B.loop(MB)[0])<1e-10
    at = S(A.loop(W),B.loop(W))
    err = np.max(abs(at-np.array([scattering('mass',w,P) for w in W])))
    assert err<1e-10
    print("order, max sharp S error, transform errors, heights",order,err,
          A.error,B.error,A.coeff.max(),B.coeff.max())
    u,wt = leggauss(outer)
    def packet(width):
        # Split at edges of all compact supports in range.
        points = np.r_[A.centers,B.centers]
        cm = np.sqrt((points[:,None]+np.array([-1,1])*A.width)**2-P**2).ravel()
        edges = np.unique(np.r_[5-width,cm[abs(cm-5)<width],5+width])
        weights = (np.diff(edges)[:,None]*wt/(4*width)).ravel()
        m = ((edges[:-1,None]+edges[1:,None]+np.diff(edges)[:,None]*u)/2).ravel()
        a,b = A.loop(m),B.loop(m)
        pred = S(rest(2,m),rest(3,m))
        actual = S(a,b)
        assert np.max(abs(invariant(actual)-G**2*a*b))<1e-9
        assert np.max(abs(invariant(elastic_rebuild(actual))-G**2*a*b))<1e-9
        minus = abs(actual[:,0,0]-pred[:,0,0])**2/4
        both = (minus+abs(actual[:,1,1]-pred[:,1,1])**2/4)/2
        return weights @ np.stack([minus,both,abs(pred[:,1,0])**2/2,
                                    abs(actual[:,1,0])**2/2],axis=1)
    values=np.array([packet(d) for d in (.001,.02,.2)])
    print('halfwidths .001 .02 .2, elastic minus (2, randomized), one-direction target and fit')
    print(values)
    assert np.all(values[:,0]>0)
    return values


if __name__=='__main__':
    np.set_printoptions(precision=11)
    a,b = trial(128,60),trial(216,110)
    print('quadrature change',np.max(abs(a-b)))
    assert np.max(abs(a-b))<2.e-8
