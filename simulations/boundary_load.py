"""T59. Static backreaction of normal-mode occupations on an infinite
3D massless scalar. Finite Dirichlet boxes for the paired quantum matter.
python3 check.py boundary_load
"""
from functools import lru_cache
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import svdvals
from scipy.special import ive
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh
from scipy.signal import fftconvolve

C = 9.0
mass2 = 9.0


@lru_cache(maxsize=10)
def green(nx, ny, order=384):
    """G(x,y,z) on the nonnegative octant, J=1. Heat integral on Z^3.
    Expand the three scaled Bessels at t>1e8 through second order.
    """
    tmax = 1.e8
    p, w = leggauss(order)
    width = (np.log(tmax)+32)/2
    t = np.exp(width*(p+1)-32)
    n = np.arange(max(nx, ny)+1)
    b = ive(n[:, None], 2*t)
    y = b[:ny+1]
    shape = (nx+1, ny+1, ny+1)
    core = (b[:nx+1]*(width*w*t)) @ (y[:, None, :]*y).reshape(-1, order).T
    a = -(4*n.astype(float)**2-1)/16
    c = a*(9-4*n**2)/32
    x, y, z = np.ogrid[:nx+1, :ny+1, :ny+1]
    u = a[x]+a[y]+a[z]
    v = c[x]+c[y]+c[z]+a[x]*a[y]+a[x]*a[z]+a[y]*a[z]
    tail = 2*(1+u/(3*tmax)+v/(5*tmax**2))/((4*np.pi)**1.5*np.sqrt(tmax))
    return core.reshape(shape)+tail


class Cloud:
    def __init__(self, m):
        n = 2*m+1
        N = n**3
        self.n, self.N, self.o = n, N, N//2
        ids = np.arange(N).reshape((n,)*3)
        self.coords = np.indices(ids.shape).reshape(3,-1)-m
        i, j = np.hstack([np.rollaxis(ids,k)[:-1].ravel() for k in range(3)]), \
               np.hstack([np.rollaxis(ids,k)[1:].ravel() for k in range(3)])
        self.i, self.j = i, j
        self.wall = 6-np.bincount(np.r_[i,j], minlength=N)
        a = abs(np.arange(1-n,n))
        self.G = green(2*m,2*m)[np.ix_(a,a,a)]
        self.source = np.eye(1, N, self.o).ravel()
        self.go = self.apply(self.source)
        self.maxdiag = self.go[self.o]
        self.guess = self.source.copy()

    def apply(self, source):
        return fftconvolve(source.reshape((self.n,)*3), self.G, mode='same').ravel()

    def mode(self, psi, trap, power=2., full=False):
        # The matrix R is the local square root. Gram matrix R.T R
        # gives squared boson frequencies. R itself defines fermion hopping.
        i, j, N = self.i, self.j, self.N
        p = psi**(power/2)
        t = p*p
        V = self.wall + mass2 + trap*self.source
        w = (t[i]+t[j])/2
        diag = V*t**2+t*np.bincount(np.r_[i,j], weights=np.r_[w,w], minlength=N)
        off = -w*p[i]*p[j]
        M = diags(diag)+coo_matrix((np.tile(off,2),(np.r_[i,j],np.r_[j,i])),shape=(N,N))
        vals, vecs = eigsh(M, k=1, which='SA', tol=2.e-13, v0=self.guess)
        s, u = np.sqrt(vals[0]), vecs[:,0]
        assert np.linalg.norm(M@u-s*s*u) < 1.e-9
        self.guess = u
        h = (p[i]*u[i]-p[j]*u[j])**2/2
        d = np.bincount(np.r_[i,j], weights=np.r_[h,h], minlength=N)+V*t*u*u
        grad = (power/2)*(s*u*u+t*d/s)/psi
        assert abs(psi@grad-power*s) < 2.e-10
        if full:
            I = np.eye(N)
            B = np.vstack([np.sqrt(w)[:,None]*(I[i]-I[j]),np.diag(np.sqrt(V*t))])
            R = B*p
            freq = np.sqrt(np.linalg.eigvalsh(M.toarray()))
            F = np.block([[np.zeros_like(I),R.T],[R,np.zeros((len(R),len(R)))]])
            spectrum = np.linalg.eigvalsh(F)
            np.testing.assert_allclose(spectrum[:N], -freq[::-1], atol=2.e-11, rtol=0)
            np.testing.assert_allclose(spectrum[-N:], freq, atol=2.e-11, rtol=0)
            assert abs(freq.sum()+spectrum[:N].sum()) < 2.e-10
            assert abs(svdvals(R)[-1]-s) < 1.e-11
            # One boson, a fermion promoted to a zero mode, or a
            # negative-to-positive promotion have the indicated costs.
            np.testing.assert_allclose([freq[0], -spectrum[N-1]+spectrum[N],
                                        spectrum[-N]-spectrum[N-1]], [s,s,2*s],
                                       atol=2.e-11,rtol=0)
        return s, grad

    def solve(self, trap, count, power=2., full=False):
        q0 = trap/(1+trap*self.maxdiag)
        base = 1-q0*self.go
        psi = base.copy()
        for _ in range(150):
            s, grad = self.mode(psi, trap, power)
            z = self.apply(count*grad/(2*C))
            y = base-z+q0*z[self.o]*self.go
            if np.max(abs(y-psi)) < 3.e-14:
                break
            psi = .4*psi+.6*y
        else:
            raise ArithmeticError('did not converge')
        s, grad = self.mode(psi, trap, power, full)
        q = trap*psi[self.o]*self.source+count*grad/(2*C)
        # Energy of the elastic field on the entire infinite lattice.
        W = C*q@self.apply(q)
        energy = W+C*trap*psi[self.o]**2+count*s
        error = energy-C*q.sum()
        assert np.max(abs(psi-1+self.apply(q))) < 3.e-12
        assert abs(error-(1-power/2)*count*s) < 1.e-9
        return energy, psi, q, s

    def axis(self, q, rmax):
        x,y,z = self.coords
        m = self.n//2
        G = green(rmax+m,m)
        return 1-np.array([q@G[abs(r-x),abs(y),abs(z)] for r in range(rmax+1)])


def main():
    np.testing.assert_allclose(green(520,7),green(520,7,512),atol=5.e-13,rtol=0)
    assert abs(green(1,1)[0,0,0]-.25273100985866)<1.e-12
    # Lowest mode remains separated in both tests. Positivity bound in T59.
    for trap in (5.,8.):
        t = 1/(1+trap*.252)
        s_upper = t*np.sqrt(3*(1+t*t)+(9+trap)*t*t)
        e = np.sqrt(2*s_upper*.253/C)
        assert 1/(1+trap*.253)>e and 3*(1-e)**2>s_upper
        last = None
        for radius in (1,2,4,6):
            box = Cloud(radius)
            data = [box.solve(trap,n,full=radius==1) for n in (0,1,2)]
            E = np.array([x[0] for x in data])
            assert np.all(np.diff(E)>0) and np.diff(E,2).item()<0
            print('trap, radius, energies, costs, central lapse, freq',
                  trap,radius,E,np.diff(E),[round(x[1][box.o]**2,8) for x in data],
                  [round(x[3],8) for x in data])
            if radius == 6:
                assert np.max(abs(last-E))<1.e-6
            last = E
        for n in (1,2):
            dq = data[n][2]-data[n-1][2]
            h = 1-box.axis(dq,512)
            ratios = [4*np.pi*C*r*h[r]/(E[n]-E[n-1]) for r in (8,32,128,512)]
            print('direct far ratios',ratios)
            assert abs(ratios[-1]-1)<3.e-6
        # Independent derivative check at one nonuniform profile.
        v = data[1][1]
        s, grad = box.mode(v,trap)
        step = 1.e-5
        h = step*box.source
        est = (box.mode(v+h,trap)[0]-box.mode(v-h,trap)[0])/(2*step)
        assert abs(est-grad[box.o])<2.e-8
        # Collapse of universality for an equally calibrated linear rate.
        E1, _, q, s = box.solve(trap,1,power=1.)
        print('linear rate defect, half frequency', E1-C*q.sum(), s/2)
        # A weak lossless link with edge lapse equal to the arithmetic
        # mean of the endpoint rates. Round trip measured at the far end.
        def ticks(q):
            N = box.axis(q,512)**2
            return 2*N[1:]*np.cumsum(2/(N[1:]+N[:-1]))
        shift = ticks(data[1][2])-ticks(data[0][2])
        pred = (E[1]-E[0])/(np.pi*C)
        print('radar slopes / expectation',
              [(shift[r-1]-shift[r//2-1])/np.log(2)/pred for r in [32,128,512]])
        def outer(q, R):
            N = box.axis(q,R)[R//2:]**2
            return 2*N[-1]*np.sum(2/(N[1:]+N[:-1]))
        ratios = [(outer(data[1][2],r)-outer(data[0][2],r))/(pred*(np.log(2)-.5))
                  for r in [32,128,512]]
        print('outer half trip / expectation',ratios)
        assert abs(ratios[-1]-1) < .005
        assert abs(shift[-1]-shift[255]) < abs(shift[31]-shift[15])


if __name__ == '__main__':
    main()
