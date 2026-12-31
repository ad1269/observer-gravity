"""T69. Neutral Maxwell modes, boundary control and energy exchange. hbar=1."""
from math import ceil, exp, sqrt
import numpy as np
from scipy.linalg import eigh_tridiagonal, expm
from scipy.optimize import brentq


def ladder(n):
    # Oriented plaquette cycles. Private rungs at either end, shared rungs inside.
    C = np.zeros((n,3*n+1))
    for j in range(n):
        C[j,[j,j+1,n+1+j,2*n+1+j]] = [1,-1,1,-1]
    K = C @ C.T
    assert np.array_equal(K,np.diag(np.full(n,4))-np.eye(n,k=1)-np.eye(n,k=-1))
    return K


def hidden():
    # Neutral n-dependent displacement of the first circulation, measured at the last rung.
    n, alpha, U, omega = 6, .375, .5, 1.
    K = ladder(n)
    a = alpha*np.eye(n)[0]
    assert abs(.5*a@K@a-2*alpha**2)<1.e-13
    assert U>2*alpha**2
    state = np.linspace(-.2,.3,2*n)
    def energy(m, y):
        x,v = np.split(y,2)
        return .5*(x@K@x + v@v)+m*a@K@x+U*m*m+omega*m

    def evolve(m,y,drive,dt):
        # Common external last-rung force via additional electric coupling.
        op = np.zeros((2*n+1,2*n+1))
        op[:n,n:-1] = np.eye(n)
        op[n:-1,:n] = -K
        op[n:-1,-1] = -m*K@a
        op[-2,-1] += drive
        return (expm(dt*op)@np.r_[y,1])[:-1]

    ref, shifted = state, state-np.r_[a,np.zeros(n)]
    for h,t in [(0.,.2),(.9,3.),(-1.,4.7),(.3,13.)]:
        ref,shifted = evolve(0,ref,h,t),evolve(1,shifted,h,t)
        np.testing.assert_allclose(ref-shifted,np.r_[a,np.zeros(n)],atol=5.e-12)
        assert abs(energy(1,shifted)-energy(0,ref)-(omega+U-2*alpha**2))<1.e-11
    print("all-time shifted neutral gap",omega+U-2*alpha**2)


def defect(n, v=2., gain=.02):
    # Sites 0..n, site 0 is the neutral oscillator, 1..n are loop variables.
    diag = np.full(n+1,4.)
    diag[0] += v
    lam, P = eigh_tridiagonal(diag,-np.ones(n),lapack_driver="stev")
    w = np.sqrt(lam)
    b = P[-1]
    assert lam[-2]<6<lam[-1]
    r = brentq(lambda t: v*t-1-t**(2*n+3)*(v-t), .5, .85, xtol=1e-15)
    # v*r*(1-r^(2n+2)) = 1-r^(2n+4)
    j = np.arange(n+1)
    vec = (-r)**j*(1-r**(2*(n+1-j)))
    vec /= np.linalg.norm(vec)
    assert abs(lam[-1]-(4+r+1/r))<2e-13
    assert abs(abs(vec[-1]/b[-1])-1)<1.e-7
    # Exact forced-oscillator formula. Modulate one qubit arm by gain cos(w_* t).
    T = 4*sqrt(w[-1])/(gain*abs(b[-1]))
    def integral(delta):
        return T*np.exp(1j*delta*T/2)*np.sinc(delta*T/(2*np.pi))
    disp = -.5j*gain*b*(integral(w-w[-1])+integral(w+w[-1]))/np.sqrt(2*w)
    contrast = abs(disp[-1])**2*np.exp(-np.linalg.norm(disp)**2/2)/2
    early = (1+sqrt(3))*abs(b[-1])*gain*n/sqrt(2*w[-1])
    print("n, end weight amplitude, exponential prefactor, T, contrast, early bound",
          n,abs(b[-1]),abs(b[-1])*v**n,T,contrast,early)
    assert .365<contrast<=1/exp(1)+1.e-13
    if n>10:
        assert abs(abs(b[-1])*v**n-(1-v**(-2))**1.5)<1.e-5
    return T


def controls():
    # Equal-frequency twin neutral modes. One exactly antisymmetric, hence dark.
    n = 7
    K = np.zeros((n+2,n+2))
    K[2:,2:] = ladder(n)
    K[:2,:2] = 4*np.eye(2)
    K[2,:2] = K[:2,2] = -1/sqrt(2)
    dark = np.r_[1,-1,np.zeros(n)]
    np.testing.assert_allclose(K@dark,4*dark,atol=1.e-14)
    assert np.linalg.eigvalsh(K)[0]>0 and dark[-1]==0
    for n in [4,8,16,32]:
        lam,P = eigh_tridiagonal(np.full(n+1,4.),-np.ones(n))
        np.testing.assert_allclose(abs(P[-1,-1]),sqrt(2/(n+2))*np.sin(np.pi/(n+2)),
                                   rtol=1e-10)
        assert min(abs(P[-1]))>1/(n+2)**1.5
    # Isolated residual charge in d=3. Exact shell energy bound in T69.
    for copies in [10,100,1000,10000]:
        ratio = sqrt(2)
        m = ceil(copies*ratio)-1
        assert 0 < copies*ratio-m <= 1
        r = copies
        reciprocal = sum(1/(6*(2*j+1)**2) for j in range(r,2*r))
        assert m*m*reciprocal/2 >= m*m/(192*r)
        print("copies, energy remainder, compensating shell cost lower bound",
              copies,copies*ratio-m,m*m*reciprocal/2)


if __name__=="__main__":
    hidden()
    times = [defect(n) for n in [4,8,12,16,20,24,28]]
    assert abs(times[-1]/times[-2]-16)<1.e-5
    controls()
