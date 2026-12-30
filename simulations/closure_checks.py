"""Tests of the reduced determinant model. Python 3 + NumPy.
Units hbar = lambda = one, one physical tick takes unit evolution time.
Classical tests, a reduced quantum code, and a separate local closure test.
"""
import numpy as np
pi = np.pi

def check_decomposition():
    """A monotone profile with an embedding variation that fixes its endpoints.
    Start in the representative Theta = int [-(s w' + theta/2)dA + A v' dv/2].
    """
    u,wt = np.polynomial.legendre.leggauss(100)
    u,wt = (1+u)/2,wt/2
    A = 1+u+.04*np.sin(2*pi*u)
    B = 1+.08*pi*np.cos(2*pi*u)
    BB = -.16*pi**2*np.sin(2*pi*u)
    dA = np.sin(4*pi*u)+.3*u*(1-u)
    dB = 4*pi*np.cos(4*pi*u)+.3*(1-2*u)
    wp = .3*np.cos(3*u)
    v = np.sin(3*A)
    vr = 3*np.cos(3*A)
    dv_rel = np.cos(A**2)
    dv = dv_rel + vr*dA
    err = 0.
    for s in (.5,1,1.7):
        old = wt@(-(s*wp+B/(2*A))*dA+A*B*vr*dv/2)
        C = s*(BB-wp*B)-B**2/(2*A)+A*(B*vr)**2/2
        new = wt@(C/B*dA+B*A*vr*dv_rel/2)
        exact_shift = -s*(wt@(np.log(B)*dB))
        err = max(err,abs(new-old-exact_shift))
    assert err < 1.e-11
    print('Change of potential modulo exact variation, max error',err)

def check_clock():
    """A rate and polarized shape referred to area r. A nonuniform relabeling
    should preserve the reconstructed constraint at every point.
    """
    u = np.arange(1024)/1024
    r = 1+u+.08*np.sin(2*pi*u)
    b = 1+.16*pi*np.cos(2*pi*u)
    db = -.32*pi**2*np.sin(2*pi*u)
    worst = 0
    for s in (.3,1,1.8):
        for beta in (0.,.25,1.):
            for t in (0,.28,.84):
                z = np.zeros_like(r)
                j = np.zeros_like(r)
                for k,amp in [(1,.5),(2,-.35),(4,.07)]:
                    ang = 2*pi*k*(r-1)+(k+beta*k**3)*t
                    z += amp*np.sin(ang)
                    j += (2*pi*k)*amp*np.cos(ang)
                vr = (j-z/(2*r))/np.sqrt(r)
                wr = (r*vr**2-1/r)/(2*s)
                wu = wr*b+db/b
                C = s*(db-wu*b)-b*b/(2*r)+r*(b*vr)**2/2
                worst = max(worst,np.max(abs(C)))
    assert worst<1.e-11
    print('Reconstructed constraint, max error',worst)
    print('Frequency ratios for dispersion parameters 0, 1/4, 1',
          [(2+8*b)/(1+b) for b in (0,.25,1)])

def dressing(j,T):
    # Occupations S M1 M2 D1 D2 as five bits. Applied to arbitrary code states.
    U = np.zeros((32,32))
    for idx in range(32):
        s,m,n,d,e = map(int,format(idx,'05b'))
        if 1 <= j <= T-2:
            m,n = m^s,n^s
        if 2 <= j <= T-3:
            d,e = d^m,e^n
        U[16*s+8*m+4*n+2*d+e, idx] = 1
    return U

def build_clock(T, eta):
    # Returns just the Hamiltonian. Verification below uses its exponential.
    W = np.zeros((32*T,32*T))
    for j in range(T):
        W[32*j:32*(j+1),32*j:32*(j+1)] = dressing(j,T)
    k = np.arange(T)
    F = np.exp(2j*pi*np.outer(k,k)/T)/np.sqrt(T)
    Hc = (F*(2*pi*k/T))@F.conj().T
    S = np.diag(np.repeat([0.,1.],16))
    return W@np.kron(Hc,np.eye(32))@W.T+eta*np.kron(np.eye(T),S)

def verify_writer(T=8):
    out=[]
    worst=0.
    for eta in (0,pi/(T-1)):
        H=build_clock(T,eta)
        assert np.allclose(H,H.conj().T)
        E,V=np.linalg.eigh(H)
        assert E.min()>-1.e-11
        step=(V*np.exp(-1j*E))@V.conj().T
        states=np.eye(32*T,dtype=complex)[:,[0,16]]
        for j in range(T):
            for b in [0,1]:
                i=32*j+16*b+12*b*(1<=j<=T-2)+3*b*(2<=j<=T-3)
                target=np.eye(1,32*T,k=i)[0]*np.exp(-1j*eta*j*b)
                worst=max(worst,np.linalg.norm(states[:,b]-target))
            if j<T-1:
                states=step@states
        phi=states.sum(axis=1)/np.sqrt(2.)
        plus=(phi[32*j]+phi[32*j+16])/np.sqrt(2.)
        out.append(abs(plus)**2)
    assert worst<1.e-11 and np.allclose(out,[1,0])
    print('Clock, copy, read and uncompute, max state error',worst)
    print('Source + probability after uncompute',np.array(out))

def verify_internal_detector(T=8):
    # Conjugate the entire Hamiltonian by a readout at the terminal clock
    # value only. Relative-phase test, source prepared in |+>.
    Y=np.eye(32*T,dtype=complex)
    had=np.array([[1,1],[1,-1]])/np.sqrt(2.)
    Y[-32:,-32:]=dressing(2,T)@np.kron(had,np.eye(16))
    p=[]
    for eta in (0,pi/(2*(T-1)),pi/(T-1)):
        H=Y@build_clock(T,eta)@Y.conj().T
        E,V=np.linalg.eigh(H)
        assert E.min()>-1.e-11
        psi0=np.zeros(32*T,complex)
        psi0[0]=psi0[16]=1/np.sqrt(2.)
        final=V@(np.exp(-1j*(T-1)*E)*(V.conj().T@psi0))
        # Both detectors 0 for +, both detectors 1 for -.
        assert np.isclose(abs(final[-32])**2+abs(final[-1])**2,1.)
        p.append(abs(final[-32])**2)
    assert np.allclose(p,[1,.5,0])
    print('Internal detectors both say +',np.array(p))

def check_backreaction():
    """Unprojected quadratic products, with sufficient oscillator headroom.
    Use an interval of length 2*pi, so k is an integer.
    """
    a=np.diag(np.sqrt(np.arange(1.,7.)),1)
    q=(a+a.T)/np.sqrt(2)
    p=(a-a.T)/(1j*np.sqrt(2))
    worst=0.
    for s in (.5,1,1.5):
        for k in range(1,7):
            for r in (1.,1.32,2.4):
                c=np.sqrt(2/(2*pi*k))
                sn,cs=np.sin(k*(r-1)),np.cos(k*(r-1))
                z=c*(q*cs+p*sn)
                j=c*k*(-q*sn+p*cs)
                B=j-z/(2*r)
                dw=(B@B-np.eye(len(q))/r)/(2*s)
                expected=(k*k+.25/r**2)/(s*2*pi*k)
                worst=max(worst,abs(dw[1,1]-dw[0,0]-expected))
    assert worst<1.e-11
    print('Change in log clock rate derivative per occupation, max error',worst)

def closure_check():
    # Periodic smooth profiles. Finite spectra below the sampling limit.
    n=512
    r=2*pi*np.arange(n)/n
    k=np.fft.fftfreq(n)*n
    D=lambda x: np.fft.ifft(1j*k*np.fft.fft(x)).real
    I=lambda x:2*pi*x.mean()
    J=.7*np.sin(r)-.3*np.cos(2*r)
    v=1.2+.1*np.cos(r)
    N,M=np.sin(3*r),np.cos(3*r)
    W=v*(N*D(M)-M*D(N))
    for beta in (0,.05):
        h=(v*J**2+beta*D(J)**2)/2
        F=lambda x:v*x*J-beta*D(x*D(J))
        diff=I(F(N)*D(F(M)))-I(W*h)
        print('Local bracket residual at beta =',beta,':',diff)
        assert (abs(diff)<1.e-10) if beta==0 else (abs(diff)>1.e-3)

if __name__=='__main__':
    check_decomposition()
    check_clock()
    verify_writer()
    verify_internal_detector()
    check_backreaction()
    closure_check()
