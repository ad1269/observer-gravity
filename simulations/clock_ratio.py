"""T98. Infer hop length from a single transported exchange via two home flags.
Checks analytical coefficients against direct propagation in the loaded sector.
"""
from math import comb
import numpy as np
from scipy.special import roots_laguerre
from current_witness import loaded, gain, ready, I
from moving_exchange import storage

h=storage(.7,.175,.14)

def leading(H,w,r):
    # Rows are rail slots; retain field amplitudes until projection.
    v=w
    for q in range(r):
        assert np.linalg.norm(v.reshape(8,16,3)[4])<1.e-13
        v=H@v
    v=v.reshape(8,16,3)
    assert np.max(abs(v[4,:,1:]))<1.e-12
    stop=comb(2*r,r)*np.linalg.norm(v[4])**2
    bv=(H@v.ravel()).reshape(8,16,3)[4,:,1]
    joint=comb(2*r+2,r+1)*np.linalg.norm(bv)**2
    clock=2*np.linalg.norm((H@w).reshape(8,16,3)[0,:,1])**2
    assert abs(clock-2*h[0,1]**2*(1+gain**2))<1.e-13
    return joint/stop/clock,stop,joint


def series(H,w,lam,terms=64):
    # Expand the Poisson average in powers of the commutator. Resolve
    # very small probabilities by projecting each state vector first.
    E=np.linalg.eigvalsh(H)
    width=E[-1]-E[0]
    assert width/lam<.6
    U=(H-I(len(H))*E.mean())/lam
    vs=[w]
    for k in range(terms):
        vs.append(U@vs[-1])
    vs=np.array(vs).reshape(terms+1,8,16,3)[:,[0,4]]
    out=np.zeros((2,3))
    for n in range(0,terms+1,2):
        for q in range(n+1):
            out+=float((-1)**(q+n//2)*comb(n,q))*(vs[n-q]*vs[q]).sum(axis=1)
    return out, (width/lam)**(terms+1)/(1-width/lam)


def quadrature(H,w,lam):
    E,Q=np.linalg.eigh(H)
    x,b=roots_laguerre(100)
    out=Q@((Q.T@w)[:,None]*np.exp(-1j*np.outer(E,x/lam)))
    return ((abs(out)**2)@b).reshape(8,16,3)[[0,4]].sum(axis=1)


def read(out):
    p,q=out
    return (q[1]*sum(p)/(p[1]*sum(q)),sum(q),q[1])


def near(xi):
    a,b=(1+xi)**6,(1-xi)**6
    m=2*(1+xi**2)
    return 28*(a*(1+gain)**2+b*(1-gain)**2+m)/((a+b+m)*(1+gain**2))


def run():
    print('near and far bounds, ratio, return, return & B')
    for target in (1,2):
        r=2*target+1
        lo,hi=(r+1)*(2*r+1)*np.array([(1-gain)**2,(1+gain)**2])/(1+gain**2)
        print(target,lo,hi)
        assert (hi<35 if target==1 else lo>50)
        for xi in (0.,gain,.35):
            H,_,_=loaded(h,gain*h,target=target,hop_gain=xi)
            w=ready(8,I(3)[0])
            ratio,T,B=leading(H,w,r)
            print('xi, limiting ratio, leading coefficients',xi,ratio,T,B)
            assert lo<=ratio<=hi
            if target==1:
                assert abs(near(xi)-ratio)<1.e-10
            for lam in (1.,10.,40.,100.,1000.):
                p=quadrature(H,w,lam) if lam>=10. else None
                if lam<40.:
                    if lam in (1.,10.):
                        from return_clock import project
                        quad=p
                        E,Q=np.linalg.eigh(H)
                        rho=project(Q.T@w)/(1+1j*(E[:,None]-E[None,:])/lam)
                        p=np.diag(Q@rho@Q.T).real.reshape(8,16,3)[[0,4]].sum(axis=1)
                        if quad is not None:
                            assert np.max(abs(quad-p))<1.e-12 and abs(read(quad)[0]-read(p)[0])<1.e-4
                    print(lam,read(p))
                    continue
                s,bound=series(H,w,lam)
                assert bound<1.e-8*s[1,1]
                R,P,B1=read(s)
                print(lam,R,P,B1,'tail',bound)
                assert abs(p-s).max()<1.e-12
                if lam==40.:
                    assert abs(R-read(p)[0])<.0001
                if lam==1000.:
                    assert abs(R/ratio-1)<.0001
                    assert abs(P*lam**(2*r)/T-1)<.0002
                    assert abs(B1*lam**(2*r+2)/B-1)<.0002
    print('matched and zero kinetic gains predict',near(gain),near(0.))
    assert np.all(np.diff([near(x) for x in np.linspace(0,1,101)])>0)

if __name__=='__main__':
    run()
