"""T88. One local parent, two T84 guides. Units and resolvents of local_clock.
No externally selected arrival time enters the stationary comparison.
"""
from math import factorial, pi
import numpy as np
from numpy.polynomial.legendre import leggauss
from local_clock import Contact, head, U

CENTER, WIDTH = 2.9625, .0125
DELAY = pi/.93


def chart(P,E,n,m,tau=0.,distances=()):
    """Even exit normalization and the two launch kernels, with optional Fourier terms."""
    op = Contact(True,n)
    # q is the loaded momentum in each arm. Only the right-moving L root
    # and left-moving R root contribute to the separated limit.
    assert np.all(op.den(np.zeros_like(E), E-head(P))>0)
    lo = np.zeros(E.shape+(2,))
    hi = lo+.6
    directions = np.array([1.,-1.])
    for _ in range(48):
        x = (lo+hi)/2
        pos = op.den(x*directions,E[...,None]-head(P[...,None]-x*directions))>0
        lo, hi = np.where(pos,x,lo), np.where(pos,hi,x)
    r = x*directions
    z = r+1.e-15j
    slope = op.den(z,E[...,None]-head(P[...,None]-z)).imag/1.e-15
    assert np.all(slope*directions < 0)
    w = 1/abs(slope)
    q = 2*pi*(np.arange(m)+.307)/m-pi
    x = E[...,None]-head(P[...,None]-q)
    raw = np.concatenate([1/op.den(q,a) for a in np.array_split(x,8)])
    cot = .5/np.tan(.5*(q-r[...,None]))/slope[...,None]
    g = (raw-cot.sum(axis=-2)).mean(axis=-1)-.5j*w.sum(axis=-1)
    j = -1j/np.sqrt((.045*np.cos(P/2))**2-(E-2.945)**2)
    rho = -j.imag/pi
    norm = U*np.sqrt(rho)/(1-U**2*g*j)
    angles = np.stack([r[...,0]-P,-r[...,1]],axis=-1)
    e1 = head(P[...,None]-r)
    e1[...,0] = E-e1[...,0]
    direct = -1j*w*np.exp(-1j*tau*e1)
    tails = {}
    if distances:
        arm = np.stack([x,E[...,None]-x],axis=-2)
        at = np.stack([E[...,None]-head(P[...,None]-r),head(P[...,None]-r)],axis=-2)
        smooth = raw[...,None,:]*np.exp(-1j*tau*arm) - np.einsum(
            '...jr,...rm->...jm', np.exp(-1j*tau*at), cot)
        for d in distances:
            b = np.einsum('...jm,jm->...j',smooth,np.exp(1j*d*directions[:,None]*q))/m
            b[...,0] *= np.exp(-1j*P*d)
            tails[d] = b
    return norm,angles,direct,tails,rho


def grid(p,order):
    v,ve = leggauss(order)
    u,up = leggauss(2*order)
    P,E = np.meshgrid(p*u,CENTER+WIDTH*v,indexing='ij')
    return P,E,p/(2*pi)*WIDTH*np.outer(up,ve)


def compare(order,n,m,distances):
    P,E,measure = grid(.1,order)
    norm,angles,direct,tails,_ = chart(P,E,n,m,distances=distances)
    result = []
    for d in distances:
        a = np.exp(1j*d*angles)*direct
        def scores(b):
            return np.array([np.sum(measure*abs(norm*(b[...,0]+s*b[...,1])/2)**2)
                             for s in (1,-1)])
        result.append([*scores(a+tails[d]),*scores(a)])
    return np.array(result)


def clicks(d,order=16,n=48,m=307):
    """Delay 0 vs pi/.93. Both use exactly the same outgoing packet."""
    P,E,measure = grid(1/d,order)
    rates, modes = [],[]
    for tau in (0.,DELAY):
        norm,angles,direct,tails,rho = chart(P,E,n,m,tau,(d,))
        a = np.exp(1j*d*angles)*direct+tails[d]
        envelope = (1-((E-CENTER)/WIDTH)**2)**2
        mode = envelope*np.exp(1j*d*(-P/2+4.3*(E-CENTER)))/np.sqrt(rho)
        mode /= np.sqrt(np.sum(measure*abs(mode)**2))
        amp = [norm*(a[...,0]+s*a[...,1])/2 for s in (1,-1)]
        rates.append([np.sum(measure*abs(b)**2) for b in amp])
        modes.append([abs(np.sum(measure*mode.conj()*b))**2 for b in amp])
    return np.array([rates,modes])


def crossover():
    """Check the static generator on a small periodic bare-tag control."""
    from scipy.linalg import expm
    length = 6
    size = length**2
    h = np.zeros((4*size+1,4*size+1))
    def idx(j,x,y):
        return j*size+(x % length)*length+y % length
    for j in range(4):
        for x in range(length):
            for y in range(length):
                s = idx(j,x,y)
                h[s,s] = 3.93 if j < 2 else 2.945
                for a,b in ((1,0),(0,1),(-1,0),(0,-1)):
                    h[s,idx(j,x+a,y+b)] = -.25 if j < 2 else -.01125
                if x==y and j<2:
                    for k in range(2):
                        z = idx(k+2,x,y)
                        h[s,z] = h[z,s] = U*(-1)**(k*j)/np.sqrt(2)
    parent = np.eye(len(h))[-1]
    src = np.zeros_like(parent)
    for j in range(2):
        src[idx(j,0,2)] = 1/np.sqrt(2)
    v = src-parent
    launch = np.eye(len(h))-np.outer(v,v)
    fixed = launch@h@launch
    assert np.allclose(launch@parent,src)
    out = expm(-20j*fixed)@parent
    assert np.allclose(out,launch@expm(-20j*h)@src)
    arms = [np.linalg.norm(out[j*size:(j+1)*size])**2 for j in (2,3)]
    assert 0 < arms[0] < 1 and arms[1] < 1.e-24
    print('bare finite control signed occupation at t=20',arms)


def verify():
    crossover()
    op = Contact(True,8192)
    for q,e,sign in ((.1,2.95-head(.2),1),(.6,1.975,-1),(.1,1.90,-1)):
        assert sign*op.den(q,e) > .03
    distances = (1,4,12,24,48,96,192)
    r = compare(16,56,503,distances)
    err = np.max(abs(r-compare(10,32,311,distances)))
    print('broad acceptance, grid change',err)
    assert err < 1.e-10
    for d,x in zip(distances,r):
        print('D, finite +/-, propagating +/-, miss',d,x,1-sum(x[:2]))
    assert np.max(abs(r[0,:2]-r[0,2:])) > 1.e-6
    assert np.max(abs(r[-1,:2]-r[-1,2:])) < 1.e-10
    assert r[-1,1] > r[-1,0] > 0
    d = 96
    y = clicks(d)
    err = np.max(abs(y-clicks(d,10,36,233)))
    assert err < 1.e-10 and np.all(y[0]>=y[1])
    print('narrow window and coherent packet, grid change',err)
    for t in y:
        print('plus, minus, missed for both delays',np.column_stack((t,1-t.sum(axis=1))))
        print('conditional accuracy, mean yield, best success with misses',
              np.trace(t)/t.sum(),t.sum()/2,(np.trace(t)+1-min(t.sum(axis=1)))/2)
    assert y[1,0,1]<1.e-18 and np.trace(y[0])>.997*y[0].sum()
    patch = (5*DELAY)**65/factorial(65)
    rem = DELAY*(.5*DELAY)**d/factorial(d)
    limit = U*(32/(3*np.sqrt(3)))/WIDTH/np.sqrt(
        WIDTH*pi*np.sqrt((.045*np.cos(.05))**2-.03**2)*256/315)
    assert limit<2111 and patch<8.e-12 and rem<3.e-128
    print('patch norm, omitted propagator term, Cook numerator, bound at t=1e9',
          patch,rem,limit,limit/(1.e9-4.3*d))


if __name__=='__main__':
    verify()
