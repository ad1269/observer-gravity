"""T76-77. Conditional clock and parity marks in open boxes. No RNG."""
import os
import numpy as np
from scipy.sparse import csr_matrix, diags, eye, kron, bmat
from scipy.special import jv
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import eigh_tridiagonal

T = (.75, 1., 1.25)
U, G = .25, 1.65
DELAY = 6.
OMEGA = np.pi/(2*DELAY)


def chain(L,t):
    return diags([-t, 1+2*t, -t], [-1,0,1], shape=(L,L), format='csr')


def evolve(A,psi,stop):
    if os.environ.get("JUNCTION_EXPM") == "1":
        return expm_multiply(-1j*stop*A,psi)
    # Gershgorin radius about the midpoint. Chebyshev tail bounded by
    # 2 sum_n (z/2)^n / n! for n > order, z = stop*scale.
    d = A.diagonal()
    w = np.asarray(abs(A).sum(axis=1)).ravel()-abs(d)
    lo,hi = (d-w).min(),(d+w).max()
    mid,scale = (lo+hi)/2,(hi-lo)/2
    z = stop*scale
    order = int(1.6*z)+45
    from math import lgamma, log
    assert (order+1)*log(z/2)-lgamma(order+2)<-38
    B = (A-mid*eye(len(psi),format='csr'))*(1/scale)
    n = np.arange(order+1)
    coeff = 2*(-1j)**n*jv(n,z)
    a,b = psi,B@psi
    out = .5*coeff[0]*a + coeff[1]*b
    for c in coeff[2:]:
        a,b = b,2*(B@b)-a
        out += c*b
    return np.exp(-1j*stop*mid)*out


def run(i, gap, late, radius, stop, half=5):
    x = np.arange(-radius,radius+1)
    L, H = len(x), 2*half+1
    h = np.arange(-half,half+1)
    a, b = [t for j,t in enumerate(T) if j != i]
    t = T[i]
    I, J = eye(L), eye(H)
    def kr(A,B):
        return kron(A,B,format='csr')
    D = chain(H,U)
    single = kr(D,I)+kr(J,chain(L,t))
    pair = kr(D,eye(L*L))+kr(J,kr(chain(L,a),I)+kr(I,chain(L,b)))
    col = np.arange(H)*L+h+radius
    row = col*L+h+radius
    n = H*L
    v = csr_matrix((np.full(H,G),(row,col)),shape=(n*L,n))
    # Unknown delay encoded without a time-dependent source.
    head = np.cos(np.pi*h/(H+1))
    packet = np.exp(-.25*((x+16)/2.3)**2 + 1j*np.pi*x/2)
    packet /= np.linalg.norm(packet)
    if late:
        ev, W = eigh_tridiagonal(np.full(L,1+2*t),np.full(L-1,-t))
        packet = W@(np.exp(1j*DELAY*ev)*(W.T@packet))
    lost = np.linalg.norm(packet[x>-7])**2
    packet[x>-7] = 0.
    psi = np.zeros(n*(L+1),complex)
    psi[:n] = np.kron(head,packet)
    psi /= np.linalg.norm(psi)
    pair_right = (x[:,None]>=-2)&(x[None,:]>=-2)
    branches = []
    for shift in (-OMEGA,OMEGA,0.):
        A = bmat([[single+shift*eye(n),v.T],[v,pair+gap*eye(n*L)]],format='csr')
        out = evolve(A,psi,stop)
        assert abs(np.vdot(out,out)-1)<2e-11
        assert abs(np.vdot(out,A@out)-np.vdot(psi,A@psi))<2e-10
        branches.append(out)

    off = branches.pop()
    code = np.array(branches).T/np.sqrt(2)
    prob = np.sum(abs(code)**2,axis=1)
    split = prob[n:].sum()
    off_split = np.linalg.norm(off[n:])**2
    rho = code[n:].T @ code[n:].conj()/split
    # Fidelity with pure clock-off mechanics keeping identical parity marks.
    F = np.linalg.norm(off.conj()@code)**2
    p1 = prob[:n].reshape(H,L)
    p2 = prob[n:].reshape(H,L,L)
    left = p1[:,x<=-7].sum()
    transmitted = p1[:,x>=-2].sum()
    marked_pair = p2[h>=-2][:,pair_right].sum()
    # Both records on the same trial. Every charged endpoint past
    # the marked interval implies that each of its five meters fired.
    both = code[n:].reshape(H,L,L,2)[h>=-2][:,pair_right,:].reshape(-1,2)
    joint = both.T@both.conj()
    assert abs(np.trace(joint)-marked_pair)<1e-11
    unresolved = 1-split-left-transmitted
    wall = p1[:,[0,-1]].sum()+p2[:,[0,-1],:].sum()+p2[:,:,[0,-1]].sum()
    vals = [split,off_split,left,transmitted,unresolved,marked_pair,F,abs(2*rho[0,1]),np.angle(rho[0,1]),lost,wall]
    print("AC"[i//2],gap,int(late),radius,stop,*("%.7g"%v for v in vals),flush=True)
    return split,rho,vals,joint


def compare(i=2,gap=.25,radius=55,stop=19.,analyzer=None):
    p,r,vals,e = run(i,gap,False,radius,stop)
    q,s,more,f = run(i,gap,True,radius,stop)
    # Optimal clock readout conditioned on split under equal launch priors.
    P = .5*(1+sum(abs(np.linalg.eigvalsh(p*r-q*s)))/(p+q))
    print("conditional accuracy, joint correct & split, split-only accuracy",
          P,(p+q)*P/2,max(p,q)/(p+q),flush=True)
    both = np.trace(e+f).real/2
    acc = .5+sum(abs(np.linalg.eigvalsh(e-f)))/(4*both)
    print("joint yield, joint clock accuracy",both,acc,flush=True)
    assert abs(np.trace(r)-1)<1e-10 and abs(np.trace(s)-1)<1e-10
    assert abs(2*r[0,1])<=1+1e-10 and .5<=acc<=1+1e-10
    if analyzer is None:
        w,U0 = np.linalg.eigh(p*r-q*s)
        analyzer = (U0*(w>0))@U0.conj().T
    def score(x,y):
        return np.trace(analyzer@(x-y)+y).real/np.trace(x+y).real
    fixed = score(p*r,q*s)
    joint_acc = score(e,f)
    assert fixed<=P+1e-12 and joint_acc<=acc+1e-12
    print("fixed C analyzer, split & joint accuracy, correct joint per launch",
          fixed,joint_acc,both*joint_acc,flush=True)
    return np.array([p,q,P,*vals[2:9],*more[2:9],fixed,joint_acc]),analyzer


if __name__ == '__main__':
    print("input gap late radius T | split off left right middle all_pair_right F visibility phase tail wall")
    first,analyzer = compare()
    larger,_ = compare(radius=63,analyzer=analyzer)
    later,_ = compare(radius=63,stop=22.,analyzer=analyzer)
    matched,_ = compare(radius=63,stop=24.,analyzer=analyzer)
    slow,_ = compare(i=0,radius=63,stop=24.,analyzer=analyzer)
    high,_ = compare(gap=1.4,analyzer=analyzer)
    assert np.max(abs(first-larger)) < 2e-6
    assert .901 < first[2] < .903 and .11 < first[7] < .12
    assert abs(later[2]-first[2]) < .01
    assert high[0]<first[0] and slow[2]>.55
    assert slow[-2]<.4 and matched[-2]>.89
