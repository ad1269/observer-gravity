"""T74. A resonant junction. Half-lines, hbar = 1, energies in gap units."""
from functools import lru_cache
import numpy as np
from scipy import sparse as sp
from scipy.linalg import svdvals
from scipy.special import roots_legendre
from scipy.sparse.linalg import expm_multiply

pi = np.pi


@lru_cache(maxsize=None)
def rule(order):
    q, w = roots_legendre(order)
    return (1+q)/2, w/2


def resolvents(E, B, n):
    # Boundary value (E + i0 - H)^(-1). Production interval 2 <= E <= B.
    t = (B-1)/4
    def green(e):
        z = (e-(B+1)/2)/(2*t)
        return (z-np.sign(z)*np.sqrt(np.maximum(z*z-1,0))
                -1j*np.sqrt(np.maximum(1-z*z,0)))/t
    def rho(x):
        return np.sqrt(np.maximum((B-x)*(x-1),0))/(2*pi*t*t)
    q,w = rule(n)
    e = np.atleast_1d(E)[:,None]
    cut = e-1
    assert np.all((e>=2)&(e<=B))
    # Split at the second resolvent's band edge and remove square roots.
    u = np.sin(pi*q/2)**2
    jac = w*pi/2*np.sin(pi*q)
    def part(a,b):
        x = a+(b-a)*u
        return np.sum((b-a)*jac*rho(x)*green(e-x),axis=1)
    p = part(1,cut)+part(cut,B)
    return green(e[:,0]),p


def conversion(E,B,g,n=72):
    c,p = resolvents(E,B,n)
    den = 1-g*g*c*p
    prob = 4*g*g*c.imag*p.imag/abs(den)**2
    refl = 1+2j*c.imag*g*g*p/den
    assert np.max(abs(prob+abs(refl)**2-1)) < 1e-12
    return prob


def threshold():
    g = .45
    for power in [0,2,4,6,8,10,12]:
        d = 2.**(-power)
        B = 2+d
        def at(n):
            q,w = rule(n)
            u = np.sin(pi*q/2)**2
            w = w*pi/2*np.sin(pi*q)
            mean = d/(B-1)*np.dot(w,conversion(2+d*u,B,g,n))
            fixed = conversion(2+.8*d,B,g,n)[0]
            return np.array([fixed/d**2.5,mean/d**3.5])
        ans = at(128)
        assert np.max(abs(ans/at(64)-1)) < 2.e-7
        print("B-2, P(80%), uniform mean, scaled", d,ans[0]*d**2.5,
              ans[1]*d**3.5,ans)
    t = .25
    c,p = resolvents(2,2.,192)
    pref = 4*pi*pi*g*g*(1/(pi*t**1.5))**3*(pi/8)/abs(1-g*g*c[0]*p[0])**2
    limit = pref*np.array([.8**2*np.sqrt(.2),16/105])
    print("limiting scaled values",limit)
    assert max(abs(ans/limit-1)) < .004


def collision_table(B, steps=8):
    # Energy resolved bins. No dynamics is inferred from table rank.
    # Exclude zero-weight band edges from the conversions.
    upper = np.broadcast_to(B,3)
    levels = [np.arange(steps+1,int(u*steps)) for u in upper]
    e = np.split(np.eye(sum(map(len,levels))),np.cumsum(list(map(len,levels)))[:-1])
    rows = []
    for a in range(3):
        b,c = (a+1)%3,(a+2)%3
        for x in range(len(e[b])-1):
            for y in range(len(e[c])-1):
                rows.append(e[b][x+1]+e[c][y]-e[b][x]-e[c][y+1])
        for x,i in enumerate(levels[b]):
            for y,j in enumerate(levels[c]):
                z = i+j-levels[a][0]
                if z<len(e[a]):
                    rows.append(e[b][x]+e[c][y]-e[a][z])
    mat = np.array(rows)
    assert np.all(mat@np.concatenate(levels)==0)
    s = svdvals(mat)
    dim = int((s<1.e-10).sum())
    print("energy table, B, invariant count",B,dim)
    assert dim==4-np.sum(upper>2)


def packet(N,start,T):
    B,g = 4.,.45
    t,mu = (B-1)/4,(B+1)/2
    x = np.arange(1,N+1)
    k0 = np.arccos((mu-3.3)/(2*t))
    a = np.exp(-((x-start)/20)**2-1j*k0*x)
    a /= np.linalg.norm(a)
    # Direct finite dynamics on N + N^2 sites, no resolvent input.
    hop = sp.diags([-t,mu,-t],[-1,0,1],shape=(N,N))
    pair = sp.kronsum(hop,hop)
    link = sp.csr_matrix(([g],([0],[0])),shape=(N,N*N))
    H = sp.bmat([[hop,link],[link.T,pair]],format="csr")
    initial = np.r_[a,np.zeros(N*N)]
    out = expm_multiply(-1j*T*H,initial)
    assert abs(np.linalg.norm(out)-1)<1e-10
    assert abs(np.vdot(initial,H@initial)-np.vdot(out,H@out))<1e-9
    observed = np.linalg.norm(out[N:])**2
    q,w = rule(768)
    k = pi*q
    weight = 2*w*abs(np.sin(np.outer(k,x))@a)**2
    assert abs(weight.sum()-1)<1e-10
    eng = mu-2*t*np.cos(k)
    keep = eng>2
    pred = weight[keep]@conversion(eng[keep],B,g,96)
    print("packet N, start, T, outgoing pair, continuum prediction, residual",
          N,start,T,observed,pred,observed-pred)
    return abs(observed-pred)


if __name__=="__main__":
    threshold()
    for width in [1.75,2.,2.5,4.,[1.75,2.5,3.],[4.,5.,6.]]:
        collision_table(width)
    err = packet(160,55,85)
    err2 = packet(210,72,108)
    assert max(err,err2)<1.e-6
