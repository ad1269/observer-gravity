"""T67. Exact cuts, noisy data and adversarial flows on wired boxes."""
from math import log, pi
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import spsolve
from scipy.special import ndtr
from dimension_wave import box


def cube(d, L):
    index = np.arange((2*L+1)**d).reshape((2*L+1,)*d)
    radius = np.maximum.reduce(np.abs(np.indices(index.shape)-L)).ravel()
    edges = []
    for axis in range(d):
        a = np.moveaxis(index, axis, 0)
        edges.extend([(a[:-1].ravel(), a[1:].ravel()),
                      (a[0].ravel(), np.full(a[0].size, -1)),
                      (a[-1].ravel(), np.full(a[0].size, -1))])
    x = np.concatenate([a for a,_ in edges])
    y = np.concatenate([b for _,b in edges])
    ids = np.arange(len(y))
    keep = y >= 0
    D = coo_matrix((np.r_[np.ones(len(y)), -np.ones(sum(keep))],
                    (np.r_[x,y[keep]], np.r_[ids,ids[keep]])),
                   shape=(index.size,len(y))).tocsr()
    a, b = radius[x], np.where(keep, radius[y], L+1)
    return D, np.where(a==b,-1,np.minimum(a,b)), index.size//2, x, y, radius


def opt(D, rho, precision):
    """Conductance 1/(1+precision) is zero for an exact meter."""
    c = 1/(1+precision)
    lap = (D @ diags(c) @ D.T).tocsr()
    _, labels = connected_components(lap, directed=False)
    live = np.isin(labels, np.unique(labels[lap @ np.ones(D.shape[0]) > 1.e-9]))
    if not live[np.flatnonzero(rho)].all():
        assert np.count_nonzero(rho)==1
        return np.inf, None, None
    u = np.zeros_like(rho)
    u[live] = spsolve(lap[live][:,live], rho[live])
    grad = D.T @ u
    f = c * grad
    R = u @ rho
    np.testing.assert_allclose(D @ f, rho, atol=2e-10)
    assert abs(R-grad @ f) < 5.e-10
    a = grad-f
    mask = precision>0
    assert max(abs(a[~mask]), default=0) < 1.e-12
    assert abs(f@f + ((a[mask]**2)/precision[mask]).sum()-R)<1e-9
    return R, f, a

def small(d, L):
    D, r, origin, start, end, radius = cube(d,L)
    rho = np.zeros(D.shape[0])
    rho[origin] = 1
    zero = np.zeros(D.shape[1])
    R0, f0, _ = opt(D, rho, zero)
    assert abs(R0/2-box(L+1,24)[d-1,0]) < 1.e-10
    pair = rho.copy()
    pair[origin+1] = -1
    Rp, fp, _ = opt(D,pair,zero)
    assert Rp <= 1.+1.e-11
    for j in range(1,L+1):
        cut = r==j
        assert sum(cut)==2*d*(2*j+1)**(d-1)
        s = D.T @ (radius<=j).astype(float)
        assert np.array_equal(s!=0,cut)
        assert abs(s@fp)<1.e-10 and abs(s@f0-1)<1.e-10
    cut = r==1
    missing = np.flatnonzero(cut)[0]
    p = np.where(cut, np.inf, 0.)
    assert np.isinf(opt(D,rho,p)[0])
    p[missing] = 0.
    Rh, fh, _ = opt(D,rho,p)
    assert abs(abs(fh[missing])-1)<1.e-10
    assert abs((fh-f0)@f0)<1.e-10 and max(abs(fh[p>0]))==0
    # Independent transverse circulation with orientation checked from D.
    n = 2*L+1
    loop = np.zeros_like(zero)
    for i,j in zip([0,1,n+1,n],[1,n+1,n,0]):
        mask = (start==origin+min(i,j)) & (end==origin+max(i,j))
        assert sum(mask)==1
        loop[mask] = np.sign(j-i)
    assert np.linalg.norm(D @ loop)==0
    precision = np.where(r>=1, 4., 0.)
    precision[missing] = 0.
    precision[np.flatnonzero(r==2)[0]] = np.inf
    R,f,a = opt(D,rho,precision)
    for E in (f, f0, fh, f0+.17*loop):
        assert abs((a+f)@E-R)<1.e-9
    print("d,L, energy, pair, hole cost, noisy R", d,L,R0/2,Rp/2,Rh/2,R)


def aligned(R):
    D,r,origin,start,end,_ = cube(3, 2*R+1)
    rho = np.zeros(D.shape[0])
    rho[origin] = 1
    p = np.where((r>=R)&(r<2*R), np.inf, 0.)
    one = (end==start+1)&(start>=origin+R)&(start<origin+2*R)
    assert sum(one)==R
    p[one] = 0.
    cost, f, _ = opt(D,rho,p)
    assert cost>=R-1e-9 and cost<R+3
    assert np.linalg.norm(f[p>0]) == 0
    print("3D width, one-hole resistance",R,cost)

if __name__=="__main__":
    for d,L in [(2,4),(3,3),(4,2),(5,2)]:
        small(d,L)
    for R in [2,4,6]:
        aligned(R)
    # Four-cycle opposite source/sink. Two outward edges carry Q/2 +/- x.
    mu = np.full(2,.5)
    C = np.array([[1.,-1.],[-1.,1.]])/4
    assert np.ones(2) @ C @ np.ones(2)==0.
    assert abs(ndtr(-.5)-.30853754)<1.e-8
    for s in [.1,.4,1.]:
        info = mu @ np.linalg.solve(C+s*s*np.eye(2),mu)
        assert abs(info-1/(2*s*s))<1.e-11
        print("two-link noise, optimal error",s,ndtr(-np.sqrt(info)/2))
    for N in [16,64,256,1024,4096]:
        print("L+1, minimum energy in d=2..5",N,box(N,24)[1:,0])
    assert abs((box(4096,24)-box(1024,24))[1,0]/log(4)-1.e0/(4*pi))<1.e-7
    for d in range(2,6):
        R = 4096
        m = 2*d*(2*np.arange(R,2*R,dtype=float)+1)**(d-1)
        info = (1/m).sum()
        asymptote = (log(2) if d==2 else (1-2.**(2-d))/(d-2))/(d*2.**d)
        assert abs(info*R**(d-2)/asymptote-1) < 1.e-6
