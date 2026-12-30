"""O01c / T17. A proper path contact with vanishing conservation defect.

Run python check.py tapered_mode. These are externally scheduled unitaries,
distinct from the single-spin autonomous probes. No random initialization.
"""
import numpy as np
from scipy.linalg import expm
from autonomous_clock import E, I, X, Z, create, kron, near, norm, one, path, pi, zero


def wave(n):
    r = (2*n-1)//3
    s = np.sqrt(2/(r+1))*np.sin(pi*np.arange(1, r+1)/(r+1))
    v = np.zeros(2*n)
    v[0:3*r:3] = v[1:3*r:3] = (-1.)**np.arange(r)*s/np.sqrt(2)
    near(v@v, 1)
    near(v@((-1.)**np.arange(2*n)*v), 0)
    near(v[-2:], 0)
    R = 2*(np.r_[0, v[:-1]]+np.r_[v[1:], 0]-v)
    near(R[0::3], 0)
    near(R[1::3], 0)
    near(R[2:3*r:3], np.sqrt(2)*(-1.)**np.arange(r)*(s-np.r_[s[1:], 0]))
    near(R[3*r:], 0)
    bound = 2*np.sqrt(2)*np.sin(pi/(2*(r+1)))
    assert norm(R) <= bound + 1e-12
    return v, R, bound


def check(n):
    v, R, bound = wave(n)
    A = create(n, v)
    d = 2**n
    eye = np.eye(d)
    near(A@A, 0)
    near(A@A.conj().T+A.conj().T@A, eye)
    H = path(n)
    residual = H@A-A@H-2*A
    near(residual, create(n, R))
    assert norm(residual) <= norm(R)+1e-10
    W = kron(A, zero@one.T)
    W = W+W.conj().T
    F = kron(H, I)+2*kron(eye, E)
    U = expm(-0.5j*pi*W)
    near(U.conj().T@U, np.eye(2*d))
    for p in X, Z:
        ext = kron(np.eye(d//2), p, I)
        near(U@ext, ext@U)
    out = U@kron(eye, one)
    prob = np.linalg.norm(out[::2], "fro")**2/d
    gain = np.vdot(out, kron(H, I)@out).real/d
    cost = norm(F@U-U@F)
    near(prob, 0.5)
    near(gain, 1)
    assert 0 < cost <= pi*bound/2+1e-10
    print(f"{n:2d} {prob:.6f} {gain:.6f} {cost:.8f} {pi*bound/2:.8f}")


if __name__ == "__main__":
    print(" n discharge gain    defect     upper")
    for size in range(2, 9):
        check(size)
    for size in (16, 64, 256, 1024, 4096):
        vec, residual, est = wave(size)
        print(f"n={size:4d} coefficient check only, gate defect <= {pi*est/2:.8f}")
