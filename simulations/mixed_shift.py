"""T29. Reverse mixed bracket, stress and compensator rank."""
from itertools import combinations
import numpy as np
import sympy as sp


def continuum():
    v = sp.Matrix(sp.symbols("dx dy dz"))
    f, p, m = sp.symbols("phi Pi m")
    M = sp.Matrix(3, 3, sp.symbols("s:9"))  # d_i xi^j
    sigma = v*v.T + sp.eye(3)*(p*p-v.dot(v)-m*m*f*f)/2
    rho = (p*p+v.dot(v)+m*m*f*f)/2
    # Varying Pi as a density contributes Pi^2 div. The integrated
    # advective part at unit lapse is -rho div.
    fixed = (p*p-rho)*M.trace()+v.dot(M*v)
    metric = -sp.trace(sigma*(M+M.T))/2
    assert sp.expand(fixed+metric) == 0

    axes = sp.eye(3).columnspace()
    probes = axes+[x+y for x, y in combinations(axes, 2)]
    # Multiply each row by E. Columns are symmetric tensor components.
    rows = sp.Matrix([[w[i]*w[j] for i, j in
                       [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]]
                      for w in probes])
    assert abs(rows.det()) == 1
    for k in axes:
        assert sp.Matrix.vstack(*[(w.dot(k)*w).T for w in probes]).rank() == 3
    print("stress rank", rows.rank(), "axis-transfer rank 3")


def reverse_mixed():
    # 1D local shift -sum Pi_x centered_difference(phi)_x exp(ikx)
    # symmetrically ordered. Common temporal averaging on each operator.
    # One-particle states p and p+k with p=m=1. a=k=1/N.
    errors = []
    for n in [8, 16, 32, 64, 128, 256]:
        a = k = 1/n
        tau = k**(-2/3)
        E = lambda x: np.sqrt(1+(2*np.sin(a*x/2)/a)**2)
        s = lambda x: np.sin(a*x)/a
        e, ep = E(1.), E(1.+k)
        # two number-preserving contractions
        D = (s(1.)*np.sqrt(ep/e)+s(1.+k)*np.sqrt(e/ep))/2
        D *= np.sinc((ep-e)*tau/(2*np.pi))**3
        # Uniform energy preserves the one-particle space exactly.
        block = np.diag([e, ep])
        shift = np.array([[0, 0], [D, 0]])
        observed = (shift@block-block@shift)[1, 0]/k
        assert abs(observed+(ep-e)*D/k) < 1e-12
        errors.append(abs(observed+1/np.sqrt(2)))
        print(f"a=k={k:.7f} mixed/k={observed:.8f} residual after stress={errors[-1]:.6g}")
    assert max(errors[3:]) < 0.02 and errors[-1] < 0.003


if __name__ == "__main__":
    continuum()
    reverse_mixed()
