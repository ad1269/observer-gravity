"""T29. Vacuum pair norm squared per physical volume on a periodic KG lattice.

Deterministic float64 sums, m = 1, k = e_1, side 2*pi. No oscillator
cutoff. The time window convolves three centered unit-width boxes.
"""
import numpy as np


SIDE = 2*np.pi
SPLITS = (0.5, 1.0)


def pair(a, x, transverse):
    """Return Re F, Im F at r=1, and the pair frequency for p+k, -p."""
    # Use x+1 without wrapping. The signed half-angle and phase combine
    # to make the original bond vertex periodic.
    b = 2*np.sin(a*x/2)/a
    c = 2*np.sin(a*(x+1)/2)/a
    e = np.sqrt(transverse + b*b)
    f = np.sqrt(transverse + c*c)
    denom = 2*np.sqrt(e*f)
    # The real part is independent of r. Use the energy difference
    # identity to avoid subtracting two terms of order a^(-2).
    real = ((f-e)**2 - (2*np.sin(a/2)/a)**2)/(2*denom)
    imag = -np.sin(a/2)*b*c/denom
    return real, imag, e+f


def site_check(d, n=8):
    """Contract creation parts directly at sites, including the wrapping bond."""
    a = SIDE/n
    sites = np.indices((n,)*d).reshape(d, -1)
    k = np.eye(d, dtype=int)[0]
    weight = np.exp(1j*a*sites[0])

    def modes(p):
        energy = np.sqrt(1 + np.sum(abs(np.expm1(1j*a*p)/a)**2))
        phi = np.exp(-1j*a*(p @ sites))/np.sqrt(2*n**d*energy)
        bonds = [(np.roll(phi.reshape((n,)*d), -1, axis=i).ravel()-phi)/a
                 for i in range(d)]
        return phi, 1j*energy*phi, bonds

    for p in (0*k, np.arange(1, d+1), (n//2-1)*k, np.full(d, -n//2)):
        u, du, bu = modes(p+k)
        v, dv, bv = modes(-p)
        transverse = 1 + np.sum((2*np.sin(a*p[1:]/2)/a)**2)
        real, imag, _ = pair(a, p[0], transverse)
        for r in SPLITS:
            # Distinct modes for even n and odd transfer. Two contractions
            # cancel the 1/2 in the Hamiltonian.
            value = weight @ (du*dv + u*v)
            for i in range(d):
                end = np.roll(weight.reshape((n,)*d), -1, axis=i).ravel()
                value += (r*weight + (1-r)*end) @ (bu[i]*bv[i])
            assert abs(value - (real + 1j*(2*r-1)*imag)) < 2e-12


def leakage(d, n):
    a = SIDE/n
    grid = np.arange(-n//2, n//2)
    axes = np.meshgrid(*([grid]*(d-1)), indexing="ij", sparse=True)
    transverse = 1 + sum((2*np.sin(a*y/2)/a)**2 for y in axes)
    totals = np.zeros((2, 2))
    for x in grid:
        real, imag, omega = pair(a, x, transverse)
        power = np.sinc(omega/SIDE)**6  # np.sinc includes pi
        for i, r in enumerate(SPLITS):
            square = real**2 + ((2*r-1)*imag)**2
            totals[i] += np.sum(square), np.sum(square*power)
    # The ordered momentum sum counts both permutations of each pair.
    return totals/(2*SIDE**d)


if __name__ == "__main__":
    print("d   N   equal(r=1/2)   time(r=1/2)     equal(r=1)     time(r=1)")
    for d in (1, 2, 3):
        site_check(d)
        rows = []
        for n in (8, 16, 32, 64, 128):
            values = leakage(d, n)
            rows.append(values)
            print(f"{d} {n:3}" + "".join(f" {v:14.8g}" for v in values.flat))
        # Coarse finite-grid diagnostics only. Check the last doubling
        # against bounded, logarithmic, linear and volume growth.
        equal, time = np.array(rows).transpose(2, 0, 1)
        mid, end = equal.T
        assert abs(end[-1]/end[-2]/2**d - 1) < .01
        if d == 1:
            assert .95 < mid[-1]/mid[-2] < 1
        elif d == 2:
            increments = np.diff(mid)
            assert increments[-1] > 0 and abs(increments[-1]/increments[-2]-1) < .05
        else:
            assert abs(mid[-1]/mid[-2]-2) < .05
        assert np.all((0 < time) & (time < equal))
        assert np.max(abs(time[-1]/time[-2]-1)) < .01
        assert abs(time[-1, 1]/time[-1, 0]-1) < .002
