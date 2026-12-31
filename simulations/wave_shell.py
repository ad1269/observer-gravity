"""T58. Free cubic wave, field quadrature variance for two detector arrays."""
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import ive


def variance(R):
    # 1/2 L^-1/2 via heat semigroup at J=1. Uniform interval of R sites.
    n = np.arange(R)
    w = 2*(R-n)/R**2
    w[0] *= .5
    def heat(s):
        t = np.exp(s)
        if t < 1e7:
            v = ive(n, 2*t)
        else:
            x = 4.*n**2
            v = (1-(x-1)/(16*t)+(x-1)*(x-9)/(512*t*t))/np.sqrt(4*np.pi*t)
        H = w@v
        return R**2*np.sqrt(t/np.pi)/2*H**2*np.array([v[0], H])
    ans, err = quad_vec(heat, -72, 64, points=[np.log(1e7)],epsabs=1e-12)
    assert err < 1e-8
    return ans


if __name__ == '__main__':
    prev = None
    for R in [2,4,8,16,32,64,128,256,512]:
        var = variance(R)
        print('R, scaled face and box variance', R, var)
        if prev is not None:
            assert var[0] > prev[0] and var[1] < prev[1]
            slope = (var[0]-prev[0])/np.log(2)
            change = abs(var[1]-prev[1])
        prev = var
    assert abs(slope-1/(2*np.pi)) < .001 and change < 1e-5
