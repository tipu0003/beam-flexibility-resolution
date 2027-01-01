"""Independent scalar audit of the one-sided test for flexibility extent."""
import numpy as np
from scipy.special import ndtri

Z = ndtri(0.95)


def reject(y, C, w, z=Z):
    """Test diameter <= w. y = [L,R,A] in µm, C in µm², w in span units."""
    # In s=2f-1, v(s)=[1,s,s²]B. For a covariance C and z>0, positivity
    # of v y - z sqrt(v C v') requires and suffices that both polynomials
    # m = v y and q = m² - z² v C v' are positive throughout [-1,1].
    B = np.array([[0.5, 0.5, -w/4], [-0.5, 0.5, 0], [0, 0, w/4]])
    m, S = B @ y, B @ C @ B.T
    var = [S[0, 0], 2*S[0, 1], S[1, 1]+2*S[0, 2], 2*S[1, 2], S[2, 2]]
    q = np.convolve(m, m) - z*z*np.array(var)
    # Real projections of complex roots add harmless evaluation points.
    points = [-1., 1.]
    for p in (m, q):
        derivative = np.arange(1, len(p))*p[1:]
        points.extend(np.roots(derivative[::-1]).real.clip(-1, 1))
    f = (1 + np.asarray(points))/2
    V = np.column_stack((1-f, f, -w*f*(1-f)))
    se = np.sqrt(np.maximum(0, ((V @ C)*V).sum(axis=1)))
    tol = 64*np.finfo(float).eps*(abs(V) @ np.abs(y) + z*se)
    return bool(np.all(V @ y - z*se > tol))


def audit(n=1000):
    rng = np.random.default_rng(2309)
    grid = np.linspace(0, 1, 2049)
    count = [0, 0]
    for i in range(n):
        x = rng.uniform(.2, .8, 10)
        mass = rng.lognormal(size=x.size)
        A, t = mass.sum(), rng.uniform(.2, .8)
        c = x @ mass / A
        h = (np.minimum(t, x) - t*x) @ mass
        L, R = np.maximum(t-x, 0) @ mass, np.maximum(x-t, 0) @ mass
        assert np.allclose([L, R], [A*t*(1-c)-h, A*(1-t)*c-h])
        assert abs((np.abs(x-c) @ mass)/2 -
                   (A*c*(1-c) - (np.minimum(c, x)-c*x) @ mass)) < 1e-10
        if x.min() < t < x.max():
            assert (np.sqrt(L)+np.sqrt(R))**2 <= A*np.ptp(x)+1e-10
        else:
            assert abs(min(L, R)) < 1e-10
        # Two masses with weights f and 1-f at t-fw and t+(1-f)w.
        f, w = rng.uniform(.001, .999), rng.uniform(.01, .29)
        pair = A*np.array([f*f*w, (1-f)**2*w, 1.])
        zero = np.zeros((3, 3))
        assert reject(pair, zero, w*(1-1e-7))
        assert not reject(pair, zero, w)
        assert not reject(pair, zero, w*(1+1e-7))
        # An unrelated check via linear interpolation of v on a fine grid.
        U = rng.normal(size=(3, i % 4))*10**rng.uniform(-2, 0)
        C = U @ U.T
        y = np.array([L, R, A])+U @ rng.normal(size=U.shape[1])
        V = np.column_stack((1-grid, grid, -w*grid*(1-grid)))
        upper = (V @ y - Z*np.linalg.norm(V @ U, axis=1)).min()
        # Concavity in v and the interpolation error in v[2] bound the gap.
        lower = upper-w*(abs(y[2])+Z*np.sqrt(C[2, 2]))/(4*(len(grid)-1)**2)
        decision = reject(y, C, w)
        if upper <= 0 or lower > 1e-10:
            assert decision == (lower > 0)
            count[int(decision)] += 1
    print(f"{n} moment and equality cases. Grid verified {sum(count)} "
          f"decisions ({count[1]} rejections and {count[0]} nonrejections).")


if __name__ == "__main__":
    audit()
