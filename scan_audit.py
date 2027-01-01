"""Dense full-design QR cross-check of Test.stats and the intersection over brackets.

Run with OPENBLAS_NUM_THREADS=1 for small-matrix performance. The reference
calculation uses a dense covariance, fresh augmented QR for each bracket,
explicit residual norms, and no preprocessing from one.py.
"""
import numpy as np
from scipy.linalg import cholesky, qr, solve_triangular
from scipy.stats import chi2, norm
from one import Test


def tent(t, x):
    return np.where(t <= x, (1-x)*t, x*(1-t))


def patch(t, x, w):
    """Unit-mass patch via integrated positive part of (station - source)."""
    l, r = x-w/2, x+w/2
    return np.where(t < l, (1-x)*t, np.where(t > r, x*(1-t),
                    (1-x)*t - (t-l)**2/(2*w)))


def reference(t, b, Y, sd, chol, width):
    nodes = t[(t >= .25) & (t <= .75)]
    obs = solve_triangular(chol, Y.T, lower=True)/(np.sqrt(2)*sd)
    rss = np.empty((len(Y), len(nodes)-1))
    score = np.empty_like(rss)
    for j, (a, d) in enumerate(zip(nodes[:-1], nodes[1:])):
        m = (a+d)/2
        contrast = patch(t, m, width/3000.) - tent(t, m)
        X = np.column_stack([np.ones_like(t), t, b, tent(t, a), tent(t, d), contrast])
        X = solve_triangular(chol, X, lower=True)
        Q, R = qr(X, mode='economic')
        assert np.min(np.abs(np.diag(R))) > 1e-10
        res = obs - Q[:, :5] @ (Q[:, :5].T @ obs)
        rss[:, j] = np.sum(res**2, axis=0)
        score[:, j] = np.sign(R[-1,-1])*(Q[:, -1] @ res)
    return rss, score


def audit(size=200, levels=(.02, .005), width=105.):
    gen = np.random.default_rng(3401229)
    count = comparisons = positive = 0
    worst_energy = worst_score = 0.
    for num in (201, 301, 601):
        t = np.arange(num)/(num-1)
        # Symmetric quarter-point loads. The prefactor is immaterial to QR.
        b = 0.
        for a in (.25, .75):
            u, v = np.minimum(t, a), 1-np.maximum(t, a)
            b += u*v*(1-u*u-v*v)/6.
        b *= 125000.
        for rho in (0., .65):
            sd = .2
            cov = rho**np.abs(np.subtract.outer(np.arange(num), np.arange(num)))
            L = cholesky(cov, lower=True)
            # Interleaved no change, points, finite zones and unequal doublets.
            c = gen.uniform(.33, .67, (size, 1))
            c[1:13:4, 0] = [.25, .5, .75]
            force = gen.uniform(50, 2000, (size, 1))
            loc = np.arange(size) % 4
            force[loc == 0] = 0.
            H = tent(t, c)
            H[loc == 2] = patch(t, c[loc == 2], .035)
            x = c[loc == 3]
            H[loc == 3] = .3*tent(t, x-.024) + .7*tent(t, x+.021)
            drift = gen.uniform(-.03, .03, (size, 1))*b
            affine = gen.normal(0, 60, (size, 2)) @ np.stack((1-t, t))
            errors = np.diff(gen.normal(size=(2, size, num)), axis=0)[0] @ L.T
            Y = force*H + drift + affine + sd*errors
            candidate = Test(t, b, rho=rho, template=width, levels=levels)
            E, U = candidate.stats(Y, sd)
            A, B = reference(t, b, Y, sd, L, width)
            critical = chi2.ppf(1-levels[1], num-5)
            z = norm.ppf(1-levels[0])
            np.testing.assert_allclose(E, A, rtol=1e-9, atol=1e-5)
            np.testing.assert_allclose(U, B, rtol=1e-9, atol=1e-6)
            ref = np.logical_or(A > critical, B > z)
            np.testing.assert_array_equal(np.logical_or(E > critical, U > z), ref)
            np.testing.assert_array_equal(candidate.run(Y, sd), np.all(ref, axis=1))
            # Noiseless null must have a bracket with vanishing residual.
            null = loc < 2
            clean = (force*H + drift + affine)[null]
            en, un = candidate.stats(clean, sd)
            for j, p in enumerate(c[null, 0]):
                hits = (candidate.nodes[:-1] <= p) & (p <= candidate.nodes[1:])
                assert hits.any()
                assert max(abs(en[j,hits])) < 1e-5
                assert max(abs(un[j,hits])) < 1e-6
            worst_energy = max(worst_energy, abs(E-A).max())
            worst_score = max(worst_score, abs(U-B).max())
            count += size
            comparisons += ref.size
            positive += int(np.sum(np.all(ref, axis=1)))
    print(f'{count} profiles, {comparisons} brackets, {positive} rejections, '
          f'no decision discrepancies. Maximum absolute differences '
          f'RSS {worst_energy:.4g}, directional score {worst_score:.4g}.')


if __name__ == '__main__':
    audit()
