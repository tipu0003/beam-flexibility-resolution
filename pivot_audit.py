"""Independent dense GLS checks of the unknown-scale single-scan decision.

Use OPENBLAS_NUM_THREADS=1 for small-matrix speed. The reference code uses
a dense Cholesky factor, QR for each full design, and direct residual norms.
The Monte Carlo check evaluates a *true bracket*, not the all-bracket rate.
"""
import numpy as np
from scipy.linalg import cholesky, qr, solve_triangular
from scipy.stats import f as fisher, t as student
from adaptive import Pivot


def tent(t, x):
    return np.where(t <= x, (1-x)*t, x*(1-t))


def setup(n, rho):
    t = np.arange(n)/(n-1)
    b = np.zeros(n)
    for p in (.25, .75):
        l, r = np.minimum(t, p), 1-np.maximum(t, p)
        b += (125000./6)*l*r*(1-l*l-r*r)
    idx = np.arange(n)
    L = cholesky(rho**np.abs(idx[:, None]-idx), lower=True)
    G = np.column_stack([np.ones(n), t, b])
    W = solve_triangular(L, G, lower=True)
    blocks = [slice(0, n//4+1), slice(3*(n-1)//4+1, n)]
    d0 = 0
    E = []
    for s in blocks:
        q, r = qr(W[s], mode='economic')
        assert np.all(np.abs(np.diag(r)) > 1e-10)
        E.append((s, q))
        d0 += len(q)-q.shape[1]
    assert d0 == (n-11)//2
    return t, b, G, L, E, d0


def full_design(t, G, L, left, right, width, E):
    center = (left+right)/2
    bump = -np.clip(width/6000. - np.abs(t-center), 0, None)**2
    D = np.column_stack((G, tent(t, left), tent(t, right), bump))
    X = solve_triangular(L, D, lower=True)
    # The exterior residual subspace must be nested for every bracket.
    for s, U in E:
        V = X[s, :5]
        assert np.linalg.norm(V-U@(U.T@V)) < 1e-10
    q, r = qr(X, mode='economic')
    assert np.all(np.abs(np.diag(r)) > 1e-10)
    return q[:, :5], q[:, 5]*np.sign(r[5, 5])


def exterior(y, E):
    return sum(np.sum((y[s]-q@(q.T@y[s]))**2, axis=0) for s, q in E)


def ratios(y, Q, u, e0, d0):
    d = len(y)-Q.shape[1]
    resid = y-Q@(Q.T@y)
    energy = np.sum(resid*resid, axis=0)
    score = u@resid
    rest = np.sum((resid-u[:, None]*score)**2, axis=0)
    return (energy-e0)*d0/((d-d0)*e0), score*np.sqrt((d-1)/rest)


def audit(m=200, repetitions=50000, levels=(.02, .005), width=105.):
    rng = np.random.default_rng(784001)
    total, n_test, rejected = 0, 0, 0
    max_f, max_t = 0., 0.
    tails = np.zeros(3, dtype=int)
    for n in (201, 301, 601):
        for rho in (0., .65):
            t, b, G, L, E, d0 = setup(n, rho)
            model = Pivot(t, b, rho=rho, template=width, levels=levels)
            d = n-5
            assert model.df0 == d0 and model.df == d
            z = student.ppf(1-levels[0], d-1)
            c = fisher.ppf(1-levels[1], d-d0, d0)
            nodes = t[(t >= .25) & (t <= .75)]
            # Vary scale, drift and support movement within each batch.
            x = rng.uniform(.29, .71, m)
            x[:3] = [.25, .5, .75]
            mu = tent(t[:, None], x)
            mu[:, 3::4] = 0.
            mu[:, 4::4] = (tent(t[:, None], x[4::4]-.02)
                            + tent(t[:, None], x[4::4]+.02))/2
            mu *= rng.uniform(25, 1400, m)
            Y = mu + G@(rng.normal(size=(3, m))*np.array([[40], [50], [.02]]))
            Y += L@rng.normal(size=(n, m))*rng.uniform(.09, .8, m)
            y = solve_triangular(L, Y, lower=True)
            e0 = exterior(y, E)
            F, T = model.scores(Y.T)
            decision = np.ones(m, dtype=bool)
            for j, (a, h) in enumerate(zip(nodes[:-1], nodes[1:])):
                Q, u = full_design(t, G, L, a, h, width, E)
                f, zt = ratios(y, Q, u, e0, d0)
                max_f = max(max_f, np.max(abs(F[:, j]-f)))
                max_t = max(max_t, np.max(abs(T[:, j]-zt)))
                np.testing.assert_allclose(F[:, j], f, atol=1e-6, rtol=1e-8)
                np.testing.assert_allclose(T[:, j], zt, atol=1e-6, rtol=1e-8)
                reject = (f > c) | (zt > z)
                np.testing.assert_array_equal((F[:, j] > c) | (T[:, j] > z), reject)
                decision &= reject
            np.testing.assert_array_equal(decision, model.run(Y.T))
            total += m
            n_test += F.size
            rejected += int(decision.sum())
            # Direct Gaussian simulation at one valid bracket per setting.
            # Its projected null mean is zero for any point in that bracket.
            j = (n-1)//7
            Q, u = full_design(t, G, L, nodes[j], nodes[j+1], width, E)
            counts = np.zeros(3, dtype=int)
            for start in range(0, repetitions, 512):
                noise = rng.standard_normal((n, min(512, repetitions-start)))
                f, zt = ratios(noise, Q, u, exterior(noise, E), d0)
                counts += np.sum([zt > z, f > c, (zt > z) | (f > c)], axis=1)
            tails += counts
            print(f'N={n}, rho={rho:.2f}, df0={d0}: t, F, union', counts/repetitions)
    p = np.array([*levels, sum(levels)])
    n_draws = 6*repetitions
    rate = tails/n_draws
    tol = 5*np.sqrt(p*(1-p)/n_draws)
    assert np.all(abs(rate[:2]-p[:2]) < tol[:2]) and rate[2] <= p[2]+tol[2]
    print(f'{n_draws} null draws, tail proportions {rate}.')
    print(f'{total} scans, {n_test} brackets, {rejected} rejections, zero mismatches. '
          f'Maximum absolute errors: F {max_f:.4g}, t {max_t:.4g}.')


if __name__ == '__main__':
    audit()
