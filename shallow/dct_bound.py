"""Finite-sample spectral whole-span rule for the 241-point beam profiles.

Input rows follow x = 0, 5, ..., 1200 mm. The sign must agree with the
published half-span rule. Use DCTTest().evaluate(Y) for 19-load profiles
or DCTTest(loads=[position_mm]).evaluate(Y) for a single load. Importing
and running this file requires only NumPy and SciPy. The companion
dct_proof.md gives the assumptions, bound and limitations.
"""
import os
for _v in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[_v] = '1'
from functools import lru_cache
import numpy as np
from scipy.fft import dct
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import f, t

N = 239
BANDS = (0., .2, .25, .30, .35, .40, .45, .50)
SPLIT = 120
AF = .0040
AC = .0005
X = np.arange(241)/240
CELLS = X[60:181]


def _tail(pos, neg, c):
    """P{sum pos_i Z_i^2 > c sum neg_j W_j^2} by characteristic inversion."""
    w = np.r_[pos, -c*neg]
    def integrand(x):
        if x == 0:
            return w.sum()
        return np.exp(-.5*np.log(1-2j*x*w).sum()).imag/x
    val, err = quad(integrand, 0, np.inf, epsabs=2e-12, epsrel=1e-11, limit=200)
    if err > 1e-9:
        raise ArithmeticError('Recheck the weighted chi-square inversion')
    return .5+val/np.pi


def _critical(pos, neg, alpha):
    val = brentq(lambda q: _tail(pos, neg, q)-alpha, .0001, 20., xtol=1e-11)
    return np.ceil(val*1e8)/1e8  # Round up.


def _weight(r, theta):
    return (1-r)**2/(1+r*r-2*r*np.cos(theta))


@lru_cache(maxsize=1)
def thresholds():
    """Rows give the two AR endpoints, spectral high/low cutoff, F6 and F7."""
    rows = []
    for left, right in zip(BANDS[:-1], BANDS[1:]):
        w = _weight(left, np.arange(N)*np.pi/N)
        # Ten fitted columns in each band, and two endpoint constraints.
        dcrit = _critical(w[SPLIT:], w[12:SPLIT], AC)
        v = _weight(right, np.arange(1, N+1)*np.pi/(N+1))
        fcrit = [_critical(np.ones(k), v[5+k:], AF)*(234-k)/k for k in (6, 7)]
        rows.append((left, right, dcrit, *fcrit))
    result = np.array(rows)
    result.setflags(write=False)
    return result


def _orth(M):
    u, s, _ = np.linalg.svd(M, full_matrices=False)
    return u[:, s > s[0]*1e-11]


def _pack(mats):
    k = max(q.shape[1] for q in mats)
    return np.ascontiguousarray(np.hstack([np.pad(q, ((0, 0), (0, k-q.shape[1]))) for q in mats]))


def _power(y, q):
    return ((y@q).reshape(len(y), 120, -1)**2).sum(axis=2)


def _ss(y):
    return np.sum(y*y, axis=1)[:, None]


def _load_shape(loads):
    s = np.atleast_1d(loads).astype(float)/1200
    if s.ndim != 1 or len(s) == 0 or not np.all((s > 0) & (s < 1)):
        raise ValueError('Use one or more interior load positions in mm')
    u = np.minimum(X[:, None], s)
    v = 1-np.maximum(X[:, None], s)
    return (u*v*(1-u*u-v*v)).sum(1)


class DCTTest:
    """Evaluate the old rule, the DCT supplement and their union."""
    def __init__(self, loads=np.arange(150, 1051, 50)):
        X0 = np.c_[X**0, X, _load_shape(loads)]
        self.sides = []
        for sl, grid in [(slice(1, 120), np.arange(300, 600, 25)),
                         (slice(121, 240), np.arange(625, 901, 25))]:
            q = np.linalg.qr(X0[sl])[0]
            if np.linalg.matrix_rank(X0[sl]) != 3:
                raise ValueError('The half-span design must have rank three')
            h = -np.maximum(X[sl, None]-grid/1200, 0)
            h -= q@(q.T@h)
            self.sides.append((sl, q, h/np.linalg.norm(h, axis=0)))
        x = X[1:-1, None]
        H7 = np.maximum(x-np.arange(5, 12)/16, 0)
        H5 = np.maximum(x-np.arange(4, 9)/12, 0)
        whole, low, high, ranks = [], [], [], []
        for a, b in zip(CELLS[:-1], CELLS[1:]):
            M = np.c_[X0[1:-1], np.maximum(x-a, 0), np.maximum(x-b, 0)]
            q = np.linalg.qr(M)[0]
            u = _orth(H7-q@(q.T@H7))
            whole.append(np.c_[q, u])
            ranks.append(u.shape[1])
            # Project both spectral bands separately. The constant term
            # has zero high-frequency coefficients.
            D = dct(np.c_[M, H5], axis=0, norm='ortho')
            low.append(_orth(D[:SPLIT]))
            high.append(_orth(D[SPLIT:, 1:]))
        self.K = np.array(ranks)
        assert np.all(np.isin(self.K, [6, 7]))
        self.M = _pack(whole)
        self.L, self.H = _pack(low), _pack(high)
        self.crit = thresholds()
        self.f9 = 9*f.isf(.005, self.K, 234-self.K)
        assert np.all(self.f9[None, :] >= self.crit[:, 3:][:, self.K-6])
        self.thalf = np.sqrt(115/35)*t.isf(.02/12, 35)

    def _half(self, y):
        vals = []
        for sl, q, h in self.sides:
            e = y[:, sl]-y[:, sl]@q@q.T
            a = np.max(e@h, axis=1)
            vals.append(a*np.sqrt(115/np.maximum(_ss(e)[:, 0]-a*a, 1e-25)))
        return np.minimum(*vals) > self.thalf

    def _batch(self, y):
        # Common positive rescaling avoids a numerical dependence on units.
        y = y/np.maximum(np.max(np.abs(y), axis=1, keepdims=True), 1e-100)
        half = self._half(y)
        z = y[:, 1:-1]
        a = (z@self.M).reshape(len(z), 120, -1)
        resid = np.maximum(_ss(z)-(a*a).sum(2), 1e-25)
        F = ((a[:, :, 5:]**2).sum(2)/self.K)*(234-self.K)/resid
        whole9 = np.all(F > self.f9, axis=1)
        # The guard applies only to new positives. A tie selects the left cell.
        j = F.argmin(axis=1)
        Q = self.M.reshape(N, 120, -1)[:, j, :]
        e = z-np.einsum('ijk,jk->ji', Q, a[np.arange(len(z)), j])
        dw = (_ss(np.diff(e, axis=1))/np.maximum(_ss(e), 1e-25))[:, 0]
        good = np.abs(dw-2) <= 5/np.sqrt(N)
        d = dct(z, axis=1, norm='ortho')
        lo, hi = d[:, :SPLIT], d[:, SPLIT:]
        high = np.maximum(_ss(hi)-_power(hi, self.H), 0)
        low = np.maximum(_ss(lo)-_power(lo, self.L), 0)
        # Every cell must reject every AR interval. Either test can do so.
        passed = np.ones(len(y), dtype=bool)
        for row in self.crit:
            passed &= np.all((high > row[2]*low) |
                             (F > row[3:][self.K-6]), axis=1)
        prior = half | whole9
        sup = passed & good
        return dict(joint=prior | sup, prior=prior, added=sup & ~prior,
                    dct=sup, ungated=passed, dw=dw, gate=good, half=half,
                    whole9=whole9, minF=F.min(1), cell_left=300+5*j)

    def evaluate(self, Y, batch_size=512):
        y = np.atleast_2d(np.asarray(Y, dtype=float))
        if y.ndim != 2 or y.shape[1] != 241 or not len(y) or not np.all(np.isfinite(y)):
            raise ValueError('Use a nonempty finite array with 241 columns')
        parts = [self._batch(y[i:i+batch_size]) for i in range(0, len(y), batch_size)]
        return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


if __name__ == '__main__':
    print('rho_low rho_high high/low F6 F7')
    print(thresholds())
