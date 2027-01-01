"""Cross-check DCT cutoffs by gamma mixtures and sampled generalized eigenvalues.

The mixture gives nonnegative weights and a tail error no larger than the
discarded mixture mass, apart from floating-point rounding. The eigenvalue
check samples cells and correlations. The proof, not this sample, covers
every pair.
"""
from dct_bound import DCTTest, thresholds, N, BANDS, CELLS, SPLIT, AC, AF
from scipy.linalg import eigvalsh
from scipy.fft import idct
from scipy.special import betainc
import numpy as np
import pandas as pd
import sys
from pathlib import Path


def mixture(w):
    b = np.min(w)
    a = 1-b/w
    p = np.zeros(5001)
    p[0] = np.exp(.5*np.sum(np.log(b/w)))
    q = np.zeros_like(p)
    update = np.ones_like(w)
    total = p[0]
    for j in range(1, len(p)):
        if total > 1-3e-13:
            return b, len(w)/2+np.arange(j), p[:j]
        update *= a
        q[j] = .5*update.sum()
        p[j] = p[:j]@q[j:0:-1]/j
        total += p[j]
    raise ArithmeticError('Mixture did not converge')


def _prob(v, w, cutoff):
    b1, a1, p1 = mixture(v)
    b2, a2, p2 = mixture(w)
    return p1@betainc(a2[None, :], a1[:, None], b1/(b1+cutoff*b2))@p2


def audit_cutoffs():
    rows = []
    for l, r, g, h6, h7 in thresholds():
        weight = lambda x, i, d: 1/(1+4*x*np.sin(np.pi*i/(2*d))**2/(1-x)**2)
        high = weight(l, np.arange(120, 239), 239)
        low = weight(l, np.arange(12, 120), 239)
        errors = [_prob(high, low, g)-AC]
        for k, h in [(6, h6), (7, h7)]:
            neg = weight(r, np.arange(6+k, 240), 240)
            errors.append(_prob(np.ones(k), neg, h*k/(234-k))-AF)
        rows.append([l, r, *errors])
    tab = pd.DataFrame(rows, columns=['rmin', 'rmax', 'tail_minus_target_DCT',
                                      'tail_minus_target_F6', 'tail_minus_target_F7'])
    assert np.max(tab.values[:, 2:]) < 1e-11 and np.min(tab.values[:, 2:]) > -5e-8
    return tab


def audit_eigenvalues():
    test = DCTTest()
    C = idct(np.eye(N), axis=0, norm='ortho')
    lo = C[:, :SPLIT]
    hi = C[:, SPLIT:]
    I = np.eye(N)
    rows = []
    for j in [0, 14, 15, 28, 39, 59, 60, 74, 93, 105, 119]:
        k = test.K[j]
        q = test.M.reshape(N, 120, -1)[:, j, :]
        Q = I-q@q.T
        P = q[:, 5:]@q[:, 5:].T
        L = test.L.reshape(120, 120, -1)[:, j, :]
        H = test.H.reshape(119, 120, -1)[:, j, :]
        BL = lo@(np.eye(120)-L@L.T)@lo.T
        BH = hi@(np.eye(119)-H@H.T)@hi.T
        for l, r, g, h6, h7 in thresholds():
            c = (h6 if k == 6 else h7)*k/(234-k)
            for rho in [l, (l+r)/2, r]:
                # Build the inverse directly from a dense Toeplitz covariance.
                R = rho**np.abs(np.arange(N)[None, :]-np.arange(N)[:, None])
                D = np.linalg.inv(R)
                f_eig = eigvalsh(P-c*Q, D)
                g_eig = eigvalsh(BH-g*BL, D)
                bound = (1+rho)/(1-rho)
                raw = (1-rho*rho)/(1+rho*rho-2*rho*np.cos(np.pi*np.arange(239)/239))
                fw = (1-rho*rho)/(1+rho*rho-2*rho*np.cos(np.pi*np.arange(6+k, 240)/240))
                ratios = [f_eig[-1]/bound, np.min(-f_eig[:234-k]/(c*fw)),
                          np.max(g_eig[::-1][:119]/raw[120:]), np.min(-g_eig[:108]/(g*raw[12:120]))]
                assert max(ratios[::2]) <= 1+1e-8 and min(ratios[1::2]) >= 1-1e-8
                rows.append([CELLS[j]*1200, k, l, r, rho, *ratios])
    tab = pd.DataFrame(rows, columns=['left_mm', 'k', 'rmin', 'rmax', 'rho',
                                      'max_F_pos', 'min_F_neg', 'max_DCT_pos', 'min_DCT_neg'])
    return tab


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    t = audit_cutoffs()
    print(t.to_string(index=False), flush=True)
    t.to_csv(out/'dct_cutoff_check.csv', index=False, float_format='%.9g')
    e = audit_eigenvalues()
    summary = e.groupby(['rmin', 'rmax']).agg(cases=('rho', 'size'), max_F_pos=('max_F_pos', 'max'),
        min_F_neg=('min_F_neg', 'min'), max_DCT_pos=('max_DCT_pos', 'max'), min_DCT_neg=('min_DCT_neg', 'min'))
    print(summary.to_string(), flush=True)
    summary.to_csv(out/'dct_eigen_check.csv', float_format='%.12g')


if __name__ == '__main__':
    run(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'tables')
