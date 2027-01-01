"""Why does a close pair still escape? A design-specific power bound.

For iid errors, use one necessary cell and the first correlation interval.
The orthogonal numerator and denominator components are independent
noncentral chi-squares. Replacing the denominator by its central law
can only increase the probability of exceeding a positive threshold.
"""
from dct_bound import N,SPLIT
from detector import ProfileTest,DIRECTION
from scipy.fft import dct
from scipy.stats import ncf, nct
import numpy as np
import pandas as pd
from pathlib import Path
import sys


def bound(test, y):
    z = y[1:-1]
    fit = (z@test.M).reshape(120, -1)**2
    rem = z@z-fit[:, :5].sum(1)
    j = np.argmin(rem)
    signal = fit[j, 5:].sum()
    k = test.K[j]
    d = N-5-k
    uF = ncf.sf(test.crit[0, 3+k-6], k, d, signal)
    hi = dct(z, norm='ortho')[SPLIT:]
    L = test.L.reshape(SPLIT, 120, -1)[:, j, :]
    H = test.H.reshape(N-SPLIT, 120, -1)[:, j, :]
    nu = N-SPLIT-np.linalg.matrix_rank(H)
    nv = SPLIT-np.linalg.matrix_rank(L)
    high_signal = np.sum((hi-hi@H@H.T)**2)
    uG = ncf.sf(test.crit[0, 2]*nv/nu, nu, nv, high_signal)
    halves = []
    for sl, q, h in test.sides:
        delta = (y[sl]-y[sl]@q@q.T)@h
        halves.append(min(1., nct.sf(test.thalf, 115, delta).sum()))
    V=test.Z.reshape(N,8,120)[:,:,j]
    delta=z@V
    pos=np.linalg.norm(V,axis=0)>.9
    signed=min(1.,nct.sf(DIRECTION,233,delta[pos]).sum())
    cap=min(1.,uF+uG+np.prod(halves)+signed)
    return dict(cell_left=300+5*j, k=k, residual_energy=rem[j], extra_hinge_energy=signal,
                DCT_hi_energy=high_signal, F_upper=uF, DCT_upper=uG,
                halves_upper=np.prod(halves), signed_upper=signed,final_upper=cap)


def run(data, out):
    a = pd.concat([pd.read_csv(data/'registered.csv'),pd.read_csv(Path(__file__).parent/'held.csv')],ignore_index=True)
    b = pd.read_csv(data/'slot.csv')
    v = b[(b.depth == 0) & (b.elements_per_mm == 2) & (b.kerf == 1)].iloc[0, 8:].to_numpy(dtype=float)
    test = ProfileTest()
    ans = []
    for row, y in zip(a.itertuples(), a.iloc[:, 8:].to_numpy()):
        if row.depth != 4:
            continue
        ans.append(dict(first=row.first, second=row.second, **bound(test, (y-v)*1000/70)))
    tab = pd.DataFrame(ans)
    out.mkdir(exist_ok=True, parents=True)
    tab.to_csv(out/'dct_signal.csv', index=False, float_format='%.10g')
    print(tab.to_string(index=False))


if __name__ == '__main__':
    loc = Path(__file__).resolve().parent
    run(Path(sys.argv[1]) if len(sys.argv)>1 else loc.parent/'resolution_checks',
        Path(sys.argv[2]) if len(sys.argv)>2 else loc/'tables')
