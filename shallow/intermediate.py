"""Intermediate correlations on the twelve existing single-slot controls."""
from detector import ProfileTest
import numpy as np
import pandas as pd
from pathlib import Path
import sys


def run(root, out):
    out.mkdir(exist_ok=True, parents=True)
    test = ProfileTest()
    z = pd.read_csv(root/'registered.csv')
    u = pd.read_csv(root/'slot.csv')
    v = u[(u.depth == 0) & (u.elements_per_mm == 2) & (u.kerf == 1)].iloc[0, 8:].to_numpy(dtype=float)
    rng = np.random.default_rng(813279)
    rows = []
    for rho in [.1, .2, .25, .3, .4]:
        for rec, y in zip(z.itertuples(), z.iloc[:, 8:].to_numpy()):
            if rec.depth != -1:
                continue
            e = rng.standard_normal((1000, 241))
            for j in range(1, 241):
                e[:, j] = e[:, j]*np.sqrt(1-rho*rho)+rho*e[:, j-1]
            res = test.evaluate(y*1000-v*1000+70*e)
            rows.append(dict(first=rec.first, second=rec.second, rho=rho, trials=len(e),
                             **{k: res[k].sum() for k in ['prior', 'ungated', 'gate', 'signed', 'final']}))
        print(rho, pd.DataFrame(rows).groupby('rho')[['trials', 'prior', 'ungated', 'gate', 'signed', 'final']].sum().iloc[-1].to_dict(), flush=True)
    pd.DataFrame(rows).to_csv(out/'dct_sensitivity.csv', index=False)


if __name__ == '__main__':
    loc = Path(__file__).resolve().parent
    run(Path(sys.argv[1]) if len(sys.argv)>1 else loc.parent/'resolution_checks',
        Path(sys.argv[2]) if len(sys.argv)>2 else loc/'tables')
