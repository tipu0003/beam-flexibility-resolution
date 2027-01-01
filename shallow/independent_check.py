"""Separate linear algebra and quadrature audit of ProfileTest.

Run beside detector.py with python independent_check.py or supply the path
of the shallow directory. No detector routines enter the reference values.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import sys
import json
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.special import roots_legendre, betaincinv

def quantile(df1, df2, prob):
    """Upper-tail F quantile by inversion of the beta distribution."""
    z = betaincinv(df2 / 2, df1 / 2, prob)
    return (1 / z - 1) * df2 / df1

def critical(a, b, tail, order):
    """Solve the weighted chi-square comparison by fixed Gauss-Legendre
    quadrature of the amplitude and phase on the unit interval, then bisect.
    """
    u, w = roots_legendre(order)
    v = (1 + u) / (1 - u)
    w = 2 * w / ((1 - u)**2 * v * np.pi)
    A = v[:, None] * a
    B = v[:, None] * b
    arg = np.arctan(A).sum(axis=1)
    mag = w * np.exp(-.25 * np.log1p(A*A).sum(axis=1))
    left, right = 0., 8.
    for _ in range(49):
        h = (left + right) / 2
        angle = .5 * (arg - np.arctan(h * B).sum(axis=1))
        radius = mag * np.exp(-.25 * np.log1p(h*h * B*B).sum(axis=1))
        if .5 + np.dot(np.sin(angle), radius) > tail:
            left = h
        else:
            right = h
    return (left + right) / 2

def reference_limits(order):
    cuts = [0., .2, .25, .3, .35, .4, .45, .5]
    out = []
    for lo, hi in zip(cuts, cuts[1:]):
        w = 1 / (1 + 4*lo/(1-lo)**2 * np.sin(np.arange(239)*np.pi/478)**2)
        v = 1 / (1 + 4*hi/(1-hi)**2 * np.sin(np.arange(1,240)*np.pi/480)**2)
        gate = critical(w[120:], w[12:120], .0005, order)
        F6 = critical(np.ones(6), v[11:], .004, order)
        F7 = critical(np.ones(7), v[12:], .004, order)
        out.append([gate, F6, F7])
    return np.array(out)

def beam(x, loads):
    response = np.zeros_like(x)
    for a in np.atleast_1d(loads) / 1200:
        response += np.where(x <= a, x*(1-a)*(1-(1-a)**2-x*x),
                              (1-x)*a*(1-a*a-(1-x)**2))
    return response

def hinge(x, knots):
    return -np.maximum(0., x[:, None] - np.atleast_1d(knots)/1200)

def residual(design, vals):
    return vals - design @ np.linalg.lstsq(design, vals, rcond=1e-11)[0]

def square(vals):
    return np.einsum("ij,ij->j", vals, vals)

def signed(design, h, measurements):
    """Partial regression against each candidate, with last-term t score."""
    r = residual(design, np.column_stack((h, measurements)))
    k = h.shape[1]
    v, y = r[:, :k], r[:, k:]
    mag = square(v)**.5
    term = (v / np.where(mag < 1e-10, np.inf, mag)).T @ y
    df = len(y) - design.shape[1] - 1
    return np.max(term * np.sqrt(df / (square(y) - term**2)), axis=0)

def reference(Y, loads, limits, cut_half, cut_sign):
    x = np.arange(241) / 240.
    X = np.column_stack((np.ones_like(x), x, beam(x, loads)))
    il = np.arange(1,120)
    ir = np.arange(121,240)
    left = signed(X[il], hinge(x[il], np.arange(300,600,25)), Y[:,il].T)
    right = signed(X[ir], hinge(x[ir], np.arange(625,901,25)), Y[:,ir].T)
    half = np.minimum(left, right) > cut_half
    z = x[1:-1]
    y = Y[:,1:-1].T
    # Direct cosine matrix instead of an FFT, DC in row zero.
    C = np.cos(np.pi/239 * np.outer(np.arange(239), np.arange(239)+.5)) * np.sqrt(2/239)
    C[0] /= np.sqrt(2)
    cy = C @ y
    minimum = np.full(len(Y), np.inf)
    location = np.zeros(len(Y), int)
    dw = np.zeros(len(Y))
    directional = np.full(len(Y), np.inf)
    whole = np.ones(len(Y), bool)
    cert = np.ones(len(Y), bool)
    for a in range(300,900,5):
        null = np.c_[X[1:-1], hinge(z,[a,a+5])]
        extra = [k for k in range(375,900,75) if k not in (a,a+5)]
        full = np.c_[null, hinge(z,extra)]
        k = len(extra)
        e = residual(full, y)
        F = (square(residual(null,y))/square(e)-1) * (234-k)/k
        whole &= F > 9 * quantile(k,234-k,.005)
        moved = F < minimum
        if np.any(moved):
            location[moved] = a
            minimum[moved] = F[moved]
            e0 = e[:, moved]
            dw[moved] = square(np.diff(e0,axis=0))/square(e0)
        aux = [350,425,500,700,775,850,a-22.5,a+27.5]
        directional = np.minimum(directional, signed(null, hinge(z,aux), y))
        spectral = C @ np.c_[null,hinge(z,np.arange(400,801,100))]
        slow = square(residual(spectral[:120], cy[:120]))
        fast = square(residual(spectral[120:,1:], cy[120:]))
        for q in limits:
            cert &= (fast > q[0]*slow) | (F > q[k-5])
    gate = np.abs(dw-2) <= 5/np.sqrt(239)
    dct = gate & cert
    prior = half | whole
    joint = prior | dct
    sign = directional > cut_sign
    return dict(prior=prior, half=half, whole9=whole, ungated=cert, gate=gate,
                dct=dct, joint=joint, signed=sign, added=dct & ~prior,
                final=joint | sign, minF=minimum, cell_left=location, dw=dw,
                signed_score=directional)

def records(repo):
    obs = pd.read_csv(repo/'extension/ma2019_aggregate.csv')
    states = -1000*obs.sum_du_mm.to_numpy().reshape(20,241)
    damaged = -1000*obs.sum_uD_mm.to_numpy().reshape(20,241)
    inc = np.array([damaged[j]-damaged[i] for i,j in combinations(range(20),2)
                    if (i<5) == (j<5)])
    single = pd.read_csv(repo/'ma2017_differences.csv')
    load = -1000*single.delta_u_mm.to_numpy().reshape(21,241)
    return np.vstack([states,inc]), load

def fresh(repo):
    frame = pd.read_csv(repo/'shallow/held.csv')
    assert len(frame) == 144
    ref = pd.read_csv(repo/'resolution_checks/slot.csv')
    u = ref.query('depth==0 and kerf==1 and elements_per_mm==2')
    assert len(u) == 1
    signals = (frame.iloc[:,8:].to_numpy() - u.iloc[0,8:].to_numpy()) * 1000
    rng = np.random.default_rng(3826434)
    out = []
    # Four independent difference profiles per error model and solution.
    for y in signals:
        for rho in (0.,.5):
            e = rng.standard_normal((4,241))
            for j in range(1,241):
                e[:,j] = rho*e[:,j-1]+np.sqrt(1-rho*rho)*e[:,j]
            out.append(y + 70*e)
    return np.vstack(out)

def main(root):
    repo = root.parent
    low, high = reference_limits(96), reference_limits(192)
    scale = np.array([1,228/6,227/7])
    crit = np.ceil(high*1e8)*1e-8*scale
    cut_half = np.sqrt(115/35*quantile(1,35,2*.02/12))
    cut_sign = np.sqrt(233/73*quantile(1,73,2*.0005/8))
    # Import only at comparison time. Nothing from the detector constructs
    # the independent designs, measurements, scores or thresholds.
    sys.path.insert(0, str(root))
    from detector import ProfileTest, DIRECTION
    primary = np.arange(150,1051,50)
    test = ProfileTest()
    delta = float(np.max(np.abs(test.crit[:,2:]-crit)))
    diff = float(np.max(np.abs(high-low)*scale))
    print(json.dumps(dict(limit_quadrature_max=diff, limit_code_max=delta,
                          half_abs=abs(cut_half-test.thalf), signed_abs=abs(cut_sign-DIRECTION))))
    assert delta < 1e-10 and diff < 1e-9
    assert abs(cut_half-test.thalf) < 1e-10 and abs(cut_sign-DIRECTION) < 1e-10
    def compare(parts, name):
        wrong, count, errors, n = {}, {}, {}, 0
        for y, loads in parts:
            n += len(y)
            ref = reference(y,loads,crit,cut_half,cut_sign)
            val = ProfileTest(loads).evaluate(y)
            for key in ref:
                if key in ('minF','dw','signed_score'):
                    errors[key] = max(errors.get(key,0.), float(np.max(np.abs(ref[key]-val[key]))))
                else:
                    wrong[key] = wrong.get(key,0) + int(np.sum(ref[key]!=val[key]))
                    if key!='cell_left':
                        count[key] = count.get(key,0) + int(np.sum(ref[key]))
        print(json.dumps(dict(sample=name,n=n,positives=count,mismatch=wrong,max_abs=errors)),flush=True)
        assert not any(wrong.values())
    states, loads = records(repo)
    compare([(states,primary)] + [(v[None,:],[m]) for m,v in zip(range(100,1101,50),loads)], "measured")
    compare([(fresh(repo),primary)], "holdout")

if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent)
