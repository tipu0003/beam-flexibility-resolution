"""Descriptive test of sensitivity to an independent slope at 600 mm.
Run beside independent_check.py. The alternative nuisance fit is a diagnostic
only and never changes a decision or a critical value in the frozen rule.
"""
from independent_check import Path, sys, np, pd, records, beam, hinge, residual, square, signed

def check(repo):
    meas, _ = records(repo)
    x = np.arange(1,240)/240
    y = meas[:20,1:-1].T
    X = np.column_stack((np.ones_like(x), x, beam(x,np.arange(150,1051,50))))
    knots = np.arange(375,900,75)
    results = pd.DataFrame(dict(state=np.arange(1,21)))
    for name, nuisance in [('common',X), ('separate', np.c_[X,hinge(x,[600])])]:
        best = np.full(20,np.inf)
        loc = np.zeros(20,dtype=int)
        scores = np.zeros((20,7))
        for a in range(300,900,5):
            null = np.c_[nuisance, hinge(x,[a,a+5])]
            full = np.c_[null,hinge(x,knots)]
            rank = np.linalg.matrix_rank(full,tol=1e-10)
            k = rank - np.linalg.matrix_rank(null,tol=1e-10)
            F = (square(residual(null,y))/square(residual(full,y))-1)*(239-rank)/k
            update = F < best
            best[update] = F[update]
            loc[update] = a
        results[name+'_cell'] = loc
        results[name+'_minF'] = best
        if name=='common':
            for i, a in enumerate(loc):
                null = np.c_[X,hinge(x,[a,a+5])]
                for j, pos in enumerate(knots):
                    scores[i,j] = signed(null,hinge(x,pos),y[:,i:i+1])[0]
            for pos, t in zip(knots,scores.T):
                results['t'+str(pos)] = t
    return results

if __name__=='__main__':
    root = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent
    print(check(root.parent).to_csv(index=False,float_format="%.10g"),end="")
