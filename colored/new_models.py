"""Blind numerical transfer, MAPDL 2024 R1. Run from a fresh output directory."""
import sys, os, csv
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'resolution_checks'))
import mapdl_checks as m

def designs():
    rng=m.np.random.default_rng(718251)
    for j in range(48):
        if j%3!=2:
            a,b=int(rng.integers(301,600)),int(rng.integers(601,900))
        else:
            a=int(rng.integers(301,495))
            b=int(rng.integers(a+80,600))
        if j%2:a,b=1200-a,1200-b
        for dep in [-1,1,2,4,7,10] if j<36 else [-1,4,7,10]:
            yield (2,1 if j<36 else 2,a,b,dep)

if __name__=='__main__':
    with m.ThreadPoolExecutor(max_workers=int(os.environ.get('N_WORKERS',5))) as ex:
        with (m.P/'transport.csv').open('x',newline='') as f:
            writer=csv.writer(f)
            writer.writerow(['elements_per_mm','kerf','first','second','depth','elements','left_N','right_N']+[f'y{i}' for i in range(241)])
            for row in ex.map(m.solution,list(designs())):
                writer.writerow(row)
                f.flush()
