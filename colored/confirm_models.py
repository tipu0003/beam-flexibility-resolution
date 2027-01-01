"""Blind numerical transfer, MAPDL 2024 R1. Run from a fresh output directory."""
import sys, os, csv
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'resolution_checks'))
import mapdl_checks as m

def designs():
    pairs=[(519,723),(804,407),(315,447),(807,462),(508,774),(731,650),
           (507,680),(815,310),(395,491),(830,417),(364,899),(764,615),
           (567,790),(712,377),(452,598),(800,384),(329,697),(732,648),
           (540,873),(628,393),(494,598),(897,466),(574,690),(711,618)]
    for a,b in pairs:
        for dep in [-1,4,7,10]:yield (2,1,a,b,dep)

if __name__=='__main__':
    with m.ThreadPoolExecutor(max_workers=int(os.environ.get('N_WORKERS',5))) as ex:
        with (m.P/'confirmation.csv').open('x',newline='') as f:
            writer=csv.writer(f)
            writer.writerow(['elements_per_mm','kerf','first','second','depth','elements','left_N','right_N']+[f'y{i}' for i in range(241)])
            for row in ex.map(m.solution,list(designs())):
                writer.writerow(row)
                f.flush()
