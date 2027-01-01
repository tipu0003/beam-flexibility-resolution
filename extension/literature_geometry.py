"""Recalculate total affected length and outer span from published geometries.
Run with Python 3 in a local copy. End coordinates use mm, elements start at 1.
"""
import csv
from pathlib import Path

root = Path(__file__).resolve().parent

def elements(size, numbers):
    return [((i-1)*size, i*size) for i in numbers]

cases = [
    ('Caddemi2018', 'Fig. 6', '10.1002/stc.2194',
     'https://www.iris.unict.it/retrieve/dfe4d229-20c9-bb0a-e053-d805fe0a78d9/CaddemiCali%C3%B2CannizzaroMorassi_SCHM2018.pdf',
     'Sec. 5.2, Fig. 6 and Table 2, pp. 10-12',
     'Point idealization. The three given crack locations are 1800, 2200 and 3200 mm. Their transverse depth is not a longitudinal width.',
     4000, [(1800,1800),(2200,2200),(3200,3200)]),
    ('Hester2020Rotation','Fig. 4','10.1080/15732479.2019.1680710',
     'https://researchrepository.ucd.ie/rest/bitstreams/44096/retrieve',
     'Sec. 2.1, Figs. 1 and 4',
     'Numerical midspan case. One 180 mm reduction in the second moment of area by 30% on a 3 m beam. Coordinates follow from centering the segment. The laboratory study instead added stiffeners.',
     3000, [(1410,1590)]),
    ('Wu2021Homotopy','Case 2','10.3390/s21072366',
     'https://www.mdpi.com/1424-8220/21/7/2366',
     'Sec. 3.1, Fig. 2 and Table 1, Case 2',
     '5 m beam, eight equal elements in Fig. 2. Elements 1, 4, 5, 7 have modulus reductions of 5, 15, 10, 5 percent. Adjacent 4 and 5 form a single continuous interval.',
     5000,elements(625,[1,4,5,7])),
    ('Shen2022Static','Fig. 2','10.3389/fmats.2022.918069',
     'https://www.frontiersin.org/journals/materials/articles/10.3389/fmats.2022.918069/full',
     'Sec. 3.1.1, Fig. 2 and text before Table 2',
     'Twelve 100 mm elements, with reductions in stiffness in elements 2, 4, 8 and 10 by 15, 60, 13 and 30 percent.',
     1200,elements(100,[2,4,8,10])),
    ('Meng2023Shear','Case 5','10.3390/app13148219',
     'https://www.mdpi.com/2076-3417/13/14/8219',
     'Sec. 3, Fig. 1 and Table 2, Scenario 5',
     '4.5 m beam in three 1.5 m elements. Corrosion depths in elements 1 and 3 are 0.8 and 1.0 mm. Depth and affected length are distinct.',
     4500,elements(1500,[1,3])),
    ('Nady2023','Case 6','10.1007/s13369-023-08019-w',
     'https://link.springer.com/content/pdf/10.1007/s13369-023-08019-w.pdf',
     'Sec. 4.1 and Table 1, Scenario 6 on p. 14158',
     '30 m divided into 60 equal 0.5 m segments. Stiffness reductions of 30, 20 and 10 percent affect elements 7, 15 and 30.',
     30000,elements(500,[7,15,30])),
    ('Nguyen2024Mid','Case 3-1','10.3390/eng5020048',
     'https://www.mdpi.com/2673-4117/5/2/48',
     'Sec. 3, Fig. 10 and Table 3, Case 3-1',
     '24 m beam. Two listed intervals retain 90 percent of their stiffness. The second interval uses the reported coordinates regardless of its superscript.',
     24000,[(8850,9150),(14850,15150)]),
    ('Lu2024Reconstruction','Fig. 11','10.3390/app142210226',
     'https://www.mdpi.com/2076-3417/14/22/10226',
     'Sec. 4.1, Figs. 7, 11 and 12',
     'Experiment. Use the 10 m middle span of a 6 + 10 + 6 m bridge. Bottom flange removed for 100 mm around -2.1 m in the published local coordinates.',
     10000,[(-2150,-2050)]),
    ('Alhumaidi2026','Ex-DS2','10.3390/app16010539',
     'https://www.mdpi.com/2076-3417/16/1/539',
     'Sec. 4.3 and Table 3, Ex-DS2',
     'Experiment. On the 0.90 m aluminum beam, width reduction extends from 0.60 to 0.65 m. Recompute 100(0.65 - 0.60)/0.90 = 5.5556 percent before rounding. Source table prints 5.60 percent.',
     900,[(600,650)]),
    ('Current study','Pair','',
     'https://github.com/tipu0003/beam-flexibility-resolution/blob/66d7e462f7e8b89c5b1662f98583f5ff31c2b9fa/mapdl.py',
     'scenarios, equiv',
     'Two 60 mm intervals centered at x/L = 0.39 and 0.47 on a 3 m beam.',
     3000,[(1140,1200),(1380,1440)]),
    ('Current study','Weak zone','',
     'https://github.com/tipu0003/beam-flexibility-resolution/blob/66d7e462f7e8b89c5b1662f98583f5ff31c2b9fa/scan_external.py',
     'configs, all 16 plane-stress validation cases',
     'One local interval of length 0.035 times 3000 mm. Local coordinates start at the zone boundary because position varies across cases.',
     3000,[(0,105)])
]

def geometry(span,intervals):
    union = []
    for lo,hi in sorted(intervals):
        assert lo<=hi
        if union and lo<=union[-1][1]:
            union[-1][1] = max(union[-1][1],hi)
        else:
            union.append([lo,hi])
    total=sum(hi-lo for lo,hi in union)
    outer=union[-1][1]-union[0][0]
    assert 0<=total<=outer<=span
    return (len(union),total,outer,round(100*total/span,2),round(100*outer/span,2))

if __name__=='__main__':
    with (root/'literature_geometry.csv').open('w',encoding='utf8',newline='') as f:
        csvout=csv.writer(f)
        csvout.writerow(['key','case','doi','primary_url','locator','inputs_and_assumptions','L_mm','intervals_mm','regions','total_mm','outer_mm','total_pct','outer_pct'])
        for key,case,doi,url,loc,notes,L,intervals in cases:
            n,s,d,t,w=geometry(L,intervals)
            csvout.writerow([key,case,doi,url,loc,notes,L,intervals,n,s,d,t,w])
            ref=key if key=='Current study' else r'\citeN{'+key+'}'
            print(f'{ref} & {case} & {L/1000:.2f} & {n} & {s:,} & {d:,} & {t:.2f} & {w:.2f}'+r'\\')
