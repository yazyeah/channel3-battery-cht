"""Thermal trade-off at fixed locations. Original cells and coolant passages remain intact."""
import sys,json
from pathlib import Path
import numpy as np
from audit import table,readj,ROOT
from design import screen
from recheck_screen import graph
from experiments import pair,write
from mesh import main as mesh
POS=(1,3,5,7,9,11)
def evaluate():
    answers=[]
    for mm in (.5,1.,1.5,2.,2.5,3.,3.5,4.):
        dx=mm*.001
        a=screen(POS,8,48,thick=dx)
        b,T=graph(POS,8,48,[dx]*6)
        for k in b:
            assert abs(a[k]-b[k])<1.e-7
        assert np.max(abs(T-a['T']))<1.e-7
        answers.append(dict(mm=mm,mass=6*dx*.115*.148*2698.,remaining_margin_mm=(30.-6*mm)/2,**b))
    table(ROOT/'results'/'screen'/'thickness.csv',answers)
    print([(row['mm'],round(row['peak'],3),round(row['spread'],3),round(row['mass'],3)) for row in answers])
def build():
    plans=[]
    final=[]
    for mm in [2.,3.,4.]:
        tag='_thick'+str(int(mm))
        mesh('coarse',POS,mm,tag)
        plans.extend(pair('fin_coarse'+tag,'coarse'+tag,positions=list(POS),insert_width_mm=mm))
    write('thickness',plans)
    mesh('fine',POS,4.,'_thick4')
    write('thick_endpoint',pair('fin_fine_thick4','fine_thick4',positions=list(POS),insert_width_mm=4.))
if __name__=='__main__':
    evaluate()
    if '--mesh' in sys.argv:build()

