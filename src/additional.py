"""Secondary hypotheses, full CHT. Call after the uniform-thickness mesh and load plans."""
from audit import ROOT, readj
from mesh import main as mesh
from experiments import pair,write
from thickness import POS
import csv,sys

def trials(build=False):
    screen=list(csv.DictReader((ROOT/'results/screen/best_counts_high.csv').read_text().splitlines()))
    eight=next(row for row in screen if int(row['n'])==8)
    places=list(map(int,eight['positions'].split('-')))
    assert len(places)==8 and float(eight['width_mm'])==3.
    if build:
        mesh('coarse',places,3.,'_eight')
        mesh('medium',POS,4.,'_thick4')
    exp=pair('fin_coarse_eight','coarse_eight',positions=places,insert_width_mm=3.)
    write('count_trial',exp)
    write('medium4',pair('fin_medium_thick4','medium_thick4',positions=list(POS),insert_width_mm=4.))
    contact=[]
    for tt,tag in [(1.,'even'),(4.,'thick4')]:
        contact+=pair('foot_coarse_'+tag,'coarse_'+tag,positions=list(POS),insert_width_mm=tt,contact_thickness={'fin-foot':.0001})
    write('contact',contact)
    forward=[]
    for label,opts in [('low',dict(velocities=[.064]*3)),('high',dict(velocities=[.192]*3)),
                       ('ambient',dict(ambient=293.15)),('ratio',dict(ratio=1.))]:
        forward.extend(pair(label+'_coarse','coarse',**opts))
    reverse=[]
    for label,tag in [('reverse','abc'),('counter','b'),('outer','c'),('inner','a')]:
        reverse.extend(pair(label+'_coarse','coarse',reverse=tag))
    write('port_direction',reverse)
    write('loads',forward)
    write('variations',forward+reverse)
    def plan(name):return readj(ROOT/'work'/(name+'.json'))
    # Put the uniform sheet solution first so the plate field can guide redistribution.
    write('series2',plan('thickness')+exp+plan('medium4')+forward+plan('thick_endpoint'))
if __name__=='__main__':trials('--mesh' in sys.argv)
