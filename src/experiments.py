"""Predeclare the configurations and generate each geometry once per refinement level."""
from geometry import ROOT
from mesh import main as build
from pathlib import Path
import json

def write(name,items):
    path=ROOT/'work'/f'{name}.json'
    path.write_text(json.dumps(items,indent=2))
    print('Wrote',path,len(items),'runs.')

def pair(stem,mesh,**cfg):
    return [dict(job=f'{stem}_{letter}',mesh=mesh,worker='solve',extra=cfg) for letter in 'ab']

def make():
    screen=json.loads((ROOT/'results/screen/summary.json').read_text())
    assert screen['best_repeat']
    finpos={k:list(map(int,screen[v].split('-'))) for k,v in [('even','pick'),('near','second')]}
    finpos['bank']=[1,2,3,4,5,6]
    designs=[]
    for grid,kind in [('coarse','even'),('coarse','bank'),('coarse','near'),('medium','even'),('medium','near')]:
        tag='_'+kind
        build(grid,positions=finpos[kind],tag=tag)
        designs.extend(pair('fin_'+grid+tag,grid+tag,positions=finpos[kind],insert_width_mm=1.))
    write('designs',designs)
    study=[]
    for name,cfg in [('laminar',dict(model='laminar')),('low',dict(velocities=[.064]*3)),('high',dict(velocities=[.192]*3)),
                      ('reverse',dict(reverse='abc')),('counter',dict(reverse='b')),('ambient',dict(ambient=293.15)),
                      ('ratio',dict(ratio=1.))]:
        study.extend(pair(name+'_coarse','coarse',**cfg))
    write('sensitivity',study)
    write('reference',pair('laminar_fine','fine',model='laminar'))
    write('design_fine',pair('fin_fine_even','fine_even',positions=finpos['even'],insert_width_mm=1.))

if __name__=='__main__':make()
