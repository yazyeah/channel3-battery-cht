"""Select a simultaneous reduction of peak temperature and cell-mean spread.

This is a ranking of the width-averaged predictions. The plate still has to be
resolved for each candidate used in the separate three-dimensional study.
"""
from decimal import Decimal as D
from pathlib import Path
import argparse
import csv
import gzip
import json

ROOT = Path(__file__).resolve().parents[1]
GAPS = (1, 3, 5, 7, 9, 11)


def select(mm, nz, released=False):
    tag = 'tailored'+str(mm)
    if released:
        base = ROOT/'data/design'
        table, overview = base/f'{tag}_{nz}.csv.gz', base/(tag+'.json')
    else:
        base = ROOT/'results/screen'/tag
        table, overview = base/f'candidates_{nz}.csv.gz', base/'overview.json'
    with gzip.open(table, 'rt', encoding='utf-8', newline='') as f:
        header, *rows = csv.reader(f)
    assert len(rows)==32661
    assert header[6:8]==['peak_K','spread_K']
    widths = [tuple(map(D,row[:6])) for row in rows]
    assert len(set(widths))==len(rows)
    assert all(sum(w)==6*mm for w in widths)
    original = widths.index((D(mm),)*6)
    peak = [D(row[6]) for row in rows]
    spread = [D(row[7]) for row in rows]
    improve_p = peak[original]-min(peak)
    improve_s = spread[original]-min(spread)
    assert improve_p>0 and improve_s>0
    gains = [((peak[original]-p)/improve_p, (spread[original]-s)/improve_s)
             for p,s in zip(peak,spread)]
    order = sorted(range(len(rows)), key=lambda j:min(gains[j]), reverse=True)
    chosen,second = order[:2]
    assert min(gains[chosen])>min(gains[second])>0
    assert all(p>peak[chosen] or s>spread[chosen] or j==chosen
               for j,(p,s) in enumerate(zip(peak,spread)))
    # Independent calculation on the published nondominated set. Minimise
    # the largest loss relative to the separate single-objective optima.
    meta = json.loads(overview.read_text(encoding='utf8'))
    ref, = [item for item in meta['levels'] if item['nz']==nz]
    def regret(item):
        return max((item[k]-ref['min_'+k][k])/(ref['uniform'][k]-ref['min_'+k][k])
                   for k in ('peak','spread'))
    other = min(ref['frontier'], key=regret)
    gauges = list(map(float,widths[chosen]))
    assert other['gauges']==gauges
    assert abs(float(min(gains[chosen]))-(1.-regret(other)))<1.e-8
    assert abs(float(peak[chosen])-other['peak'])<1.e-9
    assert abs(float(spread[chosen])-other['spread'])<1.e-9
    return dict(nominal_mm=mm,total_mm=6*mm,nz=nz,candidates=len(rows),
                gaps=GAPS, gauges=gauges,index=chosen,peak=other['peak'],spread=other['spread'],
                peak_fraction=float(gains[chosen][0]),spread_fraction=float(gains[chosen][1]),
                fraction=float(min(gains[chosen])), runner_up=float(min(gains[second])))


def summaries(released=False):
    records=[select(mm,nz,released) for mm in (1,4) for nz in (24,48)]
    for lo,hi in [records[:2],records[2:]]:
        assert lo['gauges']==hi['gauges']
    return json.loads(json.dumps(records))


def make_mesh(row, level):
    from mesh import main as build
    from experiments import pair, write
    tag = 'joint'+str(row['nominal_mm'])
    name = level+'_'+tag
    build(level, list(GAPS), row['gauges'], '_'+tag)
    write(name,pair('fin_'+name, name, positions=list(GAPS), insert_width_mm=row['gauges']))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--released',action='store_true')
    parser.add_argument('--mesh',choices=('coarse','medium','fine'),nargs='+')
    parser.add_argument('--nominal',choices=(1,4),type=int)
    opt=parser.parse_args()
    data=summaries(opt.released)
    if opt.released:
        assert json.loads((ROOT/'data/design/joint.json').read_text('utf8'))==data
    else:
        (ROOT/'results/screen/joint.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    for record in data:
        print(record['nominal_mm'],record['nz'],record['gauges'],record['fraction'],flush=True)
        if record['nz']==48 and opt.mesh and opt.nominal in (None,record['nominal_mm']):
            for level in opt.mesh:make_mesh(record,level)
