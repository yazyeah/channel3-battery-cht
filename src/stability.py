"""Match residual histories to the Fluent transcript and measure monitor ranges."""
from decimal import Decimal, localcontext
from pathlib import Path
import csv
import json
import math
import re
import sys

from audit import ROOT, readj, table

R = ROOT/'results'


def transcript(filepath, n):
    lines = {}
    for row in filepath.read_text(encoding='utf8', errors='replace').splitlines():
        parts = row.split()
        if len(parts) < n+2 or not parts[0].isdigit():
            continue
        if not all(re.fullmatch(r'\d\.\d+[Ee][+-]\d+', e) for e in parts[1:n+1]):
            continue
        step = int(parts[0])
        if step < 1:
            continue
        data = list(map(Decimal, parts[1:n+1]))
        if step in lines:
            assert lines[step] == data
        lines[step] = data
    return lines


def record(job):
    folder = ROOT/'work'/job
    out = R/job
    totals = readj(out/'summary.json')
    residual = readj(folder/'residual.json')['equations']
    labels = ['continuity','x-velocity','y-velocity','z-velocity','energy']
    if readj(folder/'config.json').get('model') != 'laminar':
        labels += ['k','omega']
    criteria = [Decimal(str(residual[key]['absolute_criteria'])) for key in labels]
    assert all(residual[k]['check_convergence'] and residual[k]['monitor'] for k in labels)
    assert all(v == Decimal('1e-8' if i == 4 else '2e-7') for i,v in enumerate(criteria))
    (file,) = folder.glob('*.trn')
    steps = transcript(file,len(labels))
    last = int(totals['iterations'])
    with (out/'residuals.csv').open(encoding='utf-8-sig') as f:
        header,*rows = csv.reader(f)
    assert len(rows) == len(steps) == last
    for index, row in enumerate(rows,1):
        assert int(row[0]) == index and list(map(Decimal,row[1:])) == steps[index], (job,index)
    hist = json.loads((folder/'history.json').read_text(), parse_float=Decimal)[-3:]
    assert [v['iteration'] for v in hist] == [last-50,last-25,last]
    assert [v['stage'] for v in hist] == ['solve','confirmation','confirmation']
    window = range(last-50,last+1)
    margins = [max(steps[t][i] for t in window)/tol for i,tol in enumerate(criteria)]
    assert max(margins) <= 1., (job, margins)
    assert all(steps[v['iteration']]==v['residuals'] for v in hist)
    def observations(e):
        def mean(k,names):
            return sum(e[k][x] for x in names) / Decimal(len(names))
        return (e['temp_max']['cells'],mean('pressure',e['inlets'])-mean('pressure',e['outlets']),
                mean('port_temp',e['outlets']),max(e['vmax'].values()),
                max(e['temp_max'][k] for k in ('aluminium','cap')),abs(e['heat']['Net']))
    with localcontext() as ctx:
        ctx.prec=42
        series = [observations(v['values']) for v in hist]
        delta = [float(max(x)-min(x)) for x in zip(*series)]
    for key,val in zip(('stability_T','stability_pressure','stability_Tout'),delta):
        assert abs(totals[key]-val) < 2.e-12, (job,key,val,totals[key])
    assert abs(float(series[-1][0])-totals['t_peak']) < 1.e-9
    assert abs(float(series[-1][1])-totals['pdrop']) < 1.e-7
    assert abs(float(series[-1][3])-totals['vmax']) < 1.e-9
    key = margins.index(max(margins))
    return dict(study=job[:-2],iterations=last,first=last-50,mid=last-25,
                monitored=len(labels),peak_cell_span_K=delta[0],static_drop_span_Pa=delta[1],
                mean_outlet_span_K=delta[2],peak_velocity_span_m_s=delta[3],
                peak_plate_span_K=delta[4],max_net_heat_W=float(max(x[-1] for x in series)),
                max_ratio=float(margins[key]),limiting_equation=labels[key],
                last_ratio=float(max(x/y for x,y in zip(steps[last],criteria))))


def collect():
    data = []
    for file in sorted((R/'paired').glob('*/summary.json')):
        pair = readj(file)
        a,b = [record(job) for job in pair['runs']]
        assert a == b
        data.append(a)
    assert data
    table(R/'verification'/'stability.csv', data)
    print(len(data),'matched pairs, full transcripts from',sum(x['iterations'] for x in data)*2,'iterations')
    for key in ['peak_cell_span_K','static_drop_span_Pa','peak_velocity_span_m_s','max_ratio','last_ratio']:
        v = max(data,key=lambda r:r[key])
        print(key, v['study'], v[key])


if __name__=='__main__':
    collect()
