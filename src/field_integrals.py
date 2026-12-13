"""Integrate the fine outlet fluxes, graded feet and hot active volumes.
Run with --published to use the compact public inputs without a Fluent installation.
"""
from pathlib import Path
import csv
import gzip
import io
import sys
import math
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.cm import ScalarMappable
from plates import ROOT, cm, new, save, INK
from audit import table, readj, write, sha

RES = ROOT / 'results'
OUT = RES / 'field_integrals'
PUBLIC = ROOT / 'data/field_integrals'
FIG = ROOT / 'report/figures'
GAPS = [1, 3, 5, 7, 9, 11]
FEET = ['even', 'joint1', 'thick4', 'joint4']
ACTIVE = {'thick4': (GAPS, 4), 'eight': ([1, 2, 4, 5, 7, 8, 10, 11], 3)}
VOLUME = .336 * .148 * .115


def emit_input(name, columns, raw):
    stream = io.StringIO(newline='')
    np.savetxt(stream, raw, delimiter=',', header=','.join(columns), comments='', fmt='%.17g')
    f = OUT / (name + '.csv.gz')
    f.write_bytes(gzip.compress(stream.getvalue().encode('ascii'), compresslevel=6, mtime=0))
    assert np.array_equal(raw, np.loadtxt(f, skiprows=1, delimiter=','))


def close(x, y, tol=1.e-8):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def finalise(fig, name):
    fig.canvas.draw()
    box = fig.get_tightbbox(fig.canvas.get_renderer())
    assert min(box.x0, box.y0) >= 0 and box.x1 <= fig.get_figwidth() and box.y1 <= fig.get_figheight(), box
    save(fig, name, FIG)


def limits(low, high):
    return TwoSlopeNorm(vcenter=0., vmin=low, vmax=high) if low<0 and low!=-high else Normalize(low, high)


def scale(fig, box, cmap, low, high, ticks, vertical=False):
    cb = fig.colorbar(ScalarMappable(norm=limits(low, high), cmap=cmap),
                      orientation='vertical' if vertical else 'horizontal',
                      cax=fig.add_axes(box), ticks=ticks, format='%g')
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2, pad=2.1)


def outlet(published):
    path = ROOT / 'data/sensitivity/outlet_faces.csv.gz' if published else RES / 'profiles/outlet_faces.csv.gz'
    with gzip.open(path, 'rt', encoding='utf-8-sig') as stream:
        rec = [r for r in csv.DictReader(stream) if r['model'] == 'sst' and r['grid'] == 'fine']
    data = []
    w, h = 160., 103.
    fig = new(w, h)
    rho, cp, tin = 1073.55, 3281., 293.15
    for i, port in enumerate('abc'):
        rows = [r for r in rec if r['port'] == port]
        assert len(rows) == len({r['index'] for r in rows}) == 477
        a, m, u, t = np.array([[float(r[key]) for key in
                    ('area_mm2', 'mass_kg_s', 'u_normal_m_s', 'T_K')] for r in rows]).T
        poly = np.array([[[float(r[f'x{j}_mm']), float(r[f'z{j}_mm'])] for j in range(4)] for r in rows])
        x, z = poly.transpose(2, 0, 1)
        close(.5 * np.abs((x*np.roll(z,-1,1)-z*np.roll(x,-1,1)).sum(axis=1)), a, 2.e-8)
        a *= 1.e-6
        close(a.sum(), math.pi*.005**2, 2.e-14)
        close(m, rho*a*u, 1.e-13)
        ub, ta = np.average(u, weights=a), np.average(t, weights=a)
        close(ub, .128)
        assert min(u) > 0 and min(t) > tin
        q = cp*m*(t-tin)
        apparent = cp*m.sum()*(ta-tin)
        covariance = rho*cp*(u-ub)*(t-ta)
        close((a*covariance).sum(), q.sum()-apparent)
        select = u >= .128
        area, mass, power = [100.*v[select].sum()/v.sum() for v in (a, m, q)]
        data.append(dict(port=port.upper(), faces=len(m), area_pct=area, mass_pct=mass,
                        power_pct=power, sensible_W=q.sum(), area_estimate_W=apparent,
                        bias_W=apparent-q.sum(), covariance_W=(a*covariance).sum()))
        center = 26.5+53.5*i
        fig.text(center/w, 99.9/h, 'Passage '+port.upper(), va='center', ha='center',
                 fontsize=9.4, fontweight='bold')
        for values, bottom, cmap, low, high in [
                (q/a/1.e3, 60., cm.batlow, 0., 640.),
                (covariance/1.e3, 11., cm.vik, -600., 50.)]:
            assert low < min(values) < max(values) < high
            ax = fig.add_axes([(center-18.3)/w, bottom/h, 36.6/w, 36.6/h])
            ax.set(xlim=(-5.06,5.06), ylim=(-5.06,5.06), aspect='equal')
            ax.axis('off')
            ax.add_collection(PolyCollection(poly, array=values, cmap=cmap, norm=limits(low, high),
                              edgecolors='none', linewidths=0., antialiased=False, rasterized=True))
    for y, label, cmap, ticks in [
            (53.8, r'(a)  Sensible flux  (kW m$^{-2}$)', cm.batlow, np.arange(0,641,160)),
            (5.0, r'(b)  Covariance term  (kW m$^{-2}$)', cm.vik, [-600,-300,0,25,50])]:
        fig.text(3/w, (y+1.)/h, label, fontsize=9., ha='left', va='center')
        scale(fig, [60/w, y/h, 94/w, 2.6/h], cmap, ticks[0], ticks[-1], ticks)
    finalise(fig, 'outlet_power')
    table(OUT/'outlet_power.csv', data)
    q = math.fsum(row['sensible_W'] for row in data)
    b = math.fsum(row['bias_W'] for row in data)
    if not published:
        metrics = readj(RES/'sst_fine_a/summary.json')
        close(q, metrics['qcp'], 1.e-7)
    return dict(sensible_W=q, apparent_W=q+b, bias_W=b, bias_pct=100*b/q)


def sheet_inputs(published):
    if published:
        return np.loadtxt(PUBLIC/'feet.csv.gz', skiprows=1, delimiter=',')
    outputs = []
    for name in FEET:
        stem = 'fin_medium_'+name
        base = RES/'interfaces'/(stem+'_a')
        with np.load(base/'surface.npz') as f:
            assert list(f['positions']) == GAPS
            close(f['y'], np.linspace(-74.,74.,29))
            flux = np.stack([f['foot'+str(k)] for k in GAPS])
        with (base/'sheets.csv').open(encoding='utf-8-sig') as s:
            ref = list(csv.DictReader(s))
        assert [int(r['gap']) for r in ref] == GAPS
        widths = np.array([float(r['thickness_mm']) for r in ref])
        rates = np.array([float(r['to_plate_W']) for r in ref])
        close(flux.mean(axis=(1,2))*.148*widths*.001, rates)
        outputs.append(np.column_stack([widths, rates, flux.reshape(6,-1)]))
    matrix = np.vstack(outputs)
    emit_input('feet', ['width_mm', 'rate_W']+
               [f'q_{s}_{j}_W_m2' for s in ['left','right'] for j in range(1,29)], matrix)
    return matrix


def routes(published):
    inputs = sheet_inputs(published)
    assert inputs.shape == (24,58)
    widths, heat = inputs[:,0].reshape(4,6), inputs[:,1].reshape(4,6)
    q = inputs[:,2:].reshape(4,6,2,28)*.001
    close(widths.sum(axis=1), [6,6,24,24])
    close(q.mean(axis=(2,3))*widths*.148, heat)
    w, h = 160., 89.
    fig = new(w,h)
    rows = []
    for col, (nominal, absmin, absmax, delta) in enumerate([(1,90.,125.,5.), (4,25.,50.,2.5)]):
        j = 2*col+1
        x0 = 13.+78.*col
        fig.text((x0+26.)/w,86./h,f'{6*nominal} mm total thickness',fontweight='bold',
                 ha='center',va='center',fontsize=9.4)
        diff = q[j]-q[j-1]
        change = heat[j]-heat[j-1]
        for gap, field, dh in zip(GAPS,diff,change,strict=True):
            rows.append(dict(total_mm=6*nominal, gap=gap, change_W=dh,
                        min_change_kW_m2=field.min(), mean_change_kW_m2=field.mean(),
                        max_change_kW_m2=field.max()))
        for row, (field, bottom, title, lo, hi, cmap) in enumerate([
                (q[j], 50., 'Graded flux', absmin, absmax, cm.batlow),
                (diff, 8., 'Graded minus equal', -delta, delta, cm.vik)]):
            assert lo <= field.min() < field.max() <= hi
            fig.text((x0+27.)/w,(bottom+29.6)/h,title+r'  (kW m$^{-2}$)',ha='center',va='center')
            ax = fig.add_axes([x0/w,bottom/h,53./w,25.8/h])
            for g in range(6):
                ax.pcolormesh(np.linspace(g+.08,g+.92,3),np.linspace(-74,74,29),
                             field[g].T,vmin=lo,vmax=hi,cmap=cmap,shading='flat',
                             edgecolors='none',rasterized=True)
            ax.set(xlim=(0,6),ylim=(-74,74),xticks=np.arange(6)+.5,xticklabels=GAPS,
                   yticks=[-74,0,74])
            if not col:
                ax.set_ylabel(r'$y$ (mm)',labelpad=0)
            else:
                ax.tick_params(axis='y',labelleft=False,left=False)
            ticks = [90,100,110,120,125] if not row and not col else np.linspace(lo,hi,5)
            if not row and col:
                ticks = [25,30,35,40,45,50]
            scale(fig, [(x0+54.8)/w, bottom/h, 2.6/w, 25.8/h], cmap, lo, hi, ticks, True)
    finalise(fig,'graded_feet')
    table(OUT/'graded_feet.csv', rows)
    return dict(light_gap1_flux=rows[0]['mean_change_kW_m2'],heavy_gap1_flux=rows[6]['mean_change_kW_m2'])


def active_inputs(published, grid, nx, ny, nz):
    a = np.linspace(0.,1.,nz+1)
    z = 115.*(a-.38*np.sin(2*np.pi*a)/(2*np.pi))
    y = np.linspace(-74.,74.,ny+1)
    v = np.broadcast_to(np.diff(z)[:,None,None]*np.diff(y)[None,:,None]*(28./nx)*1.e-9,
                       (nz,ny,12*nx))
    close(v.sum(),VOLUME,1.e-13)
    matrix, edges = [], []
    mid = lambda t:.5*(t[1:]+t[:-1])
    for name, (gaps, width) in ACTIVE.items():
        edge = [np.linspace(3.+28.*i+width*sum(g<=i for g in gaps),
                            31.+28.*i+width*sum(g<=i for g in gaps), nx+1) for i in range(12)]
        edges.append(edge)
        close(edge[-1][-1],363.)
        if published:
            continue
        job = f'fin_{grid}_{name}_a'
        config = readj(ROOT/'work'/job/'config.json')
        assert config['positions']==gaps and config['insert_width_mm']==width
        assert readj(ROOT/'work/mesh'/(config['mesh']+'.json'))['settings'][-3:]==[nx,ny,nz]
        summary = readj(RES/job/'summary.json')
        with np.load(ROOT/'work'/job/'mapped.npz') as f:
            mask = f['zone']==5
            T = f['T'][mask]
            vol = f['vol'][mask]
            xyz = f['xyz'][mask].reshape(v.shape+(3,))
        close(np.average(T,weights=vol),summary['t_mean'],2.e-7)
        close(T.max(),summary['t_peak'],1.e-10)
        close(vol,v.ravel(),5.e-15)
        close(vol.sum(),VOLUME,1.e-12)
        for k,positions in enumerate([np.concatenate([mid(x) for x in edge])[None,None,:],
                                      mid(y)[None,:,None],mid(z)[:,None,None]]):
            close(xyz[:,:,:,k],np.broadcast_to(positions,v.shape),2.e-6)
        for level in (305.,306.,306.5):
            close(vol[T>level].sum()/vol.sum(),v.ravel()[T>level].sum()/v.sum(),1.e-9)
        matrix.append(T)
    if published:
        data = np.loadtxt(PUBLIC/('active_'+grid+'.csv.gz'),skiprows=1,delimiter=',')
    else:
        data = np.column_stack(matrix)
        emit_input('active_'+grid, ['six_4mm_K','eight_3mm_K'], data)
    assert data.shape==(v.size,2) and np.isfinite(data).all()
    return data,v,edges,y,z


def percentiles(temperature, volumes, targets):
    """Smallest temperature with cumulative volume at least the target fraction."""
    ix = temperature.argsort()
    weights = volumes[ix]
    total = math.fsum(weights)
    # Use cumulative sums only to find a starting index. A full half-stack can
    # lie exactly on a percentile. Re-sum both sides of that crossing accurately.
    guess = np.searchsorted(np.cumsum(weights), np.asarray(targets)*total)
    output = []
    for p, i in zip(targets, guess, strict=True):
        i = min(int(i), len(weights)-1)
        threshold = p*total
        while i and math.fsum(weights[:i]) >= threshold:
            i -= 1
        while math.fsum(weights[:i+1]) < threshold:
            i += 1
        value = temperature[ix[i]]
        assert math.fsum(volumes[temperature<value]) < threshold <= math.fsum(volumes[temperature<=value])
        output.append(value)
    return output


def hot(published):
    rows = []
    w,h = 160.,52.
    fig = new(w,h)
    for grid,nx,ny,nz in [('coarse',4,20,24),('medium',5,28,34),('fine',6,34,44)]:
        data,vol,edges,y,z = active_inputs(published,grid,nx,ny,nz)
        weights = vol.ravel()/vol.sum()
        for col,key in enumerate(ACTIVE):
            temp = data[:,col]
            quantiles = percentiles(temp, vol.ravel(), [.5,.9,.95,.99])
            frac = [100.*weights[temp>t].sum() for t in (305.,306.,306.5)]
            rows.append(dict(grid=grid,layout=key,volumes=len(temp),active_m3=vol.sum(),
                        mean_K=np.average(temp,weights=weights),peak_K=temp.max(),
                        T50_K=quantiles[0],T90_K=quantiles[1],T95_K=quantiles[2],T99_K=quantiles[3],
                        over305_pct=frac[0],over306_pct=frac[1],over306p5_pct=frac[2]))
            if grid!='fine':
                continue
            hp = 100.*np.einsum('kij,k->ij',(temp.reshape(vol.shape)>306.),np.diff(z))/115.
            close(hp.mean(),frac[1])
            assert hp.min()>=0 and hp.max()<=35.
            x0 = 12.4+76.*col
            ax = fig.add_axes([x0/w,15.5/h,69./w,28.37/h])
            ax.set_facecolor('#c7cdd0')
            for i,x in enumerate(edges[col]):
                ax.pcolormesh(x,y,hp[:,nx*i:nx*(i+1)],cmap=cm.batlow,vmin=0.,vmax=35.,
                              shading='flat',antialiased=False,rasterized=True)
                ax.text(x.mean(),84,str(i+1),ha='center',va='center',fontsize=7.3)
            ax.set(xlim=(3,363),ylim=(-74,74),xticks=[3,93,183,273,363],yticks=[-74,0,74])
            ax.set_aspect('equal',adjustable='box')
            if not col:
                ax.set_ylabel(r'$y$ (mm)',labelpad=0)
            else:
                ax.tick_params(axis='y',labelleft=False,left=False)
            fig.text((x0+34.5)/w,49.6/h,['Six sheets, 4 mm','Eight sheets, 3 mm'][col],
                     ha='center',va='center',fontweight='bold',fontsize=9.4)
    fig.text(.53,8.0/h,r'$x$ (mm)',va='center',ha='center')
    fig.text(.02,5./h,'Height above 306 K (%)',va='center',ha='left',fontsize=9.)
    scale(fig,[43/w,4.35/h,111/w,2.3/h],cm.batlow,0,35,[0,5,10,15,20,25,30,35])
    finalise(fig,'active_height')
    table(OUT/'active_volume.csv',rows)
    return dict(active_pct_change=rows[-2]['over306_pct']-rows[-1]['over306_pct'],
                active_cm3_change=.01*(rows[-2]['over306_pct']-rows[-1]['over306_pct'])*VOLUME*1e6,
                t95_change=rows[-2]['T95_K']-rows[-1]['T95_K'])


def run(published):
    OUT.mkdir(exist_ok=True,parents=True)
    vals = dict(**outlet(published),**routes(published),**hot(published))
    for key, mm, k in [('x',14.,14.9),('y',74.,14.9),('z',115.,.9)]:
        vals['slab_'+key] = 24000.*(.001*mm)**2/(2.*k)
    vals['k_ratio'] = 14.9/.9
    origins = [OUT/(name+'.csv') for name in ['outlet_power','graded_feet','active_volume']]
    images = [FIG/(name+'.png') for name in ['outlet_power','graded_feet','active_height']]
    write(OUT/'integrals.json',dict(values=vals,files={p.name:sha(p) for p in origins+images}))
    print(vals)


def bind_values(bind,addtable):
    record = readj(OUT/'integrals.json')
    for fname,code in record['files'].items():
        assert sha((OUT if fname.endswith('.csv') else FIG)/fname)==code
    for k,v in record['values'].items():
        prec = {'slab_x':3, 'sensible_W':3,'apparent_W':3,'active_cm3_change':1, 't95_change':3}.get(k,2)
        bind('field_'+k,v,prec,'field_integrals/integrals.json')
    def tab(source,fields,prefix):
        rows = []
        with (OUT/(source+'.csv')).open(encoding='utf8') as stream:
            for i,row in enumerate(csv.DictReader(stream)):
                cols = prefix(row)
                for name,d in fields:
                    cols.append(bind('field_'+source+str(i)+'_'+name, float(row[name]), d,
                                     'field_integrals/'+source+'.csv'))
                rows.append(cols)
        return rows
    addtable('SensibleRows',tab('outlet_power',[
             ('area_pct',2),('mass_pct',2),('power_pct',2),('sensible_W',3),
             ('area_estimate_W',3),('bias_W',3)],lambda r:[r['port']]))
    addtable('VolumeRows',tab('active_volume',[
             ('T90_K',3),('T95_K',3),('T99_K',3),('over305_pct',2),('over306_pct',2),
             ('over306p5_pct',2)],lambda r:[r['grid'].title(),
             r'\(6\times4\)' if r['layout']=='thick4' else r'\(8\times3\)']))


if __name__=='__main__':
    run('--published' in sys.argv)
