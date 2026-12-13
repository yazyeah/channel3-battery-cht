"""Conservative spatial comparison of the three outlet meshes.

Coordinates are local millimetres, with x rightward and z upward. All source
faces have constant finite-volume values. Intersect the true faceted openings
before averaging. No nearest-neighbour matching or extrapolation is used.
"""
import csv
import gzip
import io
import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

from audit import readj, sha, table, write
from geometry import ROOT, BRANCHES
from cff import Pair

LEV = ('coarse', 'medium', 'fine')
RHO = 1073.55
RES = ROOT/'results'
COLUMNS = ['model', 'grid', 'port', 'index'] + [f'{c}{i}_mm' for i in range(4) for c in 'xz']
COLUMNS += ['area_mm2', 'mass_kg_s', 'u_normal_m_s', 'T_K']


def det(a, b):
    return a[..., 0]*b[..., 1] - a[..., 1]*b[..., 0]


def areas(quads):
    return det(quads, np.roll(quads, -1, axis=1)).sum(1)/2


def extract(models, rep):
    fields = {}
    for model in models:
        for grid in LEV:
            stem = model+'_'+grid
            info = readj(RES/'paired'/stem/'summary.json')
            job = stem+'_'+rep
            assert job in info['runs']
            ref = list(csv.DictReader((RES/job/'branches.csv').read_text().splitlines()))
            with Pair(ROOT/'work'/job/'Channel3.cas.h5') as pair:
                for k in BRANCHES:
                    name = 'outlet-'+k
                    v = pair.face_values(name)
                    _, ar, (n, ix) = pair.surface(name)
                    assert np.all(n == 4)
                    xyz = pair.nodes[ix].reshape(-1, 4, 3)*1000
                    assert np.allclose(xyz[:, :, 1], -79, rtol=0, atol=1.e-8)
                    points = xyz[:, :, [0, 2]]-[BRANCHES[k][0], -7.5]
                    # Preserve actual vertices. Standardise orientation and face order.
                    neg = areas(points) < 0
                    points[neg] = points[neg, ::-1]
                    assert np.allclose(areas(points), ar*1.e6, rtol=0, atol=1.e-11)
                    data = np.column_stack((points.reshape(-1, 8), ar*1.e6, -v['m'],
                                            -pair.face('V', name), v['T']))
                    order = np.lexsort(points.mean(1).round(9).T)
                    fields[model, grid, k] = data[order]
                    row, = [r for r in ref if r['branch'] == k.upper()]
                    bulk = np.average(v['T'], weights=-v['m'])
                    assert abs(bulk-float(row['Tout'])) < 1.e-9
                    assert int(row['outlet_n']) == len(data)
    return fields


def export(fields, path):
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator='\n')
    w.writerow(COLUMNS)
    for key, data in fields.items():
        w.writerows((*key, i, *r) for i, r in enumerate(data))
    path.write_bytes(gzip.compress(buf.getvalue().encode('ascii'), mtime=0))


def restore(path):
    data = {}
    with gzip.open(path, 'rt', encoding='ascii') as f:
        rows = csv.reader(f)
        assert next(rows) == COLUMNS
        for m, g, k, ix, *v in rows:
            part = data.setdefault((m, g, k), [])
            assert int(ix) == len(part)
            part.append(list(map(float, v)))
    return {key: np.array(part) for key, part in data.items()}


def clip(p, q):
    """Ordered half-plane cuts of a convex CCW polygon by a second one."""
    for u, v in zip(q, np.roll(q, -1, axis=0)):
        if not len(p):
            break
        d = det(v-u, p-u)
        # Classify near-collinear endpoints on the line for both the
        # inclusion test and interpolation, so 0 <= t <= 1 even at a vertex.
        d[np.abs(d) < 1.e-12] = 0.
        keep = d >= 0.
        if keep.all():
            continue
        line = []
        for i, x in enumerate(p):
            if keep[i] != keep[i-1]:
                t = d[i-1]/(d[i-1]-d[i])
                assert 0. <= t <= 1.
                if 0. < t < 1.:
                    line.append(p[i-1]+t*(x-p[i-1]))
            if keep[i]:
                line.append(x)
        p = np.asarray(line).reshape(-1, 2)
    return p


def segment_hull(p, q):
    """Alternate construction using only inside vertices and edge crossings."""
    u = np.roll(p, -1, axis=0)-p
    v = np.roll(q, -1, axis=0)-q
    w = q[None, :, :]-p[:, None, :]
    ip = (det(v[None, :, :], -w) >= -1.e-12).all(1)
    iq = (det(u[:, None, :], w) >= -1.e-12).all(0)
    denom = det(u[:, None, :], v[None, :, :])
    denom[np.abs(denom) < 1.e-13] = np.nan
    s = det(w, v[None, :, :])/denom
    t = det(w, u[:, None, :])/denom
    i, j = np.nonzero((s >= 0) & (s <= 1) & (t >= 0) & (t <= 1))
    points = np.vstack((p[ip], q[iq], p[i]+s[i, j, None]*u[i]))
    if len(points) < 3:
        return points
    points = points[np.sort(np.unique(points.round(11), axis=0, return_index=True)[1])]
    if len(points) < 3:
        return points
    x, y = (points-points.mean(0)).T
    return points[np.argsort(np.arctan2(y, x))]


def polygon_area(p):
    if len(p) < 3:
        return 0.
    return det(p, np.roll(p, -1, axis=0)).sum()/2


def fan_area(p):
    if len(p) < 3:
        return 0.
    u = p[1:]-p[0]
    return math.fsum(abs(det(u[:-1], u[1:])))/2


def weights(grids, alt):
    cut, area = (segment_hull, fan_area) if alt else (clip, polygon_area)
    hulls = []
    for quads in grids:
        flat = quads.reshape(-1, 2)
        hull = flat[ConvexHull(flat).vertices]
        hulls.append(hull)
        assert abs(area(hull)-25*np.pi) < 2.e-10
        assert abs(areas(quads).sum()-area(hull)) < 1.e-10
        edges = np.roll(quads, -1, axis=1)-quads
        assert np.all(det(edges, np.roll(edges, -1, axis=1)) > 0)
    aperture = cut(hulls[0], cut(hulls[2], hulls[1])) if alt else cut(cut(hulls[0], hulls[1]), hulls[2])
    bins = [cut(quad, aperture) for quad in grids[0]]
    sizes = np.array(list(map(area, bins)))
    assert np.all(sizes > 0.) and abs(sizes.sum()-area(aperture)) < 1.e-9
    result = []
    for quads in grids:
        lo, hi = quads.min(1), quads.max(1)
        operator = np.zeros((len(bins), len(quads)))
        for i, window in enumerate(bins):
            cand = ((hi >= window.min(0)) & (lo <= window.max(0))).all(1)
            for j in np.flatnonzero(cand):
                operator[i, j] = area(cut(window, quads[j]))
        assert operator.min() > -1.e-12
        operator[operator < 1.e-13] = 0.
        target = [area(cut(q, aperture)) for q in quads]
        assert np.max(abs(operator.sum(0)-target)) < 1.e-10
        assert np.max(abs(operator.sum(1)-sizes)) < 1.e-10
        result.append(operator/sizes[:, None])
    assert np.max(abs(result[0]-np.eye(len(sizes)))) < 1.e-10
    return bins, sizes, result


def projection(models, data, alt):
    grid_points = [data['sst', g, 'a'][:, :8].reshape(-1, 4, 2) for g in LEV]
    bins, sizes, ops = weights(grid_points, alt)
    # Store T relative to the uniform inlet to avoid loss of precision in differences.
    q = np.zeros((len(models), 3, len(LEV), len(bins), 2))
    for m, model in enumerate(models):
        for b, k in enumerate(BRANCHES):
            for g, grid in enumerate(LEV):
                samples = data[model, grid, k]
                assert np.max(abs(samples[:, :8].reshape(-1, 4, 2)-grid_points[g])) < 1.e-10
                ar, mass, vn, temp = samples[:, 8:].T
                assert np.isfinite(samples).all() and np.all(mass > 0)
                assert np.max(abs(areas(grid_points[g])-ar)) < 1.e-10
                speed = mass*1.e6/(ar*RHO)
                assert np.max(abs(speed-vn)) < 1.e-10
                raw = np.column_stack((vn if alt else speed, temp-293.15))*1.e3
                q[m, b, g] = ops[g]@raw
    d = np.diff(q, axis=2)
    if alt:
        rms = np.linalg.norm(d*np.sqrt(sizes[:, None]/math.fsum(sizes)), axis=-2)
    else:
        rms = np.sqrt(np.average(d**2, weights=sizes, axis=3))
    return bins, sizes, ops, q, d, rms


def rows_for(models, sizes, rms):
    rows = []
    for m, model in enumerate(models):
        for b, branch in enumerate(BRANCHES):
            rows.append(dict(model=model, port=branch.upper(), bins=len(sizes),
                             area_mm2=sizes.sum(), coverage_pct=100*sizes.sum()/(25*math.pi),
                             u_cm_mm_s=rms[m, b, 0, 0], u_mf_mm_s=rms[m, b, 1, 0],
                             T_cm_mK=rms[m, b, 0, 1], T_mf_mK=rms[m, b, 1, 1]))
    return rows


def export_patches(folder, models, bins, sizes, q):
    """Give each displayed footprint a stable 1-based key and a true area centroid."""
    records = []
    for i, (p, size) in enumerate(zip(bins, sizes)):
        nex = np.roll(p, -1, axis=0)
        centroid = (det(p, nex)[:, None]*(p+nex)).sum(0)/(6.*size)
        # Check independently by triangulating the footprint about an interior point.
        mid = p.mean(0)
        w = det(p-mid, nex-mid)
        tri = np.average((p+nex+mid)/3, weights=w, axis=0)
        assert np.max(abs(centroid-tri)) < 1.e-10
        for m, model in enumerate(models):
            for j, port in enumerate(BRANCHES):
                row = dict(patch=i+1, model=model, port=port.upper(), x_mm=centroid[0],
                           z_mm=centroid[1], area_mm2=size)
                for g, grid in enumerate(LEV):
                    row[grid+'_u_mm_s'] = q[m,j,g,i,0]
                    row[grid+'_T_K'] = 293.15+q[m,j,g,i,1]/1000
                records.append(row)
    table(folder/'outlet_patches.csv', records)


def publish(rep, add):
    """Register conservative outlet maps only when both models are complete."""
    public = ROOT/'data/sensitivity/outlet_faces.csv.gz'
    private = RES/'profiles/outlet_faces.csv.gz'
    if not (private.is_file() and (RES/'profiles/profiles.json').exists()) and not public.is_file():
        return None
    if private.is_file() and (RES/'profiles/profiles.json').exists():
        fields = restore(private) if rep == 'a' else extract(('sst','laminar'), rep)
        rmsfile = private.with_name('profile_rms.csv')
    else:
        fields = restore(public)
        rmsfile = public.with_name('profile_rms.csv')
    bins, sizes, _, q, _, rms = projection(('sst', 'laminar'), fields, False)
    verify_rms(rmsfile, rows_for(('sst','laminar'), sizes, rms))
    q[..., 1] = 293.15 + q[..., 1]/1000
    flat = np.ascontiguousarray(q, dtype='<f8').ravel()
    add('exitFields', flat)
    return dict(polygons=[p.tolist() for p in bins], area=sizes.tolist(), coverage=100*sizes.sum()/(25*math.pi),
                models=['SST','Laminar'], grids=['Coarse','Medium','Fine'], ports=['A','B','C'],
                counts=[len(fields['sst',g,'a']) for g in LEV], fields=['mm/s','K'])


def verify_rms(filename, calculated):
    with filename.open(encoding='utf-8-sig') as f:
        original = list(csv.DictReader(f))
    assert len(original) == len(calculated)
    for row, ref in zip(calculated, original):
        assert set(row) == set(ref)
        for key, value in row.items():
            if key in ('model','port'):
                assert ref[key] == value
            else:
                assert abs(float(ref[key])-value) < 2.e-8


def execute(mode):
    public = mode == '--released'
    trial = mode == '--sst-only'
    folder = ROOT/'review'/'transfer'/'outlets' if public else (
        ROOT/'review'/'projection' if trial else RES/'profiles')
    folder.mkdir(exist_ok=True, parents=True)
    models = ('sst',) if trial else ('sst', 'laminar')
    name = 'outlet_faces.csv.gz'
    public_data = ROOT/'data'/'sensitivity'
    a = restore(public_data/name) if public else extract(models, 'a')
    if not public:
        export(a, folder/name)
        restored = restore(folder/name)
        assert list(restored) == list(a)
        assert all(np.array_equal(a[key], restored[key]) for key in a)
    b = a if public else extract(models, 'b')
    assert len(a) == len(b) == 9*len(models) and set(a) == set(b)
    for key in a:
        np.testing.assert_allclose(a[key], b[key], atol=1.e-10, rtol=1.e-11)
    bins, sizes, ops, q, d, rms = projection(models, a, False)
    _, s2, alt, q2, d2, rms2 = projection(models, b, True)
    for v, u in [(sizes, s2), *zip(ops, alt), (q, q2), (d, d2), (rms, rms2)]:
        np.testing.assert_allclose(v, u, atol=2.e-8, rtol=0)
    export_patches(folder, models, bins, sizes, q)
    rows = rows_for(models, sizes, rms)
    table(folder/'profile_rms.csv', rows)
    table(folder/'alternate.csv', rows_for(models, s2, rms2))
    print('Common area', sizes.sum(), 'mm² in', len(sizes), 'cells')
    print('RMS differences [speed mm/s, T mK] by refinement step\n', rms)
    print('Signed min / max', d[0].min((0, 2)), d[0].max((0, 2)))
    print('Largest projection and RMS differences', np.max(abs(q-q2)), np.max(abs(rms-rms2)))
    from port_plot import draw
    out = folder if trial or public else ROOT/'report'/'figures'
    draw(bins, d[0], out)
    draw(bins, d2[0], folder/'alternate')
    h = sha(out/'outlet_refinement.png')
    assert h == sha(folder/'alternate'/'outlet_refinement.png')
    if public:
        verify_rms(public_data/'profile_rms.csv', rows)
        if h != sha(ROOT/'figures'/'outlet_refinement.png'):
            print('RMS values agree. Rendering differs from the Windows edition. Check fonts and graphics backend.')
    write(folder/'profiles.json', dict(rows=rows, figure=sha(out/'outlet_refinement.pdf'),
            png=h, samples=sum(map(len, a.values())), pointwise=float(np.max(abs(q-q2))),
            integral=float(np.max(abs(rms-rms2)))))


if __name__ == '__main__':
    execute(sys.argv[1] if len(sys.argv) > 1 else '')
