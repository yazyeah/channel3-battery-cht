"""Cross-sections of the analytic cold plate for the interactive assembly drawing."""
from math import pi, sin
import json
import sys
import numpy as np
import triangle
from geometry import BRANCHES, R, R0, L, W, DEPTH, H, ROOT, centreline

TARGET = ROOT / 'viewer' / 'geometry.json'
NB, N = 18, 48


def region(boundary):
    """Triangulate one simply connected plane and preserve every perimeter edge."""
    xy = np.asarray(boundary).round(10)
    i = np.arange(len(xy))
    edge = np.column_stack([i, np.roll(i, -1)])
    mesh = triangle.triangulate(dict(vertices=xy, segments=edge), 'pQY')
    assert np.array_equal(xy, mesh['vertices'])
    cells = mesh['triangles']
    assert cells.shape == (len(xy)-2, 3)
    a, b, c = xy[cells].transpose(1, 0, 2)
    jac = (b[:, 0]-a[:, 0])*(c[:, 1]-a[:, 1])-(c[:, 0]-a[:, 0])*(b[:, 1]-a[:, 1])
    assert np.all(jac>0)
    assert np.array_equal(np.unique(cells), i)
    return dict(xy=xy.tolist(), faces=cells.tolist()), float(jac.sum()/2)


def shape():
    runs, borders, exact_length = [], [], 0.
    for k in BRANCHES:
        xy, uv, s = centreline(k, dx=1000., nb=NB)
        left = np.column_stack([-uv[:, 1], uv[:, 0]])
        assert np.max(abs(np.linalg.norm(left, axis=1)-1.)) < 1.e-12
        sides = [xy+u*R0*left for u in (-1, 1)]
        borders.append(sides)
        x, end, y = BRANCHES[k]
        length = W+2*(end-x)-8*R+2*pi*R
        assert abs(s[-1]-length)<1.e-9
        assert np.max(abs(xy[[0, -1]]-[[x, W/2], [x, -W/2]]))<1.e-9
        runs.append(dict(name=k.upper(), length=round(length, 10),
                         path=np.column_stack([xy, left]).round(10).tolist()))
        exact_length += length
    # The three passages split the horizontal midplane into four disjoint regions.
    left_edges = [np.array([[0., W/2], [0., -W/2]])]+[p[1] for p in borders]
    right_edges = [p[0] for p in borders]+[np.array([[L, W/2], [L, -W/2]])]
    roof, area = [], 0.
    for left, right in zip(left_edges, right_edges):
        item, measure = region(np.concatenate([left, right[::-1]]))
        roof.append(item)
        area += measure
    alpha = pi/(2*NB)
    projected = exact_length - 3*2*pi*R*(1-sin(alpha)/alpha)
    assert abs(area-(W*L-2*R0*projected))<1.e-6
    z = -DEPTH/2
    outline = [(0., -DEPTH), (0., z)]
    for x, _, _ in BRANCHES.values():
        outline.extend((x+R0*np.cos(v), z+R0*np.sin(v)) for v in np.linspace(pi, 2*pi, N//2+1))
    outline.extend([(L,z),(L,-DEPTH)])
    end, measure = region(outline)
    beta = 2*pi/N
    assert abs(measure-(L*DEPTH/2-1.5*pi*R0**2*sin(beta)/beta))<1.e-6
    return dict(plate=[L, W, DEPTH], cell=[28., 148., H], radius=R0, bend=R,
                angular=N, runs=runs, roof=roof, end=end)


if __name__ == '__main__':
    result = shape()
    data = json.dumps(result, separators=(',', ':'), allow_nan=False).encode('ascii')
    if '--check' in sys.argv:
        assert data == TARGET.read_bytes()
    else:
        TARGET.write_bytes(data)
    print(len(data), 'bytes. Port outlines, open plate and three path lengths agree with the analytic geometry.')
