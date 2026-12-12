"""Conduction from the computed 72 x 34 contact faces into the orthotropic stack.

The geometric data use SI units. The extra temperature field is the response
to the departure from an isothermal base, with all heat sources unchanged.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import gzip
import json
import re
import sys
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from geometry import ROOT
from ideal import L, W, H, K, KZ, AIR, H_FILM, Q
from audit import readj, write, table, sha
from cff import Pair

NX, NY, NZ = 72, 34, 44
V = ROOT / "results" / "spreading"
DX = L / NX
DY = W / NY
X = (np.arange(NX) + 0.5) * DX - L / 2
Y = (np.arange(NY) + 0.5) * DY - W / 2


def vertical_edges():
    t = np.linspace(0, 1, NZ + 1)
    return H * (t - .38 * np.sin(2 * np.pi * t) / (2 * np.pi))


def read_contact(rep):
    folder = ROOT / "work" / ("sst_fine_" + rep)
    stats = readj(ROOT / "results" / ("sst_fine_" + rep) / "summary.json")
    original = []
    with Pair(folder / "Channel3.cas.h5") as c:
        for key, sign in [("cell-base", -1), ("cell-base-shadow", 1)]:
            d = c.face_values(key)
            x, y, z = d["x"].T
            ix = np.rint((x - .015) / DX - .5).astype(int)
            iy = np.rint((y + W / 2) / DY - .5).astype(int)
            assert max(abs(x - .183 - X[ix])) < 2e-10
            assert max(abs(y - Y[iy])) < 2e-10 and not z.any()
            assert max(abs(d["A"] - DX * DY)) < 1e-14
            key_order = ix * NY + iy
            assert np.array_equal(np.sort(key_order), np.arange(NX * NY))
            temp = np.empty((NX, NY))
            heat = np.empty_like(temp)
            temp[ix, iy] = d["T"]
            heat[ix, iy] = d["Q"] * sign
            original.append((temp, heat))
    assert np.max(abs(original[0][0] - original[1][0])) < 1e-9
    assert np.max(abs(original[0][1] - original[1][1])) < 1e-9
    assert abs(temp.mean() - stats["base_T_avg"]) < 1e-8
    assert abs(heat.sum() - stats["qcontact"]) < 1e-7
    dest = V / ("base_" + rep + ".csv")
    table(dest, [dict(x_mm=1000 * (X[i] + .183), y_mm=1000 * Y[j], base_K=temp[i, j], to_plate_W=heat[i, j])
                 for i in range(NX) for j in range(NY)])
    return temp, heat


def read_table(file):
    raw = np.genfromtxt(file, names=True, delimiter=",")
    assert len(raw) == NX * NY
    T = raw["base_K"].reshape(NX, NY)
    assert np.allclose(raw["x_mm"], np.repeat(1000 * (X + .183), NY))
    assert np.allclose(raw["y_mm"], np.tile(1000 * Y, NX))
    return T, raw["to_plate_W"].reshape(NX, NY)


def fourier_grid(length, n):
    # Diagonalise the lateral finite-volume operator with two Robin boundaries.
    d = length / n
    conduct = 1 / (.5 * d / K + 1 / H_FILM)
    diagonal = np.full(n, 2 * K / d**2)
    diagonal[[0, -1]] = K / d**2 + conduct / d
    return eigh_tridiagonal(diagonal, np.full(n-1, -K / d**2))


def solve_columns(bottom, edges, source=Q, impulse=None):
    """Cell-centred diffusion with different distances between successive z layers."""
    dx, dy = bottom.shape
    lx, px = fourier_grid(L, dx)
    ly, py = fourier_grid(W, dy)
    widths = np.diff(edges)
    assert widths.min() > 0 and edges[0] == 0 and abs(edges[-1] - H) < 1e-14
    lateral = lx[:, None] + ly[None, :]
    # Positive face conductances per unit area. Bottom is Dirichlet, top is Robin.
    g = np.r_[2 * KZ / widths[0], 2 * KZ / (widths[:-1] + widths[1:]),
              1 / (widths[-1] / (2 * KZ) + 1 / H_FILM)]
    diag = lateral[None, :, :] * widths[:, None, None] + (g[:-1] + g[1:])[:, None, None]
    rhs = source * widths[:, None, None] * np.outer(px.sum(0), py.sum(0))[None, :, :]
    rhs[0] += (px.T @ bottom @ py) * g[0]
    if impulse is not None:
        k, i, j = impulse
        rhs[k] += np.outer(px[i], py[j])
    for j in range(1, len(widths)):
        ratio = g[j] / diag[j-1]
        diag[j] -= g[j] * ratio
        rhs[j] += rhs[j-1] * ratio
    rhs[-1] /= diag[-1]
    for j in range(len(widths)-2, -1, -1):
        rhs[j] = (rhs[j] + g[j+1] * rhs[j+1]) / diag[j]
    return px @ rhs @ py.T


def distributed_solid():
    # Recover the independent, released field by matching x-fastest indexing.
    site = ROOT / "docs"
    index = (site / "index.html").read_text(encoding="utf-8")
    m = re.search(r'<script type="application/json" id="dataset">(.+?)</script>', index)
    meta = json.loads(m[1])["external"]["solid"]
    values = np.frombuffer(gzip.decompress((site / meta["url"]).read_bytes()), dtype="<f8")
    return values.reshape(NZ, NY, NX).transpose(0, 2, 1) + 293.15


def reconstruct(rep, base, heat):
    """Independent heat equation with all twelve cells and the actual contact temperature."""
    sol = solve_columns(base - AIR, vertical_edges()) + AIR
    power = (sol[0] - base) * (2 * KZ / vertical_edges()[1]) * DX * DY
    path = ROOT / "work" / ("sst_fine_" + rep) / "mapped.npz"
    if rep == "release":
        T = distributed_solid()
    else:
        with np.load(path) as f:
            m = f["zone"] == 5
            T = f["T"][m].reshape(NZ, NY, NX).transpose(0, 2, 1)
    delta = sol - T
    assert abs(delta).max() < 1e-7
    assert abs(power-heat).max() < 1e-8
    return dict(max_K=sol.max(), max_difference_K=abs(delta).max(),
                rms_difference_K=np.sqrt(np.mean(delta**2)), mean_difference_K=delta.mean(),
                foot_W=power.sum(), sum_error_W=power.sum() - heat.sum(),
                face_deviation_W=np.max(abs(power-heat)))


def spread(base, rep):
    """Hold the mean base temperature fixed and determine the effect of its non-uniformity."""
    edges = vertical_edges()
    z = (edges[1:] + edges[:-1]) / 2
    original = solve_columns(base - AIR, edges) + AIR
    flat = solve_columns(np.full_like(base, base.mean() - AIR), edges) + AIR
    anomaly = solve_columns(base - base.mean(), edges, 0.0)
    assert np.max(abs(original-flat-anomaly)) < 1e-9
    peak = np.unravel_index(original.argmax(), original.shape)
    k, i, j = peak
    assert (i, j) == (36, 16)
    # The conductance matrix integrated across z is symmetric. Its row at a
    # sensor gives the sensitivity to a change on each basal face.
    adj = solve_columns(np.zeros_like(base), edges, source=0.0, impulse=peak)
    weights = adj[0] * 2 * KZ / edges[1]
    assert np.min(weights) > 0 and weights.sum() < 1.
    assert abs((weights * (base-base.mean())).sum()-anomaly[peak]) < 1e-10
    unit = solve_columns(np.ones_like(base), edges, source=0.0)
    assert abs(unit[peak]-weights.sum()) < 1e-10
    coeff = []
    for n in range(12):
        region = np.zeros_like(base)
        region[6*n:6*(n+1)] = 1.
        direct = solve_columns(region, edges, source=0.0)[peak]
        reciprocal = (weights*region).sum()
        assert abs(reciprocal-direct) < 1e-10
        coeff.append(dict(cell=n+1, gain_K_K=direct, share_pct=100 * direct / weights.sum(),
                          weighted_difference_K=(weights*region*(base-base.mean())).sum()))
    table(V / ("footprints_" + rep + ".csv"), coeff)
    out = []
    for h, a in zip([0., *z], [base-base.mean(), *anomaly]):
        out.append(dict(z_mm=1000*h, minimum_K=a.min(), maximum_K=a.max(), range_K=np.ptp(a),
                        rms_K=np.sqrt((a*a).mean()), abs_K=np.max(abs(a))))
    table(V / ("layers_" + rep + ".csv"),out)
    selected = [0, 1, 4, 10, 22, int(k)+1, NZ]
    assert len(set(selected)) == len(selected)
    np.savez(V / ("fields_" + rep + ".npz"), base=base, flat=flat, difference=anomaly, gain=weights, original=original, z=z)
    record = dict(peak=original.max(), flat_peak=flat.max(), peak_change=original.max() - flat.max(),
                  value_change=anomaly[peak], gain=weights.sum(), peak_xyz_mm=[(X[i]+.183)*1000, Y[j]*1000, z[k]*1000],
                  attenuation=np.ptp(base)/np.ptp(anomaly[k]), mid_contribution_pct=sum(c["share_pct"] for c in coeff[5:7]),
                  mean_K=base.mean(), selected=selected, layers=[out[t] for t in selected])
    write(V / ("result_" + rep + ".json"), record)
    return record


def run():
    V.mkdir(parents=True, exist_ok=True)
    comparisons = []
    for rep in (["release"] if "--released" in sys.argv else ["a","b"]):
        if rep == "release":
            base, heat = read_table(ROOT/"data/reference/base.csv")
        else:
            base, heat = read_contact(rep)
        check = reconstruct(rep, base, heat)
        print("Prescribed-base solution", check)
        outcome = spread(base, rep)
        print("Hot-layer range attenuation", outcome["attenuation"], "Peak change", outcome["peak_change"])
        comparisons.append((check, outcome))
    if len(comparisons) == 2:
        assert comparisons[0] == comparisons[1]
        for name in ("base", "layers", "footprints"):
            assert sha(V / (name+"_a.csv")) == sha(V / (name+"_b.csv"))
        with np.load(V/"fields_a.npz") as a, np.load(V/"fields_b.npz") as b:
            assert all(np.array_equal(a[k], b[k]) for k in a.files)
        write(V / "direct_check.json", comparisons[0][0])


if __name__ == "__main__":
    run()
