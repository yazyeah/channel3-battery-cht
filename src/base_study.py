"""Small modal data for the contact-temperature experiment in the web viewer."""
import csv
import sys
import json
import numpy as np
from cmcrameri import cm
from spreading import ROOT, V, DX, DY, NX, NY, NZ, L, W, H, K, KZ, AIR, H_FILM, Q
from spreading import read_table, fourier_grid, vertical_edges, solve_columns
from audit import readj, write, sha

UI = ROOT / "viewer"
CHECK = ROOT / "results/verification"
WORK = ROOT / "work/atlas"


def contact():
    if "--released" in sys.argv:
        return read_table(ROOT/"data/reference/base.csv")[0]
    assert sha(V/"base_a.csv") == sha(V/"base_b.csv")
    return read_table(V/"base_a.csv")[0]


def package():
    base = contact()
    profile = dict(temperature=base.T.ravel().tolist(), z=vertical_edges().tolist(),
                   nx=NX, ny=NY, kz=KZ, ambient=AIR, h=H_FILM, source=Q)
    for name, length, n in [("x",L,NX), ("y",W,NY)]:
        modes, vectors = fourier_grid(length, n)
        assert np.max(abs(vectors.T @ vectors - np.eye(n))) < 1e-11
        profile[name] = dict(eigen=modes.tolist(), basis=vectors.ravel().tolist())
    profile["palette"] = cm.vik_r(np.linspace(.075,.925,256), bytes=True)[:,:3].tolist()
    ui = UI / "base.json"
    ui.write_text(json.dumps(profile, separators=(",",":"), allow_nan=False) + "\n", encoding="utf8")
    print("Horizontal basis and boundary values", ui.stat().st_size, "bytes")


def variants(base):
    # Each input is prescribed directly, independent of the JavaScript logic.
    yield "untouched",base
    for step in [25,50,75,100]:
        yield f"even{step}", base + (base.mean()-base)*step/100
    for value in [293.15,295.65,298.15,300.]:
        yield f"uniform{value:g}", np.full_like(base, value)
    for degree in [.5,1.]:
        for i in range(1,13):
            prescribed = base.copy()
            prescribed[6*(i-1):6*i,:] -= degree
            yield f"foot{i}_{degree:g}", prescribed


def validate():
    base = contact()
    records = []
    original = solve_columns(base - AIR, vertical_edges()) + AIR
    with (WORK/"base_cases.f64").open("rb") as stream:
        for label, local in variants(base):
            target = solve_columns(local - AIR, vertical_edges()) + AIR
            raw = np.fromfile(stream, dtype="<f8", count=NX*NY*NZ).reshape(NZ,NY,NX).transpose(0,2,1)
            assert np.isfinite(raw).all() and raw.min() > 293.15 and raw.max() < 385
            diff = np.max(abs(target-raw))
            assert diff < 1.e-8, (label,diff)
            records.append(dict(case=label, maximum_difference_K=diff, peak_K=target.max(),
                                reduction_K=original.max()-target.max(), base_mean_K=local.mean()))
        assert not stream.read(1)
    assert len(records)==33
    CHECK.mkdir(parents=True, exist_ok=True)
    write(CHECK/"base_solver.json", dict(cases=records, compared=len(records)*target.size,
           max_error_K=max(q["maximum_difference_K"] for q in records),
           js=sha(UI/"base_solver.js"), data=sha(UI/"base.json")))
    print(len(records),"fields,",len(records)*target.size,"temperatures, largest absolute difference",
          max(q["maximum_difference_K"] for q in records),"K")


if __name__=="__main__":
    if "--verify" in sys.argv:
        validate()
    else:
        package()
