"""Compare only layouts solved on all grids. All three criteria are minimised."""
from decimal import Decimal as D
from itertools import permutations
from pathlib import Path
import argparse
import csv
import io
import json

ROOT = Path(__file__).resolve().parents[1]
GRIDS = ("coarse", "medium", "fine")
FILES = ("matched_layouts.csv", "matched_pairs.csv", "grid_decisions.json")


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def as_csv(rows):
    f = io.StringIO()
    w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return f.getvalue()


def gather(released):
    records = json.loads((ROOT/"viewer/variants.json").read_text(encoding="utf8"))
    out, independent, registry, extrema = {}, {}, {}, {}
    if released:
        summaries = {r["study"]: r for r in read_csv(ROOT/"data/design/solutions.csv")}
        assert len(summaries) == len(records)
    for r in records:
        tag, grid = r["study"], r["level"]
        assert grid in GRIDS and tag.split("_")[1] == grid
        widths = tuple(D(str(v)) for v in r["widths"])
        gaps = tuple(r["gaps"])
        key = (gaps, widths)
        assert len(gaps) == len(widths) and tuple(sorted(set(gaps))) == gaps
        assert grid not in registry.setdefault(key, {})
        registry[key][grid] = tag
        # Widths in mm. Treat equality of aluminium volumes exactly.
        mass = sum(widths, D(0)) * 148 * 115 * 2698 / 10**9
        assert abs(float(mass)-r["mass"]) < 1.e-10
        if released:
            cells = read_csv(ROOT/"data/design/cells"/(tag+".csv"))
            s = summaries[tag]
            assert tuple(D(v) for v in s["widths_mm"].split()) == widths
            assert tuple(map(int, s["gaps"].split())) == gaps
            assert float(s["peak_K"]) == r["peak"] and float(s["spread_K"]) == r["spread"]
        else:
            files = [ROOT/"results"/(tag+"_"+letter)/"cell_summary.csv" for letter in "ab"]
            assert files[0].read_bytes() == files[1].read_bytes()
            cells = read_csv(files[1])
        assert [int(c["cell"]) for c in cells] == list(range(1,13))
        means = [D(c["T_mean"]) for c in cells]
        maxima = [D(c["T_max"]) for c in cells]
        peak = max(maxima)
        extrema[tag] = (1+maxima.index(peak), 1+means.index(max(means)))
        spread = max(means)-min(means)
        independent[tag] = (mass, peak, spread)
        scores = (float(mass), r["peak"], r["spread"])
        assert all(abs(x-float(y)) < 1.e-9 for x,y in zip(scores,independent[tag]))
        out[tag] = scores
    matched = [v for v in registry.values() if set(v) == set(GRIDS)]
    assert len(matched) >= 3
    return matched, out, independent, extrema


def decisions(released=False):
    matched, values, independent, extrema = gather(released)
    contrasts, rows, leaders = [], [], {}
    for g in GRIDS:
        jobs = [layout[g] for layout in matched]
        leaders[g] = {obj: min(jobs, key=lambda t:values[t][j])
                      for j,obj in [(1,"peak"), (2,"spread")]}
        winners = set(jobs)
        for a,b in permutations(jobs,2):
            delta = tuple(x-y for x,y in zip(values[a],values[b]))
            assert min(abs(x) for x in delta[1:]) > 1.e-9
            if max(delta) <= 0 and min(delta) < 0:
                winners.discard(b)
            contrasts.append(dict(grid=g,selected=a,comparison=b,
                 mass_difference_kg=f"{delta[0]:.9f}",peak_difference_K=f"{delta[1]:.9f}",
                 range_difference_K=f"{delta[2]:.9f}",dominates=int(max(delta) <= 0 and min(delta)<0)))
            check = [x-y for x,y in zip(independent[a],independent[b])]
            assert all(abs(x-float(y)) < 1.e-9 for x,y in zip(delta,check))
        # Independent sweep. With increasing mass, previously processed points
        # can dominate this one only if both temperature objectives also fall.
        previous, sweep = [], set()
        for name in sorted(jobs, key=independent.get):
            m, p, s = independent[name]
            if min((other[2] for other in previous if other[1] <= p), default=D("Infinity")) > s:
                sweep.add(name)
            previous.append((m,p,s))
        assert winners == sweep
        for layout in matched:
            tag = layout[g]
            m,p,s = values[tag]
            peers=[other for other in jobs if values[other][0]==m]
            margin=[values[tag][j]-min(values[t][j] for t in peers) for j in (1,2)]
            others=[v for t,v in independent.items() if t in jobs and v[0]==independent[tag][0]]
            for j,error in enumerate(margin,1):
                assert abs(error-float(max(independent[tag][j]-v[j] for v in others)))<1.e-9
            rows.append(dict(grid=g,study=tag,layout_on_fine=layout["fine"],mass_kg=f"{m:.9f}",
                     peak_K=f"{p:.9f}",range_K=f"{s:.9f}",nondominated=int(tag in winners),
                     peak_cell=extrema[tag][0],warmest_mean_cell=extrema[tag][1],
                     excess_peak_K=f"{margin[0]:.9f}",excess_range_K=f"{margin[1]:.9f}"))
    summary = []
    for a in matched:
        present = [r for r in rows if r["layout_on_fine"] == a["fine"]]
        assert len(present) == len(GRIDS)
        counts = sum(r["nondominated"] for r in present)
        rivals = []
        for b in matched:
            if a == b:
                continue
            if all(all(x <= y for x,y in zip(independent[b[g]],independent[a[g]])) for g in GRIDS):
                rivals.append(b["fine"])
        assert counts == 0 or not rivals
        summary.append(dict(fine=a["fine"],mass_kg=values[a["fine"]][0],efficient_on=counts,
                            signs=[r["nondominated"] for r in present],dominated_on_all_by=rivals))
    info = dict(grids=list(GRIDS),matched=len(matched),contrasts=len(contrasts),
                minima=leaders,designs=summary)
    return [as_csv(rows),as_csv(contrasts),json.dumps(info,indent=2,allow_nan=False)+"\n"]


def run(released=False):
    output = ROOT/("review/decisions" if released else "results/choices")
    output.mkdir(parents=True,exist_ok=True)
    for name, text in zip(FILES, decisions(released)):
        payload = text.encode("utf8")
        (output/name).write_bytes(payload)
        if released:
            assert (ROOT/"data/design"/name).read_bytes() == payload
    data = json.loads((output/FILES[-1]).read_bytes())
    print(data["matched"],"layouts across all three grids,",data["contrasts"],"ordered pairs")
    print("Nondominated on all three:",[t["fine"] for t in data["designs"] if t["efficient_on"] == 3])


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--released", action="store_true")
    run(cli.parse_args().released)
