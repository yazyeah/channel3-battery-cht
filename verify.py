"""Re-integrate the distributed reference fields with the Python standard library."""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import re
import sys
from array import array
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SITE = ROOT / "docs"
DATA = ROOT / "data"


def require(condition, description):
    if not condition:
        raise ValueError(description)


def read(filename):
    return filename.read_text(encoding="utf-8")


def rows(filename):
    return list(csv.DictReader(read(filename).splitlines()))


def check(quantity, measured, reference, atol=1e-8):
    require(math.isfinite(measured), quantity + " is non-finite")
    require(
        math.isclose(measured, reference, rel_tol=1e-11, abs_tol=atol),
        f"{quantity} returned {measured:.14g}, expected {reference:.14g}",
    )


def manifest():
    entries = read(ROOT / "checksums.sha256").splitlines()
    for entry in entries:
        key, filename = entry.split("  ", 1)
        target = (ROOT / filename).resolve()
        require(target.is_relative_to(ROOT), filename)
        require(target.is_file(), "Missing " + filename)
        with target.open("rb") as source:
            require(hashlib.file_digest(source, "sha256").hexdigest() == key, filename)
    return len(entries)


def load_atlas():
    html = read(SITE / "index.html")
    match = re.search(r'<script type="application/json" id="dataset">(.+?)</script>', html)
    require(match, "Atlas metadata")
    metadata = json.loads(match[1])
    fields = {}
    photos = []
    for key, item in metadata["external"].items():
        filename = (SITE / item["url"]).resolve()
        require(filename.is_relative_to(SITE), key)
        raw = filename.read_bytes()
        require(hashlib.sha256(raw).hexdigest() == item["hash_file"], key)
        data = gzip.decompress(raw) if item["gzip"] else raw
        require(hashlib.sha256(data).hexdigest() == item["sha256"], key)
        require(len(data) == item["bytes"], key)
        if key.startswith("pic_"):
            require(data[:8] == b"\x89PNG\r\n\x1a\n", key)
            photos.append(key[4:])
            continue
        values = array("I" if key == "planIDs" else "d")
        values.frombytes(data)
        if sys.byteorder == "big":
            values.byteswap()
        fields[key] = values
    index = rows(DATA / "gallery.csv")
    require(len(photos) == len(index) == len(metadata["gallery"]), "Native catalogue")
    require(set(photos) == {row["key"] for row in index}, "Original filenames")
    require(sum(row["series"] == "fine" for row in index) == 50, "Original reference views")
    for entry, item in zip(index,metadata["gallery"]):
        require(all(entry[key]==str(value) for key,value in item.items()), "Image label")
        require(item["sha256"] == metadata["external"]["pic_" + item["key"]]["sha256"], "Image digest")
        require(item["view"] == "view-" + item["frame"], "View name")
    require(metadata["comparison"] and "stacks" in fields, "Complete design volumes")
    require(len(fields) == 18 + len(metadata["gauges"]) + int(bool(metadata.get("operating"))) + int(bool(metadata.get("outlets"))) + 2*len(metadata.get("changes",[])), "All physical arrays")
    return metadata, fields


def cell_volumes(metadata, fields, reported):
    axes = metadata["axes"]
    x, y, z = [[b - a for a, b in zip(axis, axis[1:])] for axis in axes]
    require((len(x), len(y), len(z)) == (72, 34, 44), "Cell grid dimensions")
    solid = fields["solid"]
    require(len(solid) == len(x) * len(y) * len(z), "Temperature count")
    check("Internal peak", max(solid) + 293.15, reported["t_peak"])
    check("Internal minimum", min(solid) + 293.15, reported["t_min"])
    cells = rows(DATA / "reference/cell_summary.csv")
    require(len(cells) == 12, "Number of cells")
    means = []
    power = 0.0
    for i, record in enumerate(cells):
        values = []
        volumes = []
        for iz, dz in enumerate(z):
            for iy, dy in enumerate(y):
                for ix in range(6 * i, 6 * i + 6):
                    index = (iz * len(y) + iy) * len(x) + ix
                    values.append(solid[index] + 293.15)
                    volumes.append(x[ix] * dy * dz * 1e-9)
        volume = math.fsum(volumes)
        power += 24000 * volume
        mean = math.fsum(t * v for t, v in zip(values, volumes)) / volume
        means.append(mean)
        check("Cell volume", volume, 0.028 * 0.148 * 0.115, 1e-12)
        check("Cell mean", mean, float(record["T_mean"]), 2e-6)
        check("Cell minimum", min(values), float(record["T_min"]), 2e-7)
        check("Cell maximum", max(values), float(record["T_max"]), 2e-7)
    check("Generated heat", power, reported["qgen"])
    check("Difference of means", max(means) - min(means), reported["mean_spread"], 2e-6)
    check("Cell average", math.fsum(means) / 12, reported["t_mean"], 2e-6)
    return power


def regions(metadata, fields):
    x, y, z = [[b - a for a, b in zip(axis, axis[1:])] for axis in metadata["axes"]]
    reported = rows(DATA / "reference/regions.csv")
    separate = rows(DATA / "reference/cell_regions.csv")
    require(len(reported) == 15 and len(separate) == 12, "Selection table size")
    # Independently reconstruct volumes in cubic centimetres using the three axes.
    volumes = [dz * dy * dx / 1000 for dz in z for dy in y for dx in x]
    total = math.fsum(volumes)
    check("Total volume cm3", total, 33.6 * 14.8 * 11.5, 1e-7)
    temperatures = [u + 293.15 for u in fields["solid"]]
    for row in reported:
        threshold = float(row["threshold_K"])
        ids = [i for i, t in enumerate(temperatures) if t > threshold]
        require(len(ids) == int(row["count"]), f"Number of volumes above {threshold} K")
        volume = math.fsum(volumes[i] for i in ids)
        check("Volume above threshold", volume, float(row["volume_cm3"]), 2e-5)
        check("Percentage above threshold", 100 * volume / total, float(row["percent"]), 3e-7)
        mean = math.fsum(volumes[i] * temperatures[i] for i in ids) / volume
        check("Mean above threshold", mean, float(row["mean_K"]), 1e-7)
        col = "pct_over_" + str(threshold).replace(".", "_")
        if col in separate[0]:
            split = [[] for _ in range(12)]
            for i in ids:
                split[(i % 72) // 6].append(volumes[i])
            for i, parts in enumerate(split):
                check("Fraction per cell", math.fsum(parts) * 1200 / total, float(separate[i][col]), 5e-7)
    return len(reported)


def base_problem(ref):
    released = rows(DATA / "reference/base.csv")
    raw = read(ROOT / "viewer/base.json").strip()
    b = json.loads(raw)
    expect = json.loads(read(DATA / "sensitivity/base_solver.json"))
    require(raw in read(SITE / "index.html"), "Browser boundary model")
    for name, tag in [("base_solver.js","js"),("base.json","data")]:
        require(hashlib.sha256((ROOT / "viewer" / name).read_bytes()).hexdigest() == expect[tag], name)
    require(len(released) == 2448 == len(b["temperature"]), "Base count")
    for i, row in enumerate(released):
        ix, iy = divmod(i, 34)
        check("Contact x", float(row["x_mm"]), 15 + (ix+.5)*336/72)
        check("Contact y", float(row["y_mm"]), -74 + (iy+.5)*148/34)
        check("Contact temperature", b["temperature"][ix+72*iy], float(row["base_K"]))
    check("Average base", math.fsum(b["temperature"])/2448, ref["base_T_avg"])
    check("Heat through base", math.fsum(float(row["to_plate_W"]) for row in released), ref["qcontact"])
    cases = {r["case"]:r for r in expect["cases"]}
    require(len(cases) == 33, "Browser contact tests")
    check("Original maximum", cases["untouched"]["peak_K"], ref["t_peak"])
    w = rows(DATA / "sensitivity/footprints.csv")
    require(len(w)==12, "Cell count in sensitivity study")
    check("Normalised sensitivity", math.fsum(float(r["share_pct"]) for r in w), 100)
    check("Temperature change at peak", math.fsum(float(r["weighted_difference_K"]) for r in w),
          cases["even100"]["reduction_K"])
    check("Uniform response", math.fsum(float(r["gain_K_K"]) for r in w),
          (cases["uniform300"]["peak_K"]-cases["uniform293.15"]["peak_K"])/6.85, 5e-5)
    check("Total interior comparisons", expect["compared"], 33 * 107712)
    require(expect["max_error_K"]<1.e-8, "Contact conduction comparison")


def plate_and_base(ref):
    cuts = rows(DATA / "reference/plate_sections.csv")
    for level in ("coarse", "medium", "fine"):
        selection = [r for r in cuts if r["mesh"] == level]
        require([float(r["x_mm"]) for r in selection] == [40, 110, 180, 250, 320, 366], level)
        for r in selection:
            net = float(r["from_cells_W"]) + float(r["from_air_W"]) - float(r["to_liquid_W"])
            check("Aluminium section heat balance", net, float(r["axial_W"]), 1e-8)
        end = selection[-1]
        check("End of plate", float(end["axial_W"]), 0.0, 1e-6)
        stats = json.loads(read(DATA / ("sensitivity/grid_" + level + ".json")))
        check("Plate to liquid", float(end["to_liquid_W"]), stats["qfluid"], 1e-6)
        check("Cells to plate", float(end["from_cells_W"]), stats["qcontact"], 1e-6)
        check("Plate exterior", float(end["from_air_W"]), -stats["qambient_plate"], 1e-6)
    ideal = rows(DATA / "sensitivity/isothermal.csv")
    for boundary, r in zip([293.15, ref["base_T_min"], ref["base_T_avg"], ref["base_T_max"]], ideal, strict=True):
        check("Base condition", float(r["tb_K"]), boundary)
        check("Uniform-base heat balance", sum(float(r[k]) for k in ("base_W","top_W","side_W")), ref["qgen"], 1e-6)
    require(float(ideal[1]["peak_K"]) < ref["t_peak"] < float(ideal[3]["peak_K"]), "Temperature bracket")
    modes = rows(DATA / "sensitivity/isothermal_modes.csv")
    require(len(modes) == 24, "Isothermal cases and metrics")
    for r in modes:
        tol = .0015 if r["metric"] == "z_mm" else .00003
        check("Modal truncation", float(r["cosine_64"]), float(r["cosine_128"]), .00003)
        check("Finite volume to series", float(r["extrapolated"]), float(r["cosine_128"]), tol)
    return len(cuts), len(ideal)


def sheet_fluxes(name, item):
    sheets = rows(DATA / ("design/sheets/" + name + ".csv"))
    direct = json.loads(read(DATA / ("design/sheets/" + name + ".json")))
    require([int(row["gap"]) for row in sheets] == item["gaps"], name + " sheet numbers")
    for sheet, width in zip(sheets, item["widths"], strict=True):
        check("Sheet thickness", float(sheet["thickness_mm"]), width)
        lateral = float(sheet["left_in_W"]) + float(sheet["right_in_W"])
        check("Signed heat input", lateral, float(sheet["received_W"])-float(sheet["returned_W"]), 1e-6)
        check("Sheet heat output", lateral,
              math.fsum(float(sheet[k]) for k in ["to_top_W","to_sides_W","to_plate_W"]), 1e-6)
        check("Sheet foot flux", float(sheet["foot_flux_mean_W_m2"]) * width * .000148,
              float(sheet["to_plate_W"]), 1e-6)
        check("Contact temperature", float(sheet["sheet_face_mean_K"])-float(sheet["plate_face_mean_K"]),
              float(sheet["jump_K"]), 1e-6)
    for col, key in [("to_plate_W", "foot_W"),("received_W","total_in_W"),("returned_W","return_W")]:
        check("Sheet heat " + col, math.fsum(float(row[col]) for row in sheets), direct[key], 1e-6)
    check("Heat into plate", direct["foot_W"], item["foot"], 1e-6)


def wall_area(points, j):
    # The vector area of a quadrilateral is half the cross product of its diagonals.
    start = 12 * j
    p, q, r = (points[start + 6 + k] - points[start + k] for k in range(3))
    u, v, w = (points[start + 9 + k] - points[start + 3 + k] for k in range(3))
    return 0.5e-6 * math.hypot(q * w - r * v, r * u - p * w, p * v - q * u)


def plate_cuts(metadata, fields, ref):
    data = json.loads(read(DATA / "reference/plate_cuts.json"))
    summary = rows(DATA / "reference/plate_cuts.csv")
    structure = metadata["plate"]
    require(sum(structure["counts"][:3]) == len(fields["t"]), "Tube population")
    require(sum(structure["counts"][3:]) == len(fields["metal"]), "Plate population")
    require(len(fields["prisms"])//6*(len(structure["levels"])-1) == structure["counts"][4], "Triangular columns")
    check("Maximum metal temperature", max(fields["metal"])+293.15, ref["t_pla_max"])
    check("Minimum metal temperature", min(fields["metal"])+293.15, ref["t_pla_min"])
    require(len(data)==43, "Plate planes")
    n=0
    for rec in data:
        axis, z=rec["axis"], rec["value"]
        flow,metal=rec["stats"]
        check("Full plate area", flow["area"]+metal["area"], [2370,5490,57828][axis], 1.e-6)
        if axis==0 and 110<=z<=285.25:
            check("Six straight legs", flow["area"], 6*math.pi*25)
        if axis==1 and (abs(z)<=7.2 or abs(z)>=70):
            check("Three straight legs", flow["area"], 3*math.pi*25)
        for kind,a in zip(("liquid","metal"),(flow,metal)):
            if not a["count"]:
                require(a["area"]==0 and a["mean"] is None, "Empty section")
                continue
            row=summary[n]
            n+=1
            require(row["medium"]==kind and row["axis"]=="xyz"[axis], "Order of plate cuts")
            check("Plane position", float(row["level_mm"]), z)
            check("Polygons", int(row["polygons"]), a["count"])
            check("Cut area",float(row["area_mm2"]),a["area"],1.e-6)
            check("Area mean",float(row["mean_K"]),a["sum"]/a["area"])
            check("Maximum",float(row["maximum_K"]),a["max"])
            check("Minimum",float(row["minimum_K"]),a["min"])
    require(n==len(summary),"Unaccounted plate cut")
    return len(data)


def interior_planes(metadata, fields):
    count = metadata["per"]
    vertices = fields["disc"]
    velocity = fields["normal"]
    require(count == 477 and len(vertices) == count*8, "Disc grid")
    require(len(velocity) == 1295*count, "Axial field")
    area = []
    for i in range(count):
        x, y = vertices[8*i:8*i+8:2], vertices[8*i+1:8*i+8:2]
        a = math.fsum(x[j-1]*y[j] - x[j]*y[j-1] for j in range(4)) * 5.e-7
        require(a > 0, "Inverted disc element")
        area.append(a)
    total = math.fsum(area)
    check("Flow area", total, math.pi*.005**2, 1e-15)
    offset, reverse_count = 0, 0
    for i, group in enumerate(metadata["planes"]):
        k = "abc"[i]
        require(group["offset"] == offset and group["k"] == k.upper(), "Passage offset")
        source = rows(DATA / "normal" / ("sst_fine_"+k+".csv"))
        require(len(group["stations"]) == len(source), "Plane count")
        fractions = []
        for j, (station, item) in enumerate(zip(group["stations"], source)):
            require(j+1 == int(item["plane"]), "Plane order")
            s, x, y, tx, ty, net, neg, percent = station
            for name, value in (("s_mm",s), ("x_mm",x), ("y_mm",y)):
                check(name, value, float(item[name]))
            check("Unit tangent", math.hypot(tx,ty), 1.0)
            us = velocity[offset:offset+count]
            mass = [1073.55*a*u for a,u in zip(area,us)]
            through = math.fsum(mass)
            backwards = -math.fsum(m for m in mass if m<0)
            ratio = 100*backwards/through
            fractions.append(ratio)
            reverse_count += int(backwards>0)
            share = 100*math.fsum(a for a,m in zip(area,mass) if m<0)/total
            check("Mass flow", through, 1073.55*.128*total, 1e-11)
            check("Atlas net", through, net, 1e-14)
            check("Atlas reversal", backwards, neg, 1e-14)
            check("Atlas area", share, percent)
            check("CSV net", through, float(item["net_kg_s"]), 1e-14)
            check("CSV reversal", backwards, float(item["reverse_kg_s"]), 1e-14)
            for name,value in (("fraction_pct",ratio), ("area_pct",share),
                               ("min_m_s",min(us)), ("max_m_s",max(us))):
                check(name, value, float(item[name]))
            offset += count
        require(fractions.index(max(fractions)) == group["peak"], "Peak index")
        row = rows(DATA / "normal/sst_fine_measurements.csv")[i]
        check("Peak fraction", max(fractions), float(row["fraction_pct"]))
    require(offset == len(velocity) and reverse_count == 196, "Reversed planes")
    return offset


def channels(metadata, fields, reported):
    fluid_count = reported["fluid_n"]
    require(sum(len(a["stations"]) for a in metadata["profiles"]) == 1298, "Section count")
    require(fluid_count == metadata["per"] * 1298, "Liquid volume count")
    for k in ["p", "speed", "t"]:
        require(len(fields[k]) == fluid_count, k)
    check("Peak speed", max(fields["speed"]), reported["vmax"])
    check("Peak coolant temperature", max(fields["t"]) + 293.15, reported["t_fl_max"])
    require(len(fields["wall"]) == 12 * len(fields["q"]), "Wall connectivity")
    areas = [wall_area(fields["wall"], i) for i in range(len(fields["q"]))]
    yplus = math.fsum(a * t for a, t in zip(areas, fields["yp"])) / math.fsum(areas)
    check("Area-mean y+", yplus, reported["yplus"])
    check("Largest y+", max(fields["yp"]), reported["ymax"])
    heat = math.fsum(a * q * 1000 for a, q in zip(areas, fields["q"]))
    check("Integrated wall heat", heat, reported["qfluid"], 2e-7)
    ports = rows(DATA / "reference/branches.csv")
    require(len(ports) == 3, "Three passages")
    mass = math.fsum(float(row["mdot"]) for row in ports)
    mixed = math.fsum(float(row["Tout"]) * float(row["mdot"]) for row in ports) / mass
    dp = math.fsum(float(row["pdrop"]) for row in ports) / len(ports)
    check("Mass rate", mass, 0.128 * 3 * math.pi * 0.005 ** 2 * 1073.55, 1e-10)
    check("Mixed outlet", mixed, reported["Tmix"])
    check("Static pressure drop", dp, reported["pdrop"])
    check("Sensible heat", (mixed - 293.15) * mass * 3281, reported["qcp"], 1e-6)
    check("Static hydraulic power", dp * mass / 1073.55 * 1000, reported["power_mW"])
    check("Integrated pipe heat", math.fsum(float(p["Qwall"]) for p in ports), heat, 2e-7)
    check("Total heat budget", reported["qgen"], heat + reported["qext"], 2e-7)
    return heat, mixed, dp, yplus


def comparable_layouts():
    """Recover common configurations from their physical dimensions and test every pair."""
    from decimal import Decimal as D
    base = DATA / "design"
    groups = {}
    scores = {}
    for r in rows(base / "solutions.csv"):
        widths = tuple(map(D, r["widths_mm"].split()))
        key = (r["gaps"], widths)
        mass = sum(widths, D(0))*148*115*2698 / 10**9
        groups.setdefault(key, {})[r["grid"]] = r["study"]
        scores[r["study"]] = (mass, D(r["peak_K"]), D(r["spread_K"]))
    grids = ("coarse", "medium", "fine")
    common = [v for v in groups.values() if all(g in v for g in grids)]
    tests = rows(base / "matched_pairs.csv")
    expected = {(g,a[g],b[g]) for g in grids for a in common for b in common if a!=b}
    require(len(tests)==len(expected), "Comparison count")
    rejected = set()
    for r in tests:
        a,b = r["selected"],r["comparison"]
        expected.remove((r["grid"],a,b))
        differences = [x-y for x,y in zip(scores[a],scores[b])]
        for k,v in zip(("mass_difference_kg","peak_difference_K","range_difference_K"),differences):
            require(abs(D(r[k])-v) <= D("0.00000000051"), "Grid contrast " + k)
        dominates = all(t<=0 for t in differences) and any(t<0 for t in differences)
        require(int(r["dominates"])==int(dominates), "Three-objective ordering")
        if dominates:
            rejected.add(b)
    require(not expected,"Missing pair")
    reported = rows(base / "matched_layouts.csv")
    require({r["study"] for r in reported}=={x for k in common for x in k.values()},"Common layouts")
    for r in reported:
        tag = r["study"]
        require(bool(int(r["nondominated"])) == (tag not in rejected), "Common-grid decision")
        for metric,col in [(1,"excess_peak_K"),(2,"excess_range_K")]:
            v = scores[tag]
            peers = [scores[k[r["grid"]]] for k in common if scores[k[r["grid"]]][0]==v[0]]
            delta = v[metric]-min(x[metric] for x in peers)
            require(abs(D(r[col])-delta)<D("0.00000000051"), "Fixed mass " + col)
        cells = rows(base / "cells" / (tag+".csv"))
        for k, h in [("peak_cell","T_max"),("warmest_mean_cell","T_mean")]:
            require(int(r[k])==int(max(cells, key=lambda c:D(c[h]))["cell"]), "Location of " + k)
    return len(common), len(tests)


def designs(cubes):
    source = read(SITE / "index.html")
    layouts = json.loads(read(ROOT / "viewer/layouts.json"))
    sections = json.loads(read(ROOT / "viewer/variants.json"))
    for name in ("layouts","variants"):
        require(read(ROOT / ("viewer/" + name + ".json")).strip() in source, "Atlas " + name)
    records = rows(DATA / "design/solutions.csv")
    require(len(records) == len(sections), "Design section count")
    source_rows = {}
    for total, filename in [(6,"level2.csv"), (24,"counts_high.csv")]:
        for row in rows(DATA / "screen" / filename):
            key = total, tuple(map(int,row["positions"].split("-")))
            require(key not in source_rows, "Repeated placement")
            source_rows[key] = row
    unique = set()
    for case in layouts:
        n = case["count"]
        check("Combined sheet thickness", case["mm"] * n, case["budget"])
        require(len(case["choices"]) == math.comb(11,n), "Placement count")
        prev = (0., 0., '')
        for choice in case["choices"]:
            key = case["budget"], tuple(choice["gaps"])
            require(key not in unique and key in source_rows, "Unrecognised case")
            unique.add(key)
            require(len(set(key[1])) == n and min(key[1]) >= 1 and max(key[1]) <= 11, "Gap numbers")
            rank = (round(choice["peak"], 7), round(choice["spread"], 7), source_rows[key]["positions"])
            require(rank >= prev, "Placement ranking")
            prev = rank
            reflected = source_rows[(key[0], tuple(12-x for x in reversed(key[1])))]
            for column in ["peak","mean","spread","Qbase","ext"]:
                check("Reflection symmetry " + column, choice[column], float(reflected[column]), 1e-7)
            for column in ["peak","mean","spread","Qbase","ext"]:
                check(column, choice[column], float(source_rows[key][column]))
            check("Energy to air and plate", choice["Qbase"] + choice["ext"], 137.24928, 1e-6)
    require(len(unique) == len(source_rows) == 1486, "Incomplete set of placements")
    offset = 0
    planes = 0
    for s, r in zip(sections, records):
        name = r["study"]
        cells = rows(DATA / "design/cells" / (name + ".csv"))
        base = rows(DATA / "design/boundary" / (name+".csv"))
        require(len(base) % len(s["owner"]) == 0, name + " bottom shape")
        ny = len(base) // len(s["owner"])
        require(ny == {"coarse":20, "medium":28, "fine":34}[s["level"]], name + " bottom y resolution")
        require(s["study"] == name and s["layers"] == ny and s["offset"] == offset, name + " stacked section index")
        planes += ny
        n = len(s["T"])
        start = offset + (ny//2-1)*n
        require(cubes[start:start+n].tolist()==s["T"], name + " selected section")
        block = cubes[offset:offset+ny*n]
        require(min(block) > 294 and max(block) < 385, name + " scalar range")
        offset += ny*n
        nz = len(s["z"])-1
        dz = [b-a for a,b in zip(s["z"],s["z"][1:])]
        dx = [b-a for a,b in zip(s["edges"],s["edges"][1:])]
        for j, cell in enumerate(cells,1):
            cols = [i for i,owner in enumerate(s["owner"]) if owner==j]
            weights = [dx[i]*dz[k] for i in cols for k in range(nz)]
            temp = [block[y*n+i*nz+k] for y in range(ny) for i in cols for k in range(nz)]
            mean = math.fsum(v*w for v,w in zip(temp,weights*ny))/(ny*math.fsum(weights))
            check(name + " section mean", mean, float(cell["T_mean"]), 2e-6)
            check(name + " section maximum", max(temp), float(cell["T_max"]), 2e-7)
            check(name + " section minimum", min(temp), float(cell["T_min"]), 2e-7)
        check(name + " base heat", math.fsum(float(p["to_plate_W"]) for p in base), s["contact"], 1e-6)
        require([int(p["cell"]) for p in base] == [cell for cell in s["owner"] for _ in range(ny)], name + " stack order")
        if s["gaps"]:
            sheet_fluxes(name, s)
        require(len(cells) == 12 and s["level"] == r["grid"], name)
        means = [float(c["T_mean"]) for c in cells]
        check(name + " spread", max(means)-min(means), s["spread"])
        check(name + " internal peak", max(float(c["T_max"]) for c in cells), s["peak"])
        check(name + " volume mean", math.fsum(means)/12, s["mean"], 2e-6)
        check(name + " direct heat", math.fsum(float(c["Q_bottom"]) for c in cells), float(r["direct_W"]), 1e-6)
        check(name + " source", s["q"] + float(r["net_air_W"]), 137.24928, 1e-6)
        check(name + " plate contact", float(r["direct_W"]) + s["foot"], s["contact"], 1e-6)
        check(name + " added mass", math.fsum(s["widths"])*0.001*0.148*0.115*2698., s["mass"])
        for k,t in [("peak","peak_K"),("q","coolant_W"),("drop","dp_Pa"),("mix","mixed_K"),("spread","spread_K"),
                    ("mean","mean_K"),("plate","plate_max_K"),("foot","feet_W"),("mass","additional_mass_kg")]:
            check(name + " " + k, s[k], float(r[t]))
        require(len(s["owner"])*(len(s["z"])-1) == len(s["T"]), name + " section topology")
        require(len(s["owner"])+1 == len(s["edges"]), name + " horizontal topology")
        check(name + " section peak", max(s["T"]), float(r["section_peak_K"]))
        check(name + " section height", s["z"][-1]-s["z"][0], 115)
        check(name + " section length", s["edges"][-1]-s["edges"][0], 336+math.fsum(s["widths"]))
        for i, mean in enumerate(means,1):
            width = math.fsum(s["edges"][j+1]-s["edges"][j] for j,u in enumerate(s["owner"]) if u==i)
            check(name + " cell width", width, 28.)
            check(name + " individual mean", mean, s["means"][i-1], 1e-6)
    require(offset==len(cubes), "Trailing design data")
    print(f"{offset} cell and sheet volumes across {planes} transverse layers.")
    return len(unique),len(sections)


def worst_transfer(mm, nz, points):
    """Recompute the worst-case responses for all eligible start points from the CSV."""
    folder = DATA / "design"
    ref = json.loads(read(folder / f"tolerance{mm}_{nz}.json"))
    filename = folder / f"tailored{mm}_{nz}.csv.gz"
    require(hashlib.sha256(filename.read_bytes()).hexdigest() == ref["input_sha256"], "Responses")
    require(ref["states_per_centre"] == 31, "One unperturbed and 30 perturbed states")
    pool = {}
    for widths, val in points.items():
        if min(widths)<1 or max(widths)>7:
            continue
        group = [val]
        for a in range(6):
            for b in range(6):
                if a==b:
                    continue
                key = list(widths)
                key[a] -= 1
                key[b] += 1
                group.append(points[tuple(key)])
        pool[widths] = tuple(max(g[j] for g in group) for j in (0,1))
    require(len(pool)==9331==ref["centres"], "Eligible starting points")
    for j,metric in enumerate(("peak","spread")):
        def score(key):
            return pool[key][j],pool[key][1-j],points[key][j],points[key][1-j],key
        optimum = min(pool,key=score)
        chosen = ref[metric]["smallest_worst"]
        require([(16+t)*mm/20 for t in optimum] == chosen["gauges"], "Minimax gauges")
        check("Minimax response",pool[optimum][j],chosen["worst_"+metric]["worst"])
        check("Equal response",pool[(4,)*6][j],ref["uniform"]["worst_"+metric]["worst"])
        require(sum(r[j]==pool[optimum][j] for r in pool.values()) == chosen["ties"], "Minimax ties")
        original = min(pool,key=lambda t:(points[t][j],points[t][1-j],t))
        check("At nominal optimum",pool[original][j],ref[metric]["smallest_nominal"]["worst_"+metric]["worst"])


def width_studies(metadata, fields):
    """Match every fixed-mass allocation to the plate trace and the browser point cloud."""
    folder = DATA / "design"
    seen = set()
    count = 0
    for group in metadata["gauges"]:
        mm = group["nominal"]
        require(mm in (1, 4) and mm not in seen, "Sheet thickness")
        seen.add(mm)
        tag = f"tailored{mm}"
        study = json.loads(read(folder / (tag + ".json")))
        trace = rows(folder / f"boundary_{tag}.csv")
        flat = "fin_coarse_even" if mm == 1 else "fin_coarse_thick4"
        points = rows(folder / "boundary" / (flat + ".csv"))
        require(len(points) == 1200 and len(trace) == len(group["boundary"]) == 60, "Sample count")
        for k, (row, vertex) in enumerate(zip(trace,group["boundary"])):
            col = points[20*k:20*(k+1)]
            x, t = float(row["x_mm"]), float(row["base_K"])
            for j, p in enumerate(col):
                check("Trace x", float(p["x_mm"]), x)
                check("Uniform y", float(p["y_mm"]), -70.3 + 7.4*j)
            check("Trace T", math.fsum(float(p["base_K"]) for p in col)/20, t)
            check("Web trace x", vertex[0], x)
            check("Web trace T", vertex[1], t)
        values = fields[group["field"]]
        expected = sum((-1)**k * math.comb(6,k) * math.comb(29-9*k,5) for k in range(3))
        require(len(values) == 6 * expected and group["count"] == expected, "Allocation count")
        client = json.loads(read(folder / f"{tag}_client.json"))
        require(client["data"] == metadata["external"][group["field"]]["sha256"], "Cloud identity")
        require(client["unknowns"] == expected * 102 * 48 and client["maxErr"] < 1e-7, "Field test")
        for key, source in [("solver","conduction.js"), ("interface","gauge_model.js")]:
            require(client[key] == hashlib.sha256((ROOT / "viewer" / source).read_bytes()).hexdigest(), key)
        for nz, info in zip((24,48), study["levels"], strict=True):
            require(info["nz"] == nz and info["configurations"] == expected, "Grid")
            require(info["checks_per_case"] == nz*(12*info["nx"]+6), "Grid dimensions")
            require(info["largest_difference_K"] < 1e-7, "Field agreement")
            visited = set()
            choices = {}
            low = math.inf
            front = []
            selected = {key:info[key] for key in ("uniform", "min_peak", "min_spread")}
            positions = {}
            prev = 0.
            with gzip.open(folder / f"{tag}_{nz}.csv.gz", "rt", encoding="ascii") as stream:
                for index, row in enumerate(csv.DictReader(stream)):
                    dims = [float(row[f"t{i}_mm"]) for i in (1,3,5,7,9,11)]
                    units = [round(20*w/mm)-16 for w in dims]
                    require(sum(units)==24 and min(units)>=0 and max(units)<=8, "Fixed mass")
                    require(all(abs((16+t)*mm/20-w)<1e-9 for t,w in zip(units,dims)), "Thickness step")
                    code = sum(d * 9**j for j, d in enumerate(units))
                    require(code not in visited, "Duplicate allocation")
                    visited.add(code)
                    summary = [float(row[key]) for key in ("peak_K","spread_K","mean_K","base_W","air_W")]
                    peak, spread, mean, base, air = summary
                    choices[tuple(units)] = (peak,spread)
                    require(peak>=prev-1.01e-7 and peak>mean>293 and spread>0, "Thermal ranking")
                    prev = peak
                    check("Heat transfer", base+air, 137.24928, 1e-6)
                    require(int(row["frontier"]) == int(spread<low), "Trade-off marker")
                    if spread<low:
                        require(info["frontier"][len(front)]["gauges"] == dims, "Trade-off widths")
                        low = spread
                        front.append(index)
                    for name, ref in selected.items():
                        if dims == ref["gauges"]:
                            positions[name] = index
                            for y, key in zip(summary, ("peak","spread","mean","Qbase","Qair")):
                                check("Prediction " + key, y, ref[key])
                    if nz==48:
                        require(list(values[index*6:index*6+6]) == [code]+summary, "Displayed allocation")
            worst_transfer(mm, nz, choices)
            require(len(visited)==expected and front[0]==positions["min_peak"]==0, "Minimum peak")
            require(len(front)==len(info["frontier"]) and front[-1]==positions["min_spread"], "Minimum spread")
            if nz==48:
                require(positions==group["targets"] and front==group["active"], "Interactive selections")
                count += len(visited)
    require(1 in seen, "Thickness study")
    return count


def load_shifts(metadata, fields):
    """Integrate the surface and volume differences, including the local contact warming."""
    shifts=metadata.get("changes",[])
    if not shifts:
        return
    require(shifts==json.loads(read(DATA/"design/wet.json")), "Matching wall comparison")
    designs={r["study"]:r for r in json.loads(read(ROOT/"viewer/variants.json"))}
    baseline=designs['sst_fine']
    area=[wall_area(fields["wall"],i) for i in range(len(fields["wt"]))]
    total=math.fsum(area)
    for change in shifts:
        mm=change["mm"]
        case=designs["fin_fine_even" if mm==1 else "fin_fine_thick4"]
        wt,q=(fields[change[k]] for k in ("temperature","flux"))
        require(len(wt)==len(q)==len(area)==change["n_faces"],"Wall surface area count")
        dt=[x-y for x,y in zip(wt,fields["wt"])]
        dq=[x-y for x,y in zip(q,fields["q"])]
        check("Wetted area",total,change["area_m2"])
        check("Coolant power",math.fsum(x*y*1000 for x,y in zip(q,area)),case["q"],1e-6)
        check("Wall power gain",math.fsum(x*y*1000 for x,y in zip(dq,area)),change["extra_W"],1e-6)
        check("Mean temperature rise",math.fsum(x*y for x,y in zip(dt,area))/total,change["wall_mean_K"])
        check("Smallest rise",min(dt),change["wall_min_K"])
        check("Largest rise",max(dt),change["wall_max_K"])
        check("Local losses",100*math.fsum(a for x,a in zip(dq,area) if x>0)/total,change["wall_gained_pct"])
        delta,vol=[],[]
        cubes=fields["stacks"]
        count=len(baseline["owner"])
        nz=len(case["z"])-1
        for iy in range(case["layers"]):
            k=0
            for j,owner in enumerate(case["owner"]):
                if owner==0:
                    continue
                require(owner==baseline["owner"][k],"Material coordinates")
                dx=case["edges"][j]-baseline["edges"][k]
                check("Cell displacement",dx,change["shift_mm"][owner-1])
                for iz in range(nz):
                    before=baseline["offset"]+(iy*count+k)*nz+iz
                    after=case["offset"]+(iy*len(case["owner"])+j)*nz+iz
                    delta.append(cubes[after]-cubes[before])
                    vol.append((case["z"][iz+1]-case["z"][iz])*(case["edges"][j+1]-case["edges"][j])*148/case["layers"])
                k+=1
            require(k==count,"Matched columns")
        require(len(delta)==change["n_solid"], "Matched volumes")
        check("Coldest change",min(delta),change["cell_min_K"])
        check("Warmest change",max(delta),change["cell_max_K"])
        check("Mean cell change",math.fsum(t*v for t,v in zip(delta,vol))/math.fsum(vol),change["cell_mean_K"])
        check("Volume cooled",100*math.fsum(v for t,v in zip(delta,vol) if t<0)/math.fsum(vol),change["cooled_pct"])
    print(len(shifts), "designs compared on",len(area),"identical faces and",len(delta),"cell volumes each.")


def check_profiles(metadata, fields):
    data = metadata.get('outlets')
    if not data:
        return
    v = fields['exitFields']
    weights = data['area']
    n = len(weights)
    total = math.fsum(weights)
    require(n == data['counts'][0] == len(data['polygons']) and len(v) == 2*3*3*n*2, "Outlet shape")
    require(data['models'] == ['SST','Laminar'] and data['ports'] == list('ABC'), "Outlet keys")
    check("Outlet coverage", 100*total/(25*math.pi), data['coverage'])
    for poly, a in zip(data['polygons'], weights):
        require(a > 0, "Positive polygon area")
        check("Area of outline", math.fsum(x*b-y*a for (x,y),(a,b) in zip(poly, poly[1:]+poly[:1]))/2, a)
    patches = rows(DATA/'sensitivity/outlet_patches.csv')
    require(len(patches) == n*6, "Patch data count")
    for k,row in enumerate(patches):
        i,r = divmod(k,6)
        require(i+1 == int(row['patch']) and row['model'] == data['models'][r//3].lower() and
                row['port'] == data['ports'][r%3], "Patch identifiers")
        check("Patch area", weights[i], float(row['area_mm2']))
        for j,grid in enumerate(('coarse','medium','fine')):
            p = 2*((r*3+j)*n+i)
            check("Patch speed", v[p], float(row[grid+'_u_mm_s']))
            check("Patch temperature", v[p+1], float(row[grid+'_T_K']))
    reference = rows(DATA/'sensitivity/profile_rms.csv')
    require(len(reference) == 6, "RMS rows")
    for r, ref in enumerate(reference):
        require(ref['model'] == data['models'][r//3].lower() and ref['port'] == 'ABC'[r%3], "Profile order")
        for g, tag in enumerate(('cm','mf')):
            for k, col, scale in [(0,'u_'+tag+'_mm_s',1), (1,'T_'+tag+'_mK',1000)]:
                start = ((r*3+g)*n)*2+k
                delta = [(v[i+2*n]-v[i])*scale for i in range(start,start+2*n,2)]
                error = math.sqrt(math.fsum(x*x*w for x,w in zip(delta,weights))/total)
                check("Profile "+col, error, float(ref[col]), 2.e-8)


def operating(metadata, fields):
    book=metadata.get("operating")
    if not book:
        return
    folder=DATA/"conditions"
    require(book==json.loads(read(folder/"index.json")), "Operating metadata")
    data=fields["operating"]
    require(metadata["external"]["operating"]["sha256"]==book["sha256"],"Station values")
    start=0
    cases=book["cases"]
    records=rows(folder/"results.csv")
    for result,case in zip(records,cases,strict=True):
        stem=case["study"]
        source=folder/stem
        require(start==case["offset"] and stem==result["study"], "Condition order")
        summary=json.loads(read(source/"summary.json"))
        for k in result:
            if k in ("study","reverse"):
                require(result[k]==case[k], "Condition identity")
            else:
                check(k,float(result[k]),case[k])
                if k in summary:
                    check(k,case[k],summary[k])
        check("Load",case["qext"]+case["qfluid"],137.24928,1e-5)
        check("Power",case["pdrop"]*case["flow_lmin"]/60,case["power_mW"],1e-6)
        check("Speed",3*60000*case["U"]*math.pi*(.005**2),case["flow_lmin"])
        raw=gzip.decompress((source/"stations.csv.gz").read_bytes())
        rings=list(csv.DictReader(raw.decode("utf-8-sig").splitlines()))
        n=sum(len(path)-1 for path in book["paths"])
        require(n==len(rings), "Station count")
        for k in book["columns"]:
            require(all(data[start+i]==float(row[k]) for i,row in enumerate(rings)), "Section data "+k)
            start+=n
        rate=0.
        for path_index,letter in enumerate("ABC"):
            path=book["paths"][path_index]
            selected=[row for row in rings if row["branch"]==letter]
            r=case["branches"][path_index]
            require(len(selected)+1==len(path), "Strip count")
            for i,row in enumerate(selected):
                for k,j in [("x_mm",0),("y_mm",1),("s_mm",4)]:
                    check(k,float(row[k]),.5*(path[i][j]+path[i+1][j]))
            wall=math.fsum(float(row["Qincrement_W"]) for row in selected)
            rate+=wall
            check("Passage heat",wall,r["Qwall"],1e-7)
            check("Passage speed",max(float(row["Umax_m_s"]) for row in selected),r["speed_max"])
        check("Heat pickup",rate,case["qfluid"],1e-5)
        faces=rows(source/"base.csv")
        x,y=case["x"],case["y"]
        require(len(faces)==(len(x)-1)*(len(y)-1), "Contact coverage")
        for i,face in enumerate(faces):
            ix,iy=divmod(i,len(y)-1)
            check("Face x",float(face["x_mm"]),.5*(x[ix]+x[ix+1]))
            check("Face y",float(face["y_mm"]),.5*(y[iy]+y[iy+1]))
            require(case["labels"][ix]==int(face["cell"]), "Cell assignment")
            require(float(face["base_K"])==data[start+i], "Face temperature")
            require(float(face["to_plate_W"])==data[start+len(faces)+i], "Face heat rate")
        check("Stack heat",math.fsum(float(t["to_plate_W"]) for t in faces),case["qcontact"],1e-6)
        start+=2*len(faces)
    require(start==len(data),"Operating field size")
    for choice in book["groups"]:
        a,b=[cases[choice[k]] for k in ("baseline","test")]
        require(all(a[k]==b[k] for k in ("x","y","n","labels","sheet")),"Same grid")
    print(len(book["groups"]),"boundary changes and",start,"matched station and face values.")


def liquid_grid():
    folder=DATA/"flow"
    if not folder.exists():
        return
    summary=json.loads(read(folder/"summary.json"))
    mesh=json.loads(read(folder/"mesh.json"))
    limits=rows(folder/"branches.csv")
    turns=[t for t in rows(DATA/"sensitivity/turns.csv") if t["grid"]=="flow4"]
    reverse=rows(folder/"measurements.csv")
    require(len(limits)==len(turns)==len(reverse)==3,"Three fluid-only passages")
    require(summary["n"]==mesh["volumes"]==int(turns[0]["n_liquid"]),"Fluid volume count")
    check("Mean pressure drop",math.fsum(float(t["pdrop"]) for t in limits)/3,summary["pdrop"])
    check("Maximum y+",max(float(t["ymax"]) for t in limits),summary["ymax"])
    check("Maximum speed",max(float(t["full_peak"]) for t in turns),summary["vmax"])
    iters=rows(folder/"iterations.csv")
    check("Iterations",float(iters[-1]["step"]),summary["iterations"])
    check("Largest residual",float(iters[-1]["rmax"]),summary["rmax"],1e-15)
    check("Last maximum speed",float(iters[-1]["vmax"]),summary["vmax"])
    require(not summary["tests_failed"] and summary["rmax"]<2e-7,"Fluid-only solution")
    count=0
    for branch,t,record in zip(limits,turns,reverse):
        k=branch["branch"]
        require(k.upper()==record["passage"]==t["passage"],"Branch identifier")
        stations=rows(folder/(k+".csv"))
        require(len(stations)==int(record["between"]),"Number of interior planes")
        check("Local peak",float(t["full_peak"]),float(branch["max_speed"]))
        check("Mass flow",float(branch["mdot"]),1073.55*math.pi*0.005**2*0.128,1.e-11)
        for i,line in enumerate(stations,1):
            require(int(line["plane"])==i,"Section index")
            net=float(line["net_kg_s"])
            check("Conservation",net,float(branch["mdot"]),1.1e-8)
            check("Reversed flux",100*float(line["reverse_kg_s"])/net,float(line["fraction_pct"]))
        peak=max(stations,key=lambda u:float(u["fraction_pct"]))
        check("Distance",float(peak["s_mm"]),float(record["s_mm"]))
        check("Reverse fraction",float(peak["fraction_pct"]),float(record["fraction_pct"]))
        count+=(1+len(stations))*int(t["n_section"])
    require(count==summary["n"],"Section sums reproduce total liquid mesh")
    print(f"Hydraulic comparison on {count:,} fluid volumes checked.")


def main():
    n = manifest()
    liquid_grid()
    metadata, fields = load_atlas()
    ref = json.loads(read(DATA / "reference/summary.json"))
    for k, value in metadata["metrics"].items():
        check("Atlas " + k, value, ref[k])
    check_profiles(metadata, fields)
    operating(metadata, fields)
    load_shifts(metadata, fields)
    power = cell_volumes(metadata, fields, ref)
    heat, mixed, dp, yplus = channels(metadata, fields, ref)
    geometry = plate_cuts(metadata, fields, ref)
    faces = interior_planes(metadata, fields)
    levels = regions(metadata, fields)
    base_problem(ref)
    cuts, limits = plate_and_base(ref)
    print(f"{levels} volume selections, {cuts} plate sections and {limits} isothermal bases checked.")
    placements = rows(DATA / "screen/level2.csv")
    require(len(set(r["positions"] for r in placements)) == math.comb(11, 6), "Layout count")
    winner = min(placements, key=lambda r: float(r["peak"]))
    require(winner["positions"] == "1-3-5-7-9-11", "Reduced-model minimum")
    print(f"{geometry} conjugate cuts through {len(fields['t'])+len(fields['metal'])} metal and liquid volumes.")
    print(f"{faces} transverse faces integrated on 1295 internal planes.")
    print(f"{n} file hashes, {len(fields)} arrays and {len(metadata['gallery'])} native exports verified.")
    print(f"Generation {power:.5f} W, coolant uptake {heat:.6f} W, mixed outlet {mixed:.6f} K")
    print(f"Delta p {dp:.6f} Pa, mean y+ {yplus:.6f}, peak cell T {ref['t_peak']:.6f} K")
    gauges = width_studies(metadata, fields)
    print(f"{gauges} fixed-mass allocations checked at each of two resolutions.")
    total, count = designs(fields["stacks"])
    layouts, contrasts = comparable_layouts()
    print(f"{layouts} configurations on all grids, {contrasts} directed comparisons verified.")
    print(f"Reduced model, {total} arrangements. The 6 mm budget has its minimum at {winner['positions']}.")
    print(f"{count} three-dimensional solutions checked against cell tables and extracted sections.")


if __name__ == "__main__":
    main()
