"""Map each resolved wall ring, liquid section and cell foot to physical coordinates."""
from pathlib import Path
import csv
import gzip
import hashlib
import io
import json
import sys

import numpy as np
from geometry import ROOT, centreline
from mesh import LEVELS

DATA = ROOT / "data/conditions"
MEASURED = ROOT / "results"
WORK = ROOT / "work"
# The metallic feet have separate geometries. Always compare like with like.
SETS = [
    ("speed", "loads", "sst_coarse", [
        ("low_coarse", "Slower supply"),
        ("high_coarse", "Faster supply"),
        ("ambient_coarse", "Cooler air"),
        ("ratio_coarse", "Viscosity ratio of one"),
    ]),
    ("direction", "port_direction", "sst_coarse", [
        ("inner_coarse", "Reverse A"),
        ("counter_coarse", "Reverse B"),
        ("outer_coarse", "Reverse C"),
        ("reverse_coarse", "Reverse all passages"),
    ]),
    ("contact", "contact", "fin_coarse_even", [
        ("foot_coarse_even", "Bond resistance · 1 mm"),
    ]),
    ("contact", "contact", "fin_coarse_thick4", [
        ("foot_coarse_thick4", "Bond resistance · 4 mm"),
    ]),
]
RINGS = ("Umax_m_s", "Ucross_rms", "p_area_Pa", "Tarea_K", "Twall_K",
         "flux_mean_W_m2", "shear_mean_Pa", "yplus", "Qincrement_W")
BRANCH = ("Uin","mdot","Tout","Qwall","pdrop","speed_max","power_mW")
SCALARS = ("qfluid","qcontact","qext","flow_lmin","Tmix","pdrop","power_mW","t_peak",
           "t_pla_max","mean_spread","n","vmax","yplus","ymax","base_T_avg")
FILES = ("summary.json","branches.csv","cell_summary.csv","stations.csv","base.csv","config.json")


def json_read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def cases(released=False):
    groups, items = [], {}
    for key, plan, anchor, changes in SETS:
        if released:
            available = (ROOT/"plans"/(plan+".json")).exists()
        else:
            available = (MEASURED/"conditions"/(key+".json")).is_file()
        if not available:
            continue
        cases = [anchor] + [t[0] for t in changes]
        for stem in cases:
            if stem not in items:
                items[stem] = len(items)
        groups += [{"family":key,"baseline":items[anchor],"test":items[name],"title":title}
                   for name,title in changes]
    return groups, list(items)


def source(stem,rep,name):
    job = stem+"_"+rep
    if name == "config.json":
        return WORK / job / name
    if name == "base.csv":
        return MEASURED / "conduction" / (job + "_base.csv")
    return MEASURED / job / name


def table_bytes(stem,rep,name,released):
    if released:
        if name == "stations.csv":
            return gzip.decompress((DATA/stem/(name+".gz")).read_bytes())
        return (DATA/stem/name).read_bytes()
    return source(stem,rep,name).read_bytes()


def grid_info():
    paths = []
    for k in "abc":
        pos,vel,arclength = centreline(k,*LEVELS["coarse"][4:7])
        assert np.allclose(np.linalg.norm(vel,axis=1),1.,rtol=0,atol=1e-13)
        paths.append(np.column_stack((pos,vel,arclength)))
    return paths


def extract(stem,rep,paths,released=False):
    if not released:
        pair = json_read(MEASURED/"paired"/stem/"summary.json")
        assert pair["tests"] == pair["exact_groups"] and not pair["failed_checks"]
        check = json_read(MEASURED/"conduction"/(stem+"_"+rep+".json"))
        assert check["max_abs_K"] < 1e-6 and check["max_face_W"] < 1e-7
    def get(name):
        return table_bytes(stem,rep,name,released).decode("utf-8-sig")
    def table(name):
        return list(csv.DictReader(io.StringIO(get(name))))
    r = json.loads(get("summary.json"))
    cfg = json.loads(get("config.json"))
    assert r["tests_failed"]==0 and cfg["mesh"].startswith("coarse")
    assert abs(r["qgen"]-137.24928) < 1e-8 and abs(r["qfluid"]+r["qext"]-r["qgen"]) < 1e-5
    speed = cfg.get("velocities",[.128]*3)
    assert min(speed)==max(speed)
    assert abs(r["flow_lmin"]-3*speed[0]*np.pi*25.e-6*60000)<1.e-8
    values = {k:r[k] for k in SCALARS}
    values.update(study=stem,reverse=cfg.get("reverse",""),ratio=cfg.get("ratio",10.),
                  ambient=cfg.get("ambient",300.),U=speed[0],
                  resistance=cfg.get("contact_thickness",{}).get("fin-foot",0.),
                  sheet=cfg.get("insert_width_mm",0.))
    branches = table("branches.csv")
    rows = table("stations.csv")
    rings = np.asarray([[float(row[k]) for row in rows] for k in RINGS])
    n = int(sum(len(p)-1 for p in paths))
    assert rings.shape==(len(RINGS),n)
    values["branches"]=[]
    begin = 0
    for letter,branch,p in zip("ABC",branches,paths,strict=True):
        assert branch["branch"]==letter and abs(float(branch["Uin"])-speed[0])<1e-9
        totals = {k:float(branch[k]) for k in BRANCH}
        values["branches"].append(totals)
        end=begin+len(p)-1
        part=rows[begin:end]
        assert all(row["branch"]==letter and int(row["slab"])==j+1 for j,row in enumerate(part))
        xyz = np.array([[float(row[k]) for k in ("x_mm","y_mm","s_mm")] for row in part])
        assert np.max(abs(xyz-.5*(p[1:]+p[:-1])[:,[0,1,4]]))<1.e-8
        assert abs(rings[-1,begin:end].sum()-totals["Qwall"])<1.e-7
        assert abs(rings[0,begin:end].max()-totals["speed_max"])<1.e-8
        assert abs(totals["mdot"]-1073.55*speed[0]*np.pi*25.e-6)<1.e-9
        begin=end
    assert abs(np.mean([b["Tout"] for b in values["branches"]])-r["Tmix"])<1.e-8
    assert abs(np.mean([b["pdrop"] for b in values["branches"]])-r["pdrop"])<1.e-7
    assert abs(rings[-1].sum()-r["qfluid"])<1e-5
    base = table("base.csv")
    nx,ny,nz=LEVELS["coarse"][-3:]
    widths=[]
    owner=[]
    for i in range(1,13):
        widths.extend([28./nx]*nx)
        owner.extend([i]*nx)
        if i in cfg.get("positions",[]):
            widths.extend([values["sheet"]/2]*2)
            owner.extend([0,0])
    x=np.cumsum([0.]+widths)
    x+=.5*(366.-x[-1])
    y=np.linspace(-74.,74.,ny+1)
    footprint=np.asarray([[float(row[k]) for row in base] for k in ("base_K","to_plate_W")])
    assert footprint.shape==(2,ny*len(widths))
    xmid=np.repeat(.5*(x[1:]+x[:-1]),ny)
    ymid=np.tile(.5*(y[1:]+y[:-1]),len(widths))
    area=np.outer(np.diff(x),np.diff(y))
    assert max(abs(xmid-[float(row["x_mm"]) for row in base]))<1.e-8
    assert max(abs(ymid-[float(row["y_mm"]) for row in base]))<1.e-8
    labels=np.repeat(owner,ny)
    assert np.array_equal(labels,[int(row["cell"]) for row in base])
    assert abs(footprint[1].sum()-r["qcontact"])<1.e-6
    assert abs(footprint[0,labels>0].mean()-r["base_T_avg"])<1e-7
    cells=table("cell_summary.csv")
    assert len(cells)==12
    for i,cell in enumerate(cells,1):
        assert abs(footprint[1,labels==i].sum()-float(cell["Q_bottom"]))<1.e-6
        assert abs(footprint[0,labels==i].mean()-float(cell["T_bottom"]))<1.e-6
    assert abs(np.ptp([float(c["T_mean"]) for c in cells])-r["mean_spread"])<1.e-7
    values.update(x=x.tolist(),y=y.tolist(),labels=owner)
    return values, np.concatenate((rings.ravel(),footprint.ravel()))


def build(rep,released=False,override=None):
    groups,names = cases(released) if override is None else override
    if not names:
        return None,None
    paths=grid_info()
    pieces=[]
    info=[]
    offset=0
    for stem in names:
        values,blob=extract(stem,rep,paths,released=released)
        assert np.isfinite(blob).all()
        values["offset"]=offset
        offset+=blob.size
        pieces.append(blob)
        info.append(values)
    for item in groups:
        a,b=[info[item[k]] for k in ("baseline","test")]
        for field in ("x","y","labels","n","sheet"):
            assert a[field]==b[field]
    result=np.concatenate(pieces).astype("<f8")
    index=dict(groups=groups,cases=info,paths=[p.tolist() for p in paths],
               columns=list(RINGS),sha256=hashlib.sha256(result.tobytes()).hexdigest())
    return index,result


def publish(rep,add):
    released=DATA.is_dir() and not (MEASURED/"conditions"/"speed.json").is_file()
    record,fields=build(rep,released)
    if record is not None:
        add("operating",fields)
    return record


def check(released=False):
    if released:
        record,fields=build("a",True)
        assert record==json_read(DATA/"index.json")
        assert fields.tobytes()==gzip.decompress((ROOT/"docs/fields/operating.pack").read_bytes())
    else:
        record,fields=build("a")
        other,second=build("b")
        assert record==other and fields.tobytes()==second.tobytes()
        (MEASURED/"conditions"/"index.json").write_text(
            json.dumps(record,ensure_ascii=False,allow_nan=False,indent=2),encoding="utf8")
    print("Changing conditions",len(record["cases"]),"cases",len(record["groups"]),
          "paired comparisons",fields.size,"scalars", record["sha256"])


if __name__=="__main__":
    check("--released" in sys.argv)
