"""Prepare a fresh working tree for the reference case. Does not start Fluent."""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import sys
import os

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from mesh import main as mesh


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("levels", nargs="*", metavar="GRID", help="coarse, medium, fine")
    parser.add_argument("--design", action="store_true", help="generate the extra meshes for plans/design.json")
    parser.add_argument("--flow", action="store_true", help="build the isothermal momentum grid")
    args = parser.parse_args()
    if not args.levels and not args.design and not args.flow:
        parser.error("Choose one or more levels, --design or --flow.")
    if any(v not in ("coarse","medium","fine") for v in args.levels):
        parser.error("Unknown grid. The available grids are coarse, medium and fine.")
    for folder in ["work", "work/mesh", "work/tmp", "results", "results/verification", "review", "report/figures", "report/native"]:
        (ROOT / folder).mkdir(exist_ok=True, parents=True)
    cfg = ROOT / "work/autolegend.json"
    if not cfg.exists():
        shutil.copyfile(ROOT / "plans/autolegend.json", cfg)
    official = json.loads((ROOT / "data/meshes.json").read_text())
    chosen = list(args.levels)
    if args.design:
        book = json.loads((ROOT / "data/design/meshes.json").read_text())
        chosen.extend(book.keys())
        official.update(book)
    if args.flow:
        flow_file = ROOT / "data/flow/mesh.json"
        if not flow_file.exists():
            raise ValueError("The optional isothermal mesh is absent from this release.")
        chosen.append("flow4")
        official["flow4"] = json.loads(flow_file.read_text())
    for name in chosen:
        base = ROOT / "work/mesh" / name
        out = base.with_suffix(".msh")
        if not out.exists():
            if name == "flow4":
                from flow_grid import build
                build()
            elif name in ("coarse", "medium", "fine"):
                mesh(name)
            else:
                record = official[name]
                level = record["level"]
                if not name.startswith(level + "_"):
                    raise ValueError("Inconsistent level " + name)
                mesh(level, positions=record["positions"], thick=record["insert_width_mm"], tag=name[len(level):])
        for suffix in [".msh", ".npz", ".json"]:
            if not base.with_suffix(suffix).is_file():
                raise FileNotFoundError("Incomplete mesh " + name + ". Start with a clean working directory.")
        with out.open("rb") as f:
            hash_mesh = hashlib.file_digest(f, "sha256").hexdigest()
        if hash_mesh != official[name]["sha256"]:
            raise ValueError(name + " mesh differs from the reference. Check precision, operating system and dependencies.")
        print(name, official[name]["volumes"], "control volumes, matching mesh checksum")
    if "AWP_ROOT252" not in os.environ:
        print("Geometry is ready. Set AWP_ROOT252 to the Ansys 2025 R2 installation before running Fluent.")


if __name__ == "__main__":
    main()
