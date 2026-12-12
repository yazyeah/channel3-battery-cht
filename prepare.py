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
    parser.add_argument("levels", nargs="+", choices=["coarse", "medium", "fine"])
    args = parser.parse_args()
    for folder in ["work", "work/mesh", "work/tmp", "results", "results/verification", "review", "report/figures", "report/native"]:
        (ROOT / folder).mkdir(exist_ok=True, parents=True)
    cfg = ROOT / "work/autolegend.json"
    if not cfg.exists():
        shutil.copyfile(ROOT / "plans/autolegend.json", cfg)
    official = json.loads((ROOT / "data/meshes.json").read_text())
    for name in args.levels:
        base = ROOT / "work/mesh" / name
        out = base.with_suffix(".msh")
        if not out.exists():
            mesh(name)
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
