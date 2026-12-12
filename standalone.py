"""Build one offline HTML file from this release without Ansys or third-party packages."""
import base64
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SITE = ROOT / "docs"
sys.path.insert(0, str(ROOT / "src"))
from web_atlas import materials


def build():
    page = (SITE / "index.html").read_text(encoding="utf8")
    metadata = json.loads(re.search(r'<script type="application/json" id="dataset">(.+?)</script>', page)[1])
    files = metadata.pop("external")
    shell, cover = materials()
    shell = shell.replace("<!--COVER-->", "data:image/png;base64," + base64.b64encode(cover).decode())
    head, tail = shell.split("<!--ARCHIVE-->")
    output = ROOT / "Channel3_Atlas.html"
    with output.open("wb") as f:
        f.write(head.encode("utf8"))
        f.write(b'<script type="application/json" id="dataset">')
        f.write(json.dumps(metadata, ensure_ascii=False, separators=(",", ":")).encode("utf8"))
        f.write(b"</script>\n")
        for k, item in files.items():
            filename = (SITE / item["url"]).resolve()
            if not filename.is_relative_to(SITE):
                raise ValueError(k)
            raw = filename.read_bytes()
            buf = gzip.decompress(raw) if item["gzip"] else raw
            if hashlib.sha256(buf).hexdigest() != item["sha256"]:
                raise ValueError("Field mismatch in " + k)
            f.write(f'<script type="application/octet-stream" id="arr_{k}">'.encode())
            f.write(base64.b64encode(buf))
            f.write(b"</script>\n")
        f.write(tail.encode("utf8"))
    reference = json.loads((ROOT / "data/atlas.json").read_text())
    with output.open("rb") as f:
        sha = hashlib.file_digest(f, "sha256").hexdigest()
    if sha != reference["html_sha256"]:
        raise ValueError("Offline file differs from the released data. Check your checkout and line endings.")
    print(output, sha)


if __name__ == "__main__":
    build()
