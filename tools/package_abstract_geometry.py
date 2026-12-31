"""Create an exact deterministic source-only archive for the abstract geometry study."""
import hashlib
import io
import json
from pathlib import Path
import sys
import tarfile

ROOT = Path(__file__).resolve().parents[1]
FILES = (
    "LICENSE",
    "docs/AABB_SEARCH.md",
    "src/futhark/math.fut",
    "src/futhark/mesh.fut",
    "src/futhark/bvh.fut",
    "src/futhark/distance.fut",
    "src/futhark/aabb_tree.fut",
    "src/futhark/lattice_triangle_search.fut",
    "tools/package_abstract_geometry.py",
    "tools/verify_abstract_geometry.py",
)

def add(archive, path, data):
    member = tarfile.TarInfo(path)
    member.size = len(data)
    member.mode = 0o644
    member.mtime = 0
    archive.addfile(member, io.BytesIO(data))

def main():
    files = {path: (ROOT / path).read_bytes() for path in FILES}
    manifest = {path: hashlib.sha256(data).hexdigest() for path,data in files.items()}
    with tarfile.open(sys.argv[1], "w", format=tarfile.USTAR_FORMAT) as archive:
        for path,data in sorted(files.items()):
            add(archive,path,data)
        add(archive,"MANIFEST.json",(json.dumps(manifest,sort_keys=True,indent=2)+"\n").encode())

if __name__ == "__main__":
    main()
