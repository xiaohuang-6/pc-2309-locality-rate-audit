"""Build or verify deterministic SHA-256 manifest.json for the repository."""
import hashlib
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _guard import assert_unoptimized, write_json

assert_unoptimized()

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
EXCLUDE_DIRS = {".git", "__pycache__"}
EXCLUDE_FILES = {"manifest.json", "tz_verify"}


def collect_hashes() -> dict:
    files = {}
    for dp, dns, fns in os.walk(ROOT):
        dns[:] = sorted(d for d in dns if d not in EXCLUDE_DIRS)
        for fn in sorted(fns):
            if fn in EXCLUDE_FILES or fn.endswith((".pyc", ".pyo", ".o")):
                continue
            full = os.path.join(dp, fn)
            rel = os.path.relpath(full, ROOT).replace(os.sep, "/")
            h = hashlib.sha256()
            with open(full, "rb") as fh:
                for chunk in iter(lambda: fh.read(65536), b""):
                    h.update(chunk)
            files[rel] = h.hexdigest()
    return files


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "--verify"
    mpath = os.path.join(ROOT, "manifest.json")
    files = collect_hashes()
    if mode == "--build":
        payload = {"algorithm": "sha256", "file_count": len(files), "files": files}
        write_json(mpath, payload)
        print(f"MANIFEST BUILT: {len(files)} files")
    elif mode == "--verify":
        mf = json.load(open(mpath, encoding="utf-8"))
        expected = mf["files"]
        if expected != files:
            missing = sorted(set(expected) - set(files))
            extra = sorted(set(files) - set(expected))
            changed = sorted(k for k in set(expected) & set(files) if expected[k] != files[k])
            sys.stderr.write(f"MANIFEST MISMATCH: missing={missing} extra={extra} changed={changed}\n")
            sys.exit(1)
        print(f"MANIFEST OK: {len(files)} files verified")
    else:
        sys.stderr.write("Usage: build_manifest.py --build|--verify\n")
        sys.exit(2)


if __name__ == "__main__":
    main()
