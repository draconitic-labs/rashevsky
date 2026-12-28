#!/usr/bin/env python3
"""Downloads the reference data the validation scripts compare against, and checks its digests.

The CC0 BioModels inputs are bundled; other references are downloaded.
Each file keeps its own license, listed in docs/DATA.md.
Usage: fetch_data.py [--dir PATH]. The default folder is $RASHEVSKY_DATA, or `.data` in the repository.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
import shutil
import sys
import time
import urllib.error
import urllib.request
import zipfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "validation" / "data-manifest.json"


def digest(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def download(url: str) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "rashevsky-validation"})
    delays = iter((5, 30, 120))
    while True:
        try:
            with urllib.request.urlopen(request, timeout=600) as reply:
                return reply.read()
        except urllib.error.HTTPError as error:
            delay = next(delays, None)
            if error.code not in (502, 503, 504) or delay is None:
                raise
            error.close()
            print(f"HTTP {error.code}, retrying in {delay}s", flush=True)
            time.sleep(delay)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    default = os.environ.get("RASHEVSKY_DATA", str(ROOT / ".data"))
    parser.add_argument("--dir", default=default)
    args = parser.parse_args()
    folder = pathlib.Path(args.dir)
    folder.mkdir(parents=True, exist_ok=True)
    differing = []
    for item in json.loads(MANIFEST.read_text()):
        path = folder / item["file"]
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.exists():
            if item.get("bundled"):
                print(f"copying bundled {item['file']}", flush=True)
                shutil.copyfile(ROOT / item["bundled"], path)
            else:
                print(f"downloading {item['file']}", flush=True)
                path.write_bytes(download(item["url"]))
        found = digest(path)
        if found != item["sha256"]:
            # A changed upstream file changes the results, so it must not pass silently.
            print(f"DIGEST DIFFERS for {item['file']}: found {found}, pinned {item['sha256']}")
            differing.append(item["file"])
            continue
        else:
            print(f"ok {item['file']}")
        if item.get("unzip"):
            target = folder / item["unzip"]
            if not target.exists():
                with zipfile.ZipFile(path) as archive:
                    archive.extractall(target)
    if differing:
        sys.exit(f"{len(differing)} files differ from the pinned ones: {', '.join(differing)}")


if __name__ == "__main__":
    main()
