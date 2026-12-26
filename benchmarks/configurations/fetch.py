#!/usr/bin/env python3
"""Download the public stellarator and tokamak configurations listed in
manifest.json into a local cache and check each file against its checksum.

The files keep their upstream licences and are not redistributed with MILCA:
the cache directory is ignored by git. docs/public-configurations.md lists the
sources.

Usage: fetch.py [--dest DIR] [--max-size BYTES] [--list] [CASE ...]
Without CASE every case is fetched. Files above --max-size (default 1 GB) are
fetched only when their case is named. DIR defaults to $MILCA_CONFIGURATIONS
or benchmarks/configurations/data next to this script.
"""
import argparse
import hashlib
import json
import os
import sys
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent


def digest(path, algorithm):
    h = hashlib.new(algorithm)
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def check(path, entry):
    algorithm = 'sha256' if 'sha256' in entry else 'md5'
    return path.is_file() and path.stat().st_size == entry['size'] and \
        digest(path, algorithm) == entry[algorithm]


def fetch(entry, dest, attempts=4):
    path = dest / entry['case'] / entry['url'].rsplit('/', 1)[1]
    if check(path, entry):
        return path, 'cached'
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + '.part')
    for attempt in range(attempts):
        try:
            # Zenodo serves the file behind a redirect, which urlopen follows.
            with urllib.request.urlopen(entry['url'], timeout=120) as r, open(part, 'wb') as f:
                while chunk := r.read(1 << 20):
                    f.write(chunk)
            part.replace(path)
            if check(path, entry):
                return path, 'fetched'
            path.unlink()
            raise OSError('checksum mismatch')
        except OSError as err:
            if attempt == attempts - 1:
                raise OSError(f"{entry['url']}: {err}") from err
            # A busy server refuses for some tens of seconds.
            time.sleep(10 * 2 ** attempt)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('cases', nargs='*')
    p.add_argument('--dest', type=Path,
                   default=Path(os.environ.get('MILCA_CONFIGURATIONS', HERE / 'data')))
    p.add_argument('--max-size', type=int, default=10**9)
    p.add_argument('--list', action='store_true')
    a = p.parse_args()
    manifest = json.load(open(HERE / 'manifest.json'))
    known = {e['case'] for e in manifest}
    unknown = set(a.cases) - known
    if unknown:
        sys.exit(f"unknown case(s) {sorted(unknown)}; known: {sorted(known)}")
    for e in manifest:
        named = e['case'] in a.cases
        if a.cases and not named:
            continue
        if a.list:
            print(f"{e['case']:18s} {e['size']/1e6:9.1f} MB  {e['licence']:9s} {e['content']}")
            continue
        if e['size'] > a.max_size and not named:
            print(f"skip   {e['case']}: {e['url']} ({e['size']/1e9:.1f} GB, name the case)")
            continue
        path, how = fetch(e, a.dest)
        print(f"{how:7s} {path}")


if __name__ == '__main__':
    main()
