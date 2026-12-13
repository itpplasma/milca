#!/usr/bin/env python3
"""Copy members of a remote ZIP archive without downloading the archive.

Usage: zip_member.py URL MEMBER OUTPUT [MEMBER OUTPUT ...]

The server must answer HTTP range requests (Zenodo does). Only the central
directory and the requested members are transferred. Standard library only;
the caller checks the SHA-256 of each output.
"""
import io
import shutil
import sys
import time
import urllib.error
import urllib.request
import zipfile

BLOCK = 1 << 20


def get(url, first, last):
    """Bytes first..last of url, retried on transient server errors."""
    req = urllib.request.Request(url, headers={"Range": f"bytes={first}-{last}",
                                               "User-Agent": "milca-fetch"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                if r.status != 206:
                    raise OSError(f"{url}: no range support (HTTP {r.status})")
                return r.read(), r.headers["Content-Range"]
        except urllib.error.HTTPError as e:
            if e.code < 500 or attempt == 3:
                raise
            time.sleep(5 * (attempt + 1))


class RangeFile(io.RawIOBase):
    """Read-only seekable view of a URL through HTTP range requests."""

    def __init__(self, url):
        self.url = url
        self.pos = 0
        self.size = int(get(url, 0, 0)[1].rsplit("/", 1)[1])
        self.cache_start, self.cache = 0, b""

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = [off, self.pos + off, self.size + off][whence]
        return self.pos

    def readinto(self, b):
        n = min(len(b), self.size - self.pos)
        if n <= 0:
            return 0
        lo, hi = self.cache_start, self.cache_start + len(self.cache)
        if not (lo <= self.pos and self.pos + n <= hi):
            end = min(self.size, self.pos + max(n, BLOCK)) - 1
            self.cache = get(self.url, self.pos, end)[0]
            self.cache_start = self.pos
        off = self.pos - self.cache_start
        b[:n] = self.cache[off:off + n]
        self.pos += n
        return n


def main(argv):
    if len(argv) < 4 or len(argv) % 2:
        sys.exit(__doc__)
    with zipfile.ZipFile(io.BufferedReader(RangeFile(argv[1]), BLOCK)) as z:
        for member, out in zip(argv[2::2], argv[3::2]):
            with z.open(member) as src, open(out, "wb") as dst:
                shutil.copyfileobj(src, dst)


if __name__ == "__main__":
    main(sys.argv)
