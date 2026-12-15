#!/usr/bin/env python3

"""
Split the one-pass sequence dump into one JSON-lines file per expert database.

Reads `<dbid,dbid,...>\t<json>` lines (files/ftp-export/sequences/database-specific.sql)
from stdin and appends each JSON line to `<out_dir>/<dbid>.json` for every dbid
listed. Input order is kept within each file. Only dbids that occur get a file;
names are attached to the dbids afterwards.
"""

import sys
from pathlib import Path


def split(lines, out_dir):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    files = {}
    # The same dbid lists repeat across millions of rows, so resolve each once.
    routes = {}
    for line in lines:
        dbids, sep, json = line.partition("\t")
        if not sep:
            raise SystemExit(f"Expected '<dbids>\\t<json>', got: {line[:200]!r}")
        outs = routes.get(dbids)
        if outs is None:
            outs = routes[dbids] = []
            for dbid in dbids.split(","):
                if not dbid.isdigit():
                    raise SystemExit(f"Bad dbid {dbid!r} in: {line[:200]!r}")
                if dbid not in files:
                    path = out_dir / f"{dbid}.json"
                    files[dbid] = open(path, "w", encoding="utf-8", newline="")
                outs.append(files[dbid])
        for out in outs:
            out.write(json)

    for out in files.values():
        out.close()


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: split-by-database.py OUT_DIR < dump")
    # newline="": lines pass through byte for byte.
    stdin = open(sys.stdin.fileno(), encoding="utf-8", newline="", closefd=False)
    split(stdin, sys.argv[1])


if __name__ == "__main__":
    main()
