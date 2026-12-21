#!/usr/bin/env python3
"""Check that emitted MassQL queries reproduce SpectraToQueries hit counts.

Usage:
    python massql_parity.py LIBRARY.mgf REPORT.tsv [--out OUT.tsv]

REPORT.tsv must be a full report (`report = "full"`) produced from LIBRARY.mgf
(all spectra MS2 with a class label, in file order). Each `massql` query is run
with the upstream `massql` engine on a copy of the library whose spectra are
renumbered `SCANS=1..N`, and the number of matched spectra is compared with
`tp + fp`. Disjunctive queries joined with " ||| " are unioned.

Requires `pip install massql`.
"""

import argparse
import contextlib
import csv
import os
import sys
import tempfile


def renumber_mgf(src, dst):
    """Copy an MGF, replacing any SCANS field with the 1-based record index."""
    n = 0
    with open(src) as fin, open(dst, "w") as fout:
        for line in fin:
            s = line.strip()
            if s.upper().startswith("SCANS="):
                continue
            fout.write(line)
            if s.upper() == "BEGIN IONS":
                n += 1
                fout.write(f"SCANS={n}\n")
    return n


def run_query(engine, query, mgf):
    scans = set()
    for q in query.split(" ||| "):
        q = q.strip()
        if not q:
            continue
        df = engine.process_query(q, mgf)
        if len(df) > 0:
            scans.update(int(s) for s in df["scan"])
    return scans


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mgf")
    ap.add_argument("report")
    ap.add_argument("--out", default=None)
    args = ap.parse_args(argv)

    from massql import msql_engine

    with tempfile.TemporaryDirectory() as tmp:
        mgf = os.path.join(tmp, "library.mgf")
        renumber_mgf(args.mgf, mgf)
        with open(args.report, newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        if rows and "tp" not in rows[0]:
            sys.exit("REPORT.tsv must be a full report with `tp` and `fp`.")
        out = []
        n_bad = 0
        for r in rows:
            bg_fp = int(r["bg_fp"]) if r.get("bg_fp") not in (None, "") else 0
            expected = int(r["tp"]) + int(r["fp"]) - bg_fp
            got = len(run_query(msql_engine, r["massql"], mgf))
            ok = got == expected
            n_bad += not ok
            out.append((r["skeleton"], expected, got, "OK" if ok else "MISMATCH"))
    cm = open(args.out, "w", newline="") if args.out else contextlib.nullcontext(sys.stdout)
    with cm as out_fh:
        w = csv.writer(out_fh, delimiter="\t")
        w.writerow(["skeleton", "expected_hits", "massql_hits", "status"])
        w.writerows(out)
    print(f"{len(out) - n_bad}/{len(out)} queries reproduce internal hit counts.",
          file=sys.stderr)
    return 1 if n_bad else 0


if __name__ == "__main__":
    sys.exit(main())
