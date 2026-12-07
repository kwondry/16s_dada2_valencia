#!/usr/bin/env python3
"""
Scan FastQC results (*_fastqc.zip) for N-base problems.

For every FastQC zip it reads the "Per base N content" module and reports:
  - FastQC's own pass/warn/fail flag for that module
  - the highest N % and where it occurs
  - every position whose N % is above --threshold
  - the same, restricted to the region DADA2 actually keeps (--keep-r1 / --keep-r2),
    because Ns outside that region are trimmed away and do no harm

Example (HVTN, truncLen [280, 225]; spacer+primer up to ~27 bp):
    python fastqc_n_check.py /path/to/fastqc_dir \
        --threshold 5 --keep-r1 28-307 --keep-r2 28-252 -o hvtn_N_check.tsv

Positions are raw read positions (= sequencing cycles), as FastQC reports them.
"""

import argparse
import re
import sys
import zipfile
from pathlib import Path


def parse_range(s):
    if not s:
        return None
    a, b = s.split("-")
    return int(a), int(b)


def read_n_content(zpath):
    """Return (status, [(start, end, pct), ...]) from a FastQC zip."""
    with zipfile.ZipFile(zpath) as z:
        name = next(n for n in z.namelist() if n.endswith("fastqc_data.txt"))
        lines = z.read(name).decode().splitlines()
    status, rows, inside = None, [], False
    for ln in lines:
        if ln.startswith(">>Per base N content"):
            status = ln.split("\t")[1]
            inside = True
            continue
        if inside:
            if ln.startswith(">>END_MODULE"):
                break
            if ln.startswith("#"):
                continue
            pos, pct = ln.split("\t")[:2]
            # without --nogroup FastQC groups positions, e.g. "10-14"
            a, _, b = pos.partition("-")
            rows.append((int(a), int(b or a), float(pct)))
    return status, rows


def fmt(rows):
    return ",".join(
        (f"{a}" if a == b else f"{a}-{b}") + f"({p:.0f}%)" for a, b, p in rows
    )


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("fastqc_dir", type=Path, help="Folder with *_fastqc.zip (searched recursively)")
    p.add_argument("--threshold", type=float, default=5.0,
                   help="Report positions with N %% above this (default 5)")
    p.add_argument("--keep-r1", help="Raw R1 positions DADA2 keeps, e.g. 28-307")
    p.add_argument("--keep-r2", help="Raw R2 positions DADA2 keeps, e.g. 28-252")
    p.add_argument("-o", "--output", type=Path, help="Output TSV (default: stdout)")
    a = p.parse_args()

    keep = {"R1": parse_range(a.keep_r1), "R2": parse_range(a.keep_r2)}
    zips = sorted(a.fastqc_dir.rglob("*_fastqc.zip"))
    if not zips:
        sys.exit(f"No *_fastqc.zip found under {a.fastqc_dir}")

    header = ["file", "sample", "read", "fastqc_status", "max_N_pct", "max_N_pos",
              "n_pos_above_threshold", "pos_above_threshold",
              "max_N_pct_in_kept_region", "pos_above_threshold_in_kept_region", "flag"]
    out = [header]
    for z in zips:
        base = z.name[: -len("_fastqc.zip")]
        m = re.search(r"_(R[12])(?:_\d{3})?$", base)
        read = m.group(1) if m else "NA"
        sample = base[: m.start()] if m else base
        try:
            status, rows = read_n_content(z)
        except Exception as e:  # corrupt / incomplete zip
            out.append([z.name, sample, read, "ERROR", "", "", "", str(e), "", "", "CHECK"])
            continue
        if not rows:
            out.append([z.name, sample, read, status or "NA", "0", "", "0", "", "", "", "OK"])
            continue
        mx = max(rows, key=lambda r: r[2])
        above = [r for r in rows if r[2] > a.threshold]
        rng = keep.get(read)
        if rng:
            in_keep = [r for r in rows if r[1] >= rng[0] and r[0] <= rng[1]]
            kmax = max((r[2] for r in in_keep), default=0.0)
            kabove = [r for r in in_keep if r[2] > a.threshold]
            flag = "BAD" if kabove else "OK"
            kmax_s, kabove_s = f"{kmax:.1f}", fmt(kabove)
        else:
            kmax_s, kabove_s = "", ""
            flag = "BAD" if above else "OK"
        out.append([z.name, sample, read, status, f"{mx[2]:.1f}",
                    f"{mx[0]}" if mx[0] == mx[1] else f"{mx[0]}-{mx[1]}",
                    str(len(above)), fmt(above), kmax_s, kabove_s, flag])

    text = "\n".join("\t".join(r) for r in out) + "\n"
    if a.output:
        a.output.write_text(text)
    else:
        sys.stdout.write(text)

    rows = out[1:]
    bad = [r for r in rows if r[-1] != "OK"]
    samples_bad = sorted({r[1] for r in bad})
    print(f"{len(rows)} FastQC files, {len(bad)} flagged "
          f"({len(samples_bad)} samples); threshold {a.threshold}%"
          + (f", kept region R1 {a.keep_r1} R2 {a.keep_r2}" if a.keep_r1 or a.keep_r2 else ""),
          file=sys.stderr)
    if a.output:
        print(f"Wrote {a.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
