#!/usr/bin/env python3
"""
Generate a sample mapping file (like HVTN_GLAMM_import_sample_PE.txt) from a
folder of FASTQ files.

Output is tab-separated with Unix line endings:

    #SampleID  SequenceDate  Researcher  Sequencer  Region16S  Project

#SampleID is the FASTQ name with the Illumina suffix removed, e.g.
    GLM014_V2_S49_R1_001.fastq.gz      -> GLM014_V2
    D901FX8H-01_FF_S166_L001_R1_001.fastq.gz -> D901FX8H-01_FF
This matches how workflow/scripts/making_phyloseq.R joins the mapping file
(it strips everything from the first "_S" in the sample name).

Example:
    python workflow/scripts/make_mapping_file.py \
        /path/to/fastq \
        --date 2026.11.07 --researcher Jiawu --sequencer NextSeq2000 \
        --region V3V4 --project "HVTN Pilot" \
        -o HVTN_import_sample_PE.txt
"""

import argparse
import re
import sys
from pathlib import Path

# <sample>_S<num>[_L00<lane>]_R<1|2>_00<n>.fastq[.gz]  (also .fq / .fq.gz)
ILLUMINA_RE = re.compile(
    r"^(?P<sample>.+?)_S(?P<snum>\d+)(?:_L\d{3})?_(?P<read>R[12])_\d{3}\.f(?:ast)?q(?:\.gz)?$"
)
DEFAULT_EXCLUDE = ["Undetermined"]
HEADER = ["#SampleID", "SequenceDate", "Researcher", "Sequencer", "Region16S", "Project"]


def parse_args():
    p = argparse.ArgumentParser(
        description="Build a 16S mapping file from a folder of FASTQs.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("fastq_dir", type=Path, help="Folder containing the FASTQ files")
    p.add_argument("--date", required=True, help="Sequencing date, e.g. 2026.11.07")
    p.add_argument("--researcher", required=True, help="Researcher name")
    p.add_argument("--sequencer", required=True, help="Sequencer, e.g. NextSeq2000")
    p.add_argument("--region", required=True, help="16S region, e.g. V3V4")
    p.add_argument("--project", required=True, help="Project name applied to all samples")
    p.add_argument("-o", "--output", type=Path, help="Output file (default: print to stdout)")
    p.add_argument(
        "--exclude", nargs="*", default=DEFAULT_EXCLUDE,
        help="Skip FASTQs whose sample name contains any of these strings",
    )
    p.add_argument(
        "--single-end", action="store_true",
        help="Do not require an R2 file for each sample",
    )
    p.add_argument("--recursive", action="store_true", help="Also search subfolders")
    return p.parse_args()


def main():
    a = parse_args()
    if not a.fastq_dir.is_dir():
        sys.exit(f"ERROR: {a.fastq_dir} is not a folder")

    pattern = "**/*" if a.recursive else "*"
    samples = {}  # sample name -> {"reads": set, "snum": str}
    skipped = []
    for f in sorted(a.fastq_dir.glob(pattern)):
        if not f.is_file() or not re.search(r"\.f(ast)?q(\.gz)?$", f.name):
            continue
        m = ILLUMINA_RE.match(f.name)
        if not m:
            skipped.append(f.name)
            continue
        name = m.group("sample")
        if any(x in name for x in a.exclude):
            continue
        s = samples.setdefault(name, {"reads": set(), "snums": set()})
        s["reads"].add(m.group("read"))
        s["snums"].add(m.group("snum"))

    if skipped:
        print(f"WARNING: {len(skipped)} FASTQ name(s) not in Illumina format, skipped:",
              file=sys.stderr)
        for n in skipped[:10]:
            print(f"  {n}", file=sys.stderr)
    if not samples:
        sys.exit("ERROR: no samples found")

    problems = False
    for name, s in samples.items():
        if not a.single_end and s["reads"] != {"R1", "R2"}:
            print(f"WARNING: {name} has only {sorted(s['reads'])}", file=sys.stderr)
            problems = True
        if len(s["snums"]) > 1:
            print(f"ERROR: {name} appears with several S numbers {sorted(s['snums'])}; "
                  "sample names must be unique", file=sys.stderr)
            problems = True
        if "_S" in name:
            # making_phyloseq.R cuts at the first "_S", so this ID would not match
            print(f"WARNING: {name} contains '_S'; the pipeline will truncate it there "
                  "and it will not match the count table", file=sys.stderr)
            problems = True

    meta = [a.date, a.researcher, a.sequencer, a.region, a.project]
    lines = ["\t".join(HEADER)] + ["\t".join([n] + meta) for n in sorted(samples)]
    text = "\n".join(lines) + "\n"

    if a.output:
        a.output.write_text(text)  # always "\n" line endings
        print(f"Wrote {len(samples)} samples to {a.output}", file=sys.stderr)
    else:
        sys.stdout.write(text)
    if problems:
        print("Finished with warnings; check the messages above.", file=sys.stderr)


if __name__ == "__main__":
    main()
