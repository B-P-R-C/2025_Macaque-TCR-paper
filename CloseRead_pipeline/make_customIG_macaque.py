#make directory in CloseRead base folder: mkdir customIG
#run: python make_customIG_macaque.py -o customIG/ region_coordinates.tsv
#!/usr/bin/env python3
"""
make_customIG_macaque.py
This script makes customIG files which can be used as input for CloseRead.

Read a TSV with columns:
    sample  region  contig  start  end
Where `sample` looks like: <ID>_haps_hap1 or <ID>_haps_hap2.

For each unique <ID>, write THREE files to --outdir (default: customIG):
1) <ID>.customIG.txt
   - First column: <ID>
2) <ID>_pacbio.customIG.txt
   - First column: <ID>_pacbio
3) <ID>_nanopore.customIG.txt
   - First column: <ID>_nanopore

Each line format:
<first_col> <primary|alternate> <region> <contig> <start> <end>

Haplotype mapping:
hap1 -> primary
hap2 -> alternate

Usage:
    python tsv_to_customIG_multi.py input.tsv --outdir customIG
Options:
    --overwrite  overwrite existing per-ID files instead of skipping
"""

import argparse
import csv
import os
import sys
from collections import OrderedDict

HAP_MAP = {"hap1": "primary", "hap2": "alternate"}
PLATFORMS = ["pacbio", "nanopore"]

def parse_sample(sample_value: str):
    """
    Parse 'sample' like <ID>_haps_hap1 or <ID>_haps_hap2.
    Returns (id_str, hap_label) where hap_label in {'primary','alternate'}.
    """
    s = (sample_value or "").strip()
    if "_haps_" not in s:
        raise ValueError(f"Sample value '{s}' does not contain '_haps_'")
    id_part, hap_part = s.rsplit("_haps_", 1)
    hap_part = hap_part.strip()
    if hap_part not in HAP_MAP:
        raise ValueError(f"Unsupported hap '{hap_part}' in '{s}' (expected hap1 or hap2)")
    return id_part, HAP_MAP[hap_part]

def ensure_required_columns(fieldnames):
    required = ["sample", "region", "contig", "start", "end"]
    missing = [c for c in required if c not in fieldnames]
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(missing)}")

def convert(in_path: str, outdir: str, quiet: bool = False, overwrite: bool = False):
    # Collect rows per ID while preserving input order
    per_id_records = OrderedDict()  # id_str -> list of (hap_label, region, contig, start, end)

    with open(in_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError("Input TSV appears empty or malformed (no header row found).")
        ensure_required_columns(reader.fieldnames)

        for idx, row in enumerate(reader, start=2):  # header is line 1
            try:
                sample = row["sample"].strip()
                region = row["region"].strip()
                contig = row["contig"].strip()
                start = str(int(row["start"]))  # validate numeric
                end = str(int(row["end"]))      # validate numeric

                id_str, hap_label = parse_sample(sample)

                per_id_records.setdefault(id_str, []).append(
                    (hap_label, region, contig, start, end)
                )
            except Exception as e:
                raise ValueError(f"Error on input line {idx}: {e}") from e

    os.makedirs(outdir, exist_ok=True)

    for id_str, records in per_id_records.items():
        # 1) Legacy/base file: <ID>.customIG.txt
        base_path = os.path.join(outdir, f"{id_str}_Combined.customIG.txt")
        _write_lines(
            out_path=base_path,
            records=records,
            first_col=id_str,
            overwrite=overwrite,
            quiet=quiet
        )

        # 2) Platform-specific files
        for platform in PLATFORMS:
            first_col = f"{id_str}_{platform}"
            plat_path = os.path.join(outdir, f"{first_col}.customIG.txt")
            _write_lines(
                out_path=plat_path,
                records=records,
                first_col=first_col,
                overwrite=overwrite,
                quiet=quiet
            )

def _write_lines(out_path: str, records, first_col: str, overwrite: bool, quiet: bool):
    if os.path.exists(out_path) and not overwrite:
        if not quiet:
            print(f"Skipped existing {out_path} (use --overwrite to replace).")
        return

    lines = []
    for hap_label, region, contig, start, end in records:
        lines.append(f"{first_col} {hap_label} {region} {contig} {start} {end}")

    with open(out_path, "w", encoding="utf-8", newline="\n") as out_f:
        out_f.write("\n".join(lines) + "\n")
    if not quiet:
        print(f"Wrote {len(lines)} line(s) to {out_path}")

def main():
    parser = argparse.ArgumentParser(description="Convert TSV to per-ID customIG files (base + platform-specific).")
    parser.add_argument("tsv", help="Path to input TSV (with header).")
    parser.add_argument("-o", "--outdir", default="customIG", help="Output directory (default: customIG)")
    parser.add_argument("-q", "--quiet", action="store_true", help="Suppress summary output")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite existing per-ID files")
    args = parser.parse_args()

    if not os.path.exists(args.tsv):
        print(f"ERROR: Input file not found: {args.tsv}", file=sys.stderr)
        sys.exit(1)

    try:
        convert(args.tsv, args.outdir, quiet=args.quiet, overwrite=args.overwrite)
    except Exception as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(2)

if __name__ == "__main__":
    main()