#!/usr/bin/env python3
"""
Extract_fasta.py
Extract fasta files from the TCR and IG regions (can do more regions if needed)
Region coordinates should be in the customIG.txt files
Usage
-----
    python Extract_fasta.py --id SAMPLE_ID [--excel annotations.xlsx]
    python Extract_fasta.py --ids SAMPLE_A SAMPLE_B
    python Extract_fasta.py --ids_csv SAMPLE_A,SAMPLE_B
    python Extract_fasta.py --auto_ids   # discover every id with both a ref FASTA and a coords file
"""

import argparse, re, shlex, subprocess
from pathlib import Path
import pandas as pd
from collections import defaultdict
import glob

# Only these regions are extracted / annotated, even if the customIG file
REGIONS_ORDER = ["TRA", "TRB", "TRG", "IGH", "IGK", "IGL"]


# =============================================================================
# ---- ID resolution: which samples to process, and how
# =============================================================================
def discover_ids(args):
    """
    Auto-discover sample ids by turning --ref_fasta_tmpl / --coords_tmpl into
    filesystem globs (replacing the literal "{id}" placeholder with "*"),
    then matching the discovered filenames back against the template to
    recover the id substring. Only ids that have BOTH a ref FASTA and a
    coords file are returned (set intersection).
    """
    def tmpl_to_glob(tmpl):
        return tmpl.replace("{id}", "*")

    coords_glob = tmpl_to_glob(args.coords_tmpl)
    ref_glob    = tmpl_to_glob(args.ref_fasta_tmpl)

    coords_files = set(glob.glob(coords_glob))
    ref_files    = set(glob.glob(ref_glob))

    def extract_id_from_path(path_str, tmpl):
        # Turn the template into a regex with a named capture group where
        # "{id}" was, so we can pull the id back out of a matched filename.
        rx = re.escape(tmpl).replace(re.escape("{id}"), r"(?P<id>[^/]+)")
        m = re.match(rx + r"$", path_str)
        return m.group("id") if m else None

    ids_coords = set(filter(None, (extract_id_from_path(p, args.coords_tmpl) for p in coords_files)))
    ids_ref    = set(filter(None, (extract_id_from_path(p, args.ref_fasta_tmpl) for p in ref_files)))

    return sorted(ids_coords & ids_ref)


def resolve_ids(args):
    """Merge every id-selection method the CLI supports (--id/--ids/--ids_csv/--auto_ids) into one deduplicated, ordered list."""
    ids = []
    if args.id:
        ids.append(args.id)
    if args.ids:
        ids.extend(args.ids)
    if args.ids_csv:
        ids.extend([x.strip() for x in args.ids_csv.split(",") if x.strip()])
    if args.auto_ids:
        ids.extend(discover_ids(args))

    seen = set()
    out = []
    for x in ids:
        if x not in seen:
            seen.add(x)
            out.append(x)

    if not out:
        raise SystemExit("No ids provided. Use --id, --ids, --ids_csv, or --auto_ids.")
    return out


# =============================================================================
# ---- Small helpers
# =============================================================================
def run(cmd, check=True):
    """Print then execute a shell command (used for the samtools faidx calls)."""
    print("[cmd] {}".format(cmd))
    subprocess.run(cmd, shell=True, check=check)


def parse_contig_and_hap(coord_contig):
    """
    Given a contig name from the customIG coordinates file, infer:
      hap      : "hap1" or "hap2" (required - raises if not found)
      chr_name : best-effort chromosome label, purely for logging (falls
                 back to "chrUNK" if nothing chr-like is present)
      contig   : the contig name itself, unchanged (this is what's passed
                 to `samtools faidx` verbatim, so it must match the FASTA
                 header exactly)
    """
    s = str(coord_contig).strip()

    # Accept "hap1"/"hap2" as a distinct token: at the very start of the
    # string, or preceded/followed by a separator (_, -, .), or at the end.
    m = re.search(r"(?:^|[_\-.])hap([12])(?:[_\-.]|$)", s, flags=re.IGNORECASE)
    if not m:
        # Fallback for contig names where "hap1"/"hap2" isn't followed by a
        # separator at all (e.g. "hap1contig007") - re.match anchors at the
        # start of the string only, so this stays narrow rather than
        # matching "hap1" anywhere in the middle of an unrelated name.
        m = re.match(r"hap([12])", s, flags=re.IGNORECASE)
    if not m:
        raise ValueError(f"Cannot infer hap from contig: {coord_contig}")
    hap = f"hap{m.group(1)}"

    m2 = re.search(r"chr[0-9A-Za-z]+", s)  # covers chrN, chrX/Y/M, and anything chr-prefixed
    chr_name = m2.group(0) if m2 else "chrUNK"
    return hap, chr_name, s


def infer_hap_from_sample(sample_str):
    """Best-effort haplotype guess from an Excel 'sample' column value (hap1/hap2, or pat/mat as a proxy)."""
    s = str(sample_str).lower()
    if "hap1" in s or "_hap1_" in s: return "hap1"
    if "hap2" in s or "_hap2_" in s: return "hap2"
    if re.search(r"(^|[_-])pat([_-]|$)", s): return "hap1"
    if re.search(r"(^|[_-])mat([_-]|$)", s): return "hap2"
    return None


def sample_matches_id(sample_str, id_):
    """
    True if `id_` appears in `sample_str` as a DISTINCT token - bounded by
    the start/end of the string or by a non-alphanumeric separator - not as
    a bare substring.

    This matters because sample ids can be prefixes/substrings of each
    other (e.g. id_="R120" must NOT match sample_str="R1205_hap1_TRA",
    even though "R120" literally occurs inside "R1205"). A naive
    `id_ in sample_str` check would wrongly match that case and attribute
    another sample's Excel annotation rows to this one.
    """
    s = str(sample_str).lower()
    i = id_.lower()
    return re.search(r"(^|[^a-zA-Z0-9])" + re.escape(i) + r"([^a-zA-Z0-9]|$)", s) is not None


def make_exact_fasta(ref_fasta, contig, start, end, out_fa, new_seqname):
    """
    Extract the exact reference window contig:start-end (1-based inclusive)
    with `samtools faidx`, then rewrite the FASTA header to `new_seqname`
    (samtools' own header would otherwise be "contig:start-end", which isn't
    a stable/readable identifier downstream).
    """
    tmp = out_fa.with_suffix(out_fa.suffix + ".tmp")
    region = "{}:{}-{}".format(contig, start, end)
    run("samtools faidx {} {} > {}".format(
        shlex.quote(str(ref_fasta)),
        shlex.quote(region),
        shlex.quote(str(tmp))
    ))
    with open(tmp, "r") as fi, open(out_fa, "w") as fo:
        first = True
        for line in fi:
            if first and line.startswith(">"):
                fo.write(">" + new_seqname + "\n")
                first = False
            else:
                fo.write(line)
    try:
        tmp.unlink()
    except FileNotFoundError:
        pass
    run("samtools faidx {}".format(shlex.quote(str(out_fa))))


def normalize_strand(val):
    """Map a variety of Excel strand spellings to a plain '+' / '-' (defaulting to '+' if unrecognized/blank)."""
    if pd.isna(val): return "+"
    s = str(val).strip().lower()
    if s in ["+", "plus", "pos", "forward", "f", "1", "sense"]: return "+"
    if s in ["-", "minus", "neg", "reverse", "r", "-1", "antisense"]: return "-"
    return "+"


# =============================================================================
# ---- Excel -> BED6 annotations
# =============================================================================
def build_annotations_bed(excel_paths, id_, windows, out_bed):
    """
    Convert V/D/J (or similar) segment calls from one or more Excel sheets
    into a BED6 file for one sample, positioned relative to the locus
    FASTAs we just extracted.

    `windows[(hap, region)] = (genomic_start, genomic_end)` is only used
    here to get each extracted FASTA's length (LN = end - start + 1), for
    clamping Excel coordinates that fall outside the extracted window -
    the genomic coordinates themselves are irrelevant to the BED output
    because Excel's Start/End are already LOCAL to the extracted FASTA.
    """
    if not excel_paths:
        print("[bed] No Excel provided; skipping BED.")
        return

    frames = []
    for p in excel_paths:
        pth = Path(p)
        if not pth.exists():
            print(f"[warn] Excel not found: {p}")
            continue
        frames.append(pd.read_excel(pth))

    if not frames:
        print("[warn] No Excel loaded; skipping BED.")
        return

    df = pd.concat(frames, ignore_index=True)
    df.columns = [str(c).strip().lower().replace(" ", "_") for c in df.columns]

    def pick(prefix):
        """Find the first column whose (normalized) name starts with `prefix`."""
        m = [c for c in df.columns if c.startswith(prefix)]
        return m[0] if m else None

    cols = {
        "sample": pick("sample"),
        "region": pick("region"),
        "segment": pick("segment"),
        "short_name": pick("short_name"),
        "start": pick("start_coord"),
        "end": pick("end_coord"),
        "strand": pick("strand"),
    }
    missing = [k for k, v in cols.items() if v is None]
    if missing:
        raise SystemExit(f"Missing columns in Excel: {missing}. Have: {list(df.columns)}")

    # Narrow down to: rows for this sample -> rows with a resolvable hap ->
    # rows whose (hap, region) actually has an extracted FASTA window.
    total = len(df)
    df1 = df[df[cols["sample"]].apply(lambda x: sample_matches_id(x, id_))].copy()
    c1 = len(df1)
    df1.loc[:, "hap"] = df1[cols["sample"]].apply(infer_hap_from_sample)
    df2 = df1[df1["hap"].isin(["hap1", "hap2"])].copy()
    c2 = len(df2)
    df2.loc[:, "region_u"] = df2[cols["region"]].astype(str).str.strip().str.upper()
    have_keys = set(windows.keys())
    df3 = df2[df2.apply(lambda r: (r["hap"], r["region_u"]) in have_keys, axis=1)].copy()
    c3 = len(df3)
    print("[bed] rows: total={} match-id={} hap-ok={} have-windows={}".format(total, c1, c2, c3))

    score_map = {"V": 800, "D": 600, "J": 400}  # BED score column, purely cosmetic (e.g. for browser shading)

    rows = []
    dropped_outside = 0
    seen = defaultdict(int)

    for _, r in df3.iterrows():
        hap    = r["hap"]
        region = r["region_u"]
        gstart, gend = windows[(hap, region)]
        LN = gend - gstart + 1  # length of the extracted FASTA for this (hap, region)

        try:
            s1 = int(r[cols["start"]])  # local 1-based inclusive
            e1 = int(r[cols["end"]])    # local 1-based inclusive
        except Exception:
            continue

        # Convert local 1-based inclusive -> BED 0-based half-open
        s = s1 - 1
        e = e1

        # Clamp to the extracted FASTA's bounds [0, LN]; drop anything
        # entirely outside it (e.g. leftover rows from a wider original
        # annotation window than what we ended up extracting).
        if e <= 0 or s >= LN:
            dropped_outside += 1
            continue
        if s < 0: s = 0
        if e < 0: e = 0
        if s > LN: s = LN
        if e > LN: e = LN

        base_name = str(r[cols["short_name"]]) if pd.notna(r[cols["short_name"]]) else f"{region}:{s}-{e}"
        chrom = "{}_{}_{}".format(id_, hap, region)

        # De-duplicate identical (chrom, name) pairs by suffixing "#2", "#3", ...
        seen[(chrom, base_name)] += 1
        name = f"{base_name}#{seen[(chrom, base_name)]}" if seen[(chrom, base_name)] > 1 else base_name

        seg = str(r[cols["segment"]]).strip().upper() if pd.notna(r[cols["segment"]]) else ""
        score = score_map.get(seg, 1000)
        strand = normalize_strand(r[cols["strand"]])

        rows.append((chrom, int(s), int(e), name, score, strand))

    if not rows:
        print(f"[warn] No annotations to write (dropped_outside={dropped_outside})")
        return

    def region_order_key(reg):
        try: return REGIONS_ORDER.index(reg)
        except ValueError: return 99

    rows.sort(key=lambda x: (region_order_key(x[0].split("_")[-1]), x[0], x[1]))

    with open(out_bed, "w") as f:
        for chrom, s, e, name, score, strand in rows:
            f.write(f"{chrom}\t{s}\t{e}\t{name}\t{score}\t{strand}\n")

    print("[ok] BED6 written: {} (records={}; dropped_outside={})".format(out_bed, len(rows), dropped_outside))


# =============================================================================
# ---- Per-sample driver
# =============================================================================
def process_one_id(sid, args):
    """
    For one sample id:
      1. read its customIG coordinates file, keeping only (hap, region)
         rows where region is in REGIONS_ORDER
      2. cut an exact FASTA per (hap, region) with samtools faidx
      3. optionally build a BED6 of Excel annotations against those windows
    """
    ref_fa = Path(args.ref_fasta_tmpl.format(id=sid))
    coords = Path(args.coords_tmpl.format(id=sid))
    outdir = Path(args.outdir_tmpl.format(id=sid))
    outdir.mkdir(parents=True, exist_ok=True)

    if not ref_fa.exists():  raise SystemExit(f"[{sid}] Reference FASTA not found: {ref_fa}")
    if not coords.exists():  raise SystemExit(f"[{sid}] Coordinates file not found: {coords}")

    if not Path(str(ref_fa) + ".fai").exists():
        run("samtools faidx {}".format(shlex.quote(str(ref_fa))))

    loci = []
    windows = {}  # (hap, region) -> (start, end) genomic, exact
    with open(coords) as f:
        for line in f:
            if not line.strip():
                continue
            toks = line.strip().split()
            if len(toks) < 6:
                continue

            id0, _, region, contig_field, start_str, end_str = toks[:6]
            if id0 != sid:
                continue

            region_u = region.upper()

            # Only keep regions we actually want extracted (REGIONS_ORDER).
            if region_u not in REGIONS_ORDER:
                continue

            hap, chr_name, contig = parse_contig_and_hap(contig_field)
            start = int(start_str)
            end   = int(end_str)

            loci.append((region_u, hap, contig, chr_name, start, end))
            windows[(hap, region_u)] = (start, end)

    if not loci:
        print(f"[warn] [{sid}] No loci found in {coords}; skipping.")
        return

    for region, hap, contig, chr_name, start, end in loci:
        region_tag = f"{sid}_{hap}_{region}"
        print("\n=== {} ({}, {}:{}-{}) ===".format(region_tag, chr_name, contig, start, end))
        out_fa = outdir / f"{region_tag}.fasta"
        make_exact_fasta(ref_fa, contig, start, end, out_fa, region_tag)

    out_bed = outdir / f"{sid}_annotations.bed"
    build_annotations_bed(args.excel or [], sid, windows, out_bed)

    print(f"\n[done] [{sid}] wrote outputs to {outdir}")


# =============================================================================
# ---- CLI
# =============================================================================
def main():
    ap = argparse.ArgumentParser(description="Per-locus FASTA (exact coords; no BAM) + optional BED6 (v1)")
    ap.add_argument("--id", help="Single sample id (legacy)")
    ap.add_argument("--ids", nargs="*", help="One or more sample ids (space-separated). Example: --ids Mmul01 Mmul02")
    ap.add_argument("--ids_csv", help="Comma-separated ids. Example: --ids_csv Mmul01,Mmul02")
    ap.add_argument("--auto_ids", action="store_true",
                     help="Auto-discover ids by scanning for input files (coords/ref) using the *_tmpl arguments.")

    ap.add_argument("--ref_fasta_tmpl", default="/mnt/cgranalyse/HPRC_v2/raw-reads/raw_reads/haps/{id}_haps.fasta")
    ap.add_argument("--coords_tmpl", default="/mnt/cgranalyse/HPRC_v2/raw-reads/customIG/{id}_pacbio.customIG.txt")
    ap.add_argument("--outdir_tmpl", default="/mnt/cgranalyse/HPRC_v2/raw-reads/aligned_bam/{id}_pacbio/{id}_exact")
    # I used to include the annotation_report_all.xlsx as well, however, not sure if it still works. 
    ap.add_argument("--excel", action="append", help="Excel annotation file, output of VDJ-Insights. This is not needed, made an annotation BED file.")

    args = ap.parse_args()

    ids = resolve_ids(args)
    print("[info] Processing ids:", " ".join(ids))

    failed = []
    for sid in ids:
        try:
            process_one_id(sid, args)
        except Exception as e:
            print(f"[error] [{sid}] {e}")
            failed.append(sid)

    if failed:
        raise SystemExit("Some ids failed: " + ", ".join(failed))


if __name__ == "__main__":
    main()
