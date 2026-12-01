#python Extracting_flanking-regions_new.py --assembly_dir raw_reads/haps/ --species "Homo sapiens" --yaml flanking_genes.yaml --threads 10 --verbose
#!/usr/bin/env python3
"""
Extracting_flanking-regions_new.py
===============================

Purpose
-------
For a set of genome assemblies (one or more per sample, phased or unphased),
locate a panel of user-defined "flanking genes" (read from a YAML config) on
the assembly contigs, and derive the coordinate span ("region") they bracket.
Results are written/appended to a single TSV:

    sample  region  contig  start  end

Pipeline overview
-----------------
1.  Read the YAML config and flatten it to {region_name: [left_gene, right_gene]}.
2.  Make sure a FASTA of the flanking genes exists (download via NCBI `datasets`
    CLI if not supplied), and combine all per-gene FASTAs into one file.
3.  Discover assemblies to process in --assembly_dir. Two supported layouts:
      a) Haplotype-resolved:
           - explicit  {id}_hap1.fasta / {id}_hap2.fasta
           - combined  {id}_haps.fasta  -> split into hap1/hap2 by contig-name
                       prefix ("hap1..." / "hap2...")
      b) Non-haplotype (single/unphased) assemblies:
           - any {id}.fasta that isn't part of the haplotype patterns above
             is processed as-is, one sample = one assembly.
4.  Map the flanking-gene FASTA onto each assembly with minimap2 (asm5 preset),
    in parallel (bounded by available cores/threads).
5.  Parse each SAM file, keep the LAST alignment per gene (query) as in the
    original tool's behaviour, and derive region coordinates:
      - if both flanking genes for a region hit the same contig -> span between
        them
      - if only one side is defined ('-' for the other) -> extend from that
        hit to the nearer contig end
6.  Merge new rows with anything already present in the TSV (samples already
    fully processed are skipped entirely) and rewrite the TSV once, sorted.
7.  Optionally clean up the per-sample SAM files.

Usage
-----
    python Extracting_flanking-regions.py \\
        --assembly_dir raw_reads/haps/ \\
        --species "Homo sapiens" \\
        --yaml flanking_genes.yaml \\
        --threads 10 --verbose

Works the same whether --assembly_dir contains haplotype-split assemblies,
combined _haps assemblies, plain unphased assemblies, or a mix of all three.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple, Set, Optional
import argparse
import re
import subprocess
import warnings

warnings.simplefilter("ignore", category=FutureWarning)

# ---------------------------------------------------------------------------
# Utility fallbacks: use the project's shared `util` module if it is
# importable, otherwise fall back to minimal local implementations so this
# script can still run standalone.
# ---------------------------------------------------------------------------
try:
    from util import make_dir, unzip_file, calculate_available_resources
except Exception:
    def make_dir(p):
        Path(p).mkdir(parents=True, exist_ok=True)

    def unzip_file(z, dest):
        import zipfile
        with zipfile.ZipFile(z, 'r') as zf:
            zf.extractall(dest)

    def calculate_available_resources(max_cores=4, threads=4, memory_per_process=12):
        """Conservatively cap the number of parallel workers by cores / threads-per-job."""
        try:
            cores = os.cpu_count() or 4
        except Exception:
            cores = 4
        per = max(1, threads)
        return max(1, min(max_cores, cores // per))
    import os  # only needed for the fallback above

# Bio.SeqIO is used to read/write FASTA records (gene sequences, contigs).
from Bio import SeqIO

# ---------------------------------------------------------------------------
# CIGAR / SAM helpers
# ---------------------------------------------------------------------------
_CIGAR_RE = re.compile(r'(\d+)([MDN])')


def parse_cigar_length(cigar: str) -> int:
    """Sum the reference-consuming CIGAR ops (M, D, N) to get alignment length on the contig."""
    return sum(int(n) for n, op in _CIGAR_RE.findall(cigar))


def parse_sam_hits_last_wins(sam_path: Path, allowed_prefix: Optional[str] = None):
    """
    Scan a SAM file once and keep only the LAST alignment record per QNAME
    (matches the original tool's behaviour when a gene aligns more than once).

    Returns
    -------
    hits : {qname -> (contig, start, end)}   1-based inclusive coordinates
    contig_lengths : {contig -> LN}          from @SQ header lines
    """
    hits: Dict[str, Tuple[str, int, int]] = {}
    contig_lengths: Dict[str, int] = {}
    with open(sam_path, 'r') as fh:
        for line in fh:
            if not line:
                continue
            if line[0] == '@':
                if line.startswith('@SQ'):
                    parts = line.rstrip('\n').split('\t')[1:]
                    d = dict(p.split(':', 1) for p in parts if ':' in p)
                    if 'SN' in d and 'LN' in d:
                        sn = d['SN']
                        if allowed_prefix is None or sn.startswith(allowed_prefix):
                            contig_lengths[sn] = int(d['LN'])
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 6:
                continue
            qname, flag, rname, pos, _mapq, cigar = cols[:6]
            flag = int(flag)
            if (flag & 0x4) or rname == '*' or cigar == '*':
                continue  # unmapped record
            if allowed_prefix is not None and not rname.startswith(allowed_prefix):
                continue
            s = int(pos)
            e = s + parse_cigar_length(cigar) - 1
            hits[qname] = (rname, s, e)  # later lines overwrite earlier ones -> "last wins"
    return hits, contig_lengths


def coords_for_region_like_original(
    hits: Dict[str, Tuple[str, int, int]],
    contig_len: Dict[str, int],
    left: str,
    right: str
) -> Optional[Tuple[str, int, int]]:
    """
    Turn a pair of flanking-gene hits into a region coordinate, following the
    original tool's rules:

      - both genes given (neither is '-') and both hit the SAME contig
            -> [start of the near-side gene, start of the far-side gene]
               i.e. the near-side (5') flanking gene's whole body is
               included (region starts at its own outer edge), but the
               far-side (3') flanking gene's body is EXCLUDED - the region
               only runs up to where that gene begins, not through to
               where it ends.
      - only one gene given ('-' on the other side)
            -> extend from that single hit to whichever contig end is closer
      - otherwise (missing hit / different contigs)
            -> None (region can't be resolved for this sample)
    """
    left = left or '-'
    right = right or '-'

    if left != '-' and right != '-':
        if left in hits and right in hits:
            c1, s1, e1 = hits[left]
            c2, s2, e2 = hits[right]
            if c1 == c2:
                # min(s1,s2) keeps the near-side gene's outer edge as the
                # region start (its whole body is inherently included).
                # max(s1,s2) - not max(e1,e2) - stops the region at the
                # far-side gene's own start, excluding its body.
                return (c1, min(s1, s2), max(s1, s2))
        return None

    if left != '-' and left in hits:
        c, s, e = hits[left]
        L = contig_len.get(c)
        if L:
            return (c, 1, e) if (s - 1) < (L - e) else (c, s, L)
        return (c, s, e)

    if right != '-' and right in hits:
        c, s, e = hits[right]
        L = contig_len.get(c)
        if L:
            return (c, 1, e) if (s - 1) < (L - e) else (c, s, L)
        return (c, s, e)

    return None


# ---------------------------------------------------------------------------
# TSV state (used for resumability: already-processed samples are skipped)
# ---------------------------------------------------------------------------
def read_existing_tsv(tsv_path: Path) -> Tuple[Set[str], Set[Tuple[str, str, str, int, int]]]:
    """
    Read a previously written output TSV (if any).

    Returns
    -------
    processed_samples : set of sample names that already have at least one row
    processed_rows    : set of (sample, region, contig, start, end) tuples
                         already present, used to avoid duplicate rows
    """
    processed_samples: Set[str] = set()
    processed_rows: Set[Tuple[str, str, str, int, int]] = set()
    if not tsv_path.is_file():
        return processed_samples, processed_rows

    with open(tsv_path) as fh:
        first = True
        for line in fh:
            if first:
                first = False  # skip header
                continue
            line = line.strip()
            if not line:
                continue
            s, r, c, st, en = line.split('\t')
            try:
                st_i, en_i = int(st), int(en)
            except ValueError:
                continue
            processed_samples.add(s)
            processed_rows.add((s, r, c, st_i, en_i))
    return processed_samples, processed_rows


# ---------------------------------------------------------------------------
# Flanking-gene FASTA preparation
# ---------------------------------------------------------------------------
def shutil_which(x):
    """Tiny shim so we don't need a top-level `import shutil` just for `which`."""
    try:
        from shutil import which
        return which(x)
    except Exception:
        return None


def shutil_rmtree(p: Path):
    """Tiny shim so we don't need a top-level `import shutil` just for `rmtree`."""
    try:
        import shutil
        shutil.rmtree(p, ignore_errors=True)
    except Exception:
        pass


def download_flanking_genes(gene: str, path: Path, species: str, verbose: bool) -> None:
    """
    Download a single flanking gene's sequence via the NCBI `datasets` CLI.

    Strategy (mirrors the original VDJ-Insights logic):
      1. Try `datasets download gene symbol {gene} --taxon "{species}" ...`
      2. If that fails after retries, retry once more WITHOUT --taxon.
      3. Unzip, pull out ncbi_dataset/data/gene.fna, save it as {gene}.fna,
         and clean up the zip / extracted folder / README.

    Skips the download entirely if {gene}.fna already exists and is non-empty.
    """
    import time

    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)

    output_zip = path / f"{gene}.zip"
    output_fna = path / f"{gene}.fna"

    if output_fna.is_file() and output_fna.stat().st_size > 0:
        if verbose:
            print(f"[flank] have {output_fna.name}")
        return

    if shutil_which("datasets") is None:
        raise RuntimeError(
            "NCBI datasets CLI was not found in PATH. "
            "Install it or provide --flanking_fasta."
        )

    max_retries = 10
    retry_delay = 5
    success = False

    for taxon in [f'--taxon "{species}"', ""]:
        command = f'datasets download gene symbol {gene} {taxon} --include gene --filename "{output_zip}"'

        for attempt in range(1, max_retries + 1):
            try:
                if verbose:
                    print(f"[flank] {gene}: attempt {attempt}/{max_retries} with taxon={taxon or 'NONE'}")

                subprocess.run(
                    command,
                    shell=True,
                    check=True,
                    stdout=None if verbose else subprocess.PIPE,
                    stderr=None if verbose else subprocess.PIPE,
                    text=True
                )

                if output_zip.is_file() and output_zip.stat().st_size > 0:
                    success = True
                    break

            except subprocess.CalledProcessError as e:
                if verbose:
                    print(f"[flank] datasets failed for {gene} on attempt {attempt}")
                    if e.stderr:
                        print(e.stderr)

                if output_zip.exists() and output_zip.stat().st_size == 0:
                    try:
                        output_zip.unlink()
                    except Exception:
                        pass

                if attempt < max_retries:
                    time.sleep(retry_delay)

        if success:
            break

    if not success:
        raise RuntimeError(
            f"Failed to download flanking gene {gene} with datasets CLI "
            f"(both with and without --taxon)."
        )

    unzip_file(output_zip, path)

    ncbi_fna_path = path / "ncbi_dataset" / "data" / "gene.fna"
    if not ncbi_fna_path.is_file():
        raise FileNotFoundError(f"Expected FASTA not found: {ncbi_fna_path}")

    if output_fna.exists():
        output_fna.unlink()
    ncbi_fna_path.rename(output_fna)

    if output_zip.exists():
        output_zip.unlink()

    readme_path = path / "README.md"
    if readme_path.exists():
        readme_path.unlink()

    shutil_rmtree(path / "ncbi_dataset")
    time.sleep(2)

    if verbose:
        print(f"[flank] downloaded {gene} -> {output_fna}")


def combine_genes(src_dir: Path, out_fna: Path, verbose: bool):
    """
    Concatenate every per-gene FASTA in `src_dir` into a single multi-FASTA
    (`out_fna`), one record per gene named after the source filename stem
    (e.g. AMPH.fna -> ">AMPH"). Multiple records within one gene's FASTA are
    joined into a single sequence.
    """
    out_fna.parent.mkdir(parents=True, exist_ok=True)

    input_files = []
    for ext in ("*.fna", "*.fa", "*.fasta"):
        for f in sorted(src_dir.glob(ext)):
            if f.resolve() == out_fna.resolve():
                continue
            input_files.append(f)

    if out_fna.exists():
        out_fna.unlink()

    written = 0
    with open(out_fna, "w") as out:
        for f in input_files:
            gene_name = f.stem  # e.g. AMPH from AMPH.fna

            recs = list(SeqIO.parse(str(f), "fasta"))
            if not recs:
                if verbose:
                    print(f"[flank-warn] no FASTA records in {f}")
                continue

            seq = "".join(str(rec.seq) for rec in recs).replace("\n", "").strip()
            if not seq:
                if verbose:
                    print(f"[flank-warn] empty sequence in {f}")
                continue

            out.write(f">{gene_name}\n{seq}\n")
            written += 1

    if verbose:
        print(f"[flank] combined -> {out_fna} from {written} genes")


# ---------------------------------------------------------------------------
# Assembly discovery & splitting
# ---------------------------------------------------------------------------
def split_assembly(assembly_file: Path, split_dir: Path, verbose: bool) -> List[Path]:
    """
    Split a combined "_haps" assembly into per-haplotype FASTAs, based on
    contig-name prefixes "hap1"/"hap2" (case-insensitive).

    Returns the list of paths actually written (0, 1, or 2 files).
    """
    split_dir.mkdir(parents=True, exist_ok=True)
    hap1_records, hap2_records = [], []
    for rec in SeqIO.parse(str(assembly_file), 'fasta'):
        rid = rec.id.lower()
        if rid.startswith('hap1'):
            hap1_records.append(rec)
        elif rid.startswith('hap2'):
            hap2_records.append(rec)

    out = []
    if hap1_records:
        p1 = split_dir / f"{assembly_file.stem}_hap1.fasta"
        with open(p1, 'w') as w:
            SeqIO.write(hap1_records, w, 'fasta')
        if verbose:
            print(f"[split] wrote {p1} ({len(hap1_records)} contigs)")
        out.append(p1)
    if hap2_records:
        p2 = split_dir / f"{assembly_file.stem}_hap2.fasta"
        with open(p2, 'w') as w:
            SeqIO.write(hap2_records, w, 'fasta')
        if verbose:
            print(f"[split] wrote {p2} ({len(hap2_records)} contigs)")
        out.append(p2)
    return out


# Only these exact extensions are treated as FASTA assemblies. Using exact
# suffixes (rather than a "*.fa*" wildcard) is deliberate: it keeps compressed
# files (e.g. "sample.fasta.gz") and samtools/bwa index files (e.g.
# "sample.fasta.fai") out of assembly discovery entirely.
_FASTA_EXTS = ("fasta", "fa", "fna")


def _glob_fasta(directory: Path, stem_pattern: str) -> List[Path]:
    """Glob for `{stem_pattern}.{ext}` across the allowed FASTA extensions only."""
    files: List[Path] = []
    for ext in _FASTA_EXTS:
        files.extend(directory.glob(f"{stem_pattern}.{ext}"))
    return files


def discover_assemblies(assembly_dir: Path, split_dir: Path, verbose: bool) -> List[Path]:
    """
    Discover every assembly FASTA to run through the pipeline. Three layouts
    are supported side by side, so a mixed directory (some samples phased,
    some not) works without any extra flags:

      1. Haplotype-resolved, explicit:
           {id}_hap1.fasta/.fa/.fna  and/or  {id}_hap2.fasta/.fa/.fna -> used as-is
      2. Haplotype-resolved, combined:
           {id}_haps.fasta/.fa/.fna                    -> split by contig-name
                                                            prefix into hap1/hap2
                                                            (skipped if an
                                                            explicit hap1/hap2
                                                            pair already covers
                                                            that sample id)
      3. Non-haplotype / unphased, single assembly per sample:
           {id}.fasta/.fa/.fna  (anything not matching 1 or 2) -> used as-is,
                                                            one sample = one file

    Only .fasta/.fa/.fna files are considered - compressed (.fasta.gz) and
    index (.fai) files are ignored.

    Returns the combined, de-duplicated list of FASTA paths ready to map.
    """
    # --- 1. explicit hap1/hap2 pairs ---
    hap1 = _glob_fasta(assembly_dir, "*_hap1")
    hap2 = _glob_fasta(assembly_dir, "*_hap2")
    used_bases = {p.stem[:-5] for p in hap1} | {p.stem[:-5] for p in hap2}  # strip "_hap1"/"_hap2"

    # --- 2. combined "_haps" files that still need splitting ---
    haps_to_split = [f for f in _glob_fasta(assembly_dir, "*_haps") if f.stem[:-5] not in used_bases]
    split_out: List[Path] = []
    for f in haps_to_split:
        split_out += split_assembly(f, split_dir, verbose)

    # Stems already accounted for by the haplotype handling above, so they
    # are excluded from the "single assembly" pass below.
    claimed_stems = {p.stem for p in hap1 + hap2} | {f.stem for f in haps_to_split}

    # --- 3. everything else: treated as a single, unphased assembly ---
    single_assemblies: List[Path] = []
    for f in _glob_fasta(assembly_dir, "*"):
        stem = f.stem
        if stem in claimed_stems:
            continue
        if stem.endswith("_hap1") or stem.endswith("_hap2") or stem.endswith("_haps"):
            continue  # already handled above (e.g. a duplicate extension variant)
        single_assemblies.append(f)

    all_assemblies = sorted(set(hap1 + hap2 + split_out + single_assemblies))

    if verbose:
        print(f"[discover] haplotype files: {len(hap1)} hap1, {len(hap2)} hap2, "
              f"{len(split_out)} from split; single (unphased) assemblies: {len(single_assemblies)}")
        if not all_assemblies:
            print(f"[discover] no assemblies found under {assembly_dir}")

    return all_assemblies


# ---------------------------------------------------------------------------
# Mapping
# ---------------------------------------------------------------------------
def map_flanking(flanking_fna: Path, assembly_fa: Path, sam_out: Path, threads: int, verbose: bool):
    """Align the combined flanking-gene FASTA onto one assembly with minimap2 (asm5 preset)."""
    sam_out.parent.mkdir(parents=True, exist_ok=True)
    if sam_out.exists() and sam_out.stat().st_size > 0:
        if verbose:
            print(f"[map] skip (exists): {sam_out.name}")
        return
    cmd = f"minimap2 -ax asm5 --secondary=no -t {threads} {assembly_fa} {flanking_fna} > {sam_out}"
    if verbose:
        print(f"[map] {cmd}")
    subprocess.run(cmd, shell=True, check=True)


# ---------------------------------------------------------------------------
# Per-sample region coordinates
# ---------------------------------------------------------------------------
def coords_for_sample(sam_path: Path, regions: Dict[str, List[str]]) -> List[Tuple[str, str, int, int]]:
    """Resolve every configured region against one sample's SAM file. Returns [(region, contig, start, end), ...]."""
    hits, contig_len = parse_sam_hits_last_wins(sam_path)
    rows = []
    for region, pair in regions.items():
        left, right = pair
        cse = coords_for_region_like_original(hits, contig_len, left, right)
        if cse is not None:
            c, s, e = cse
            rows.append((region, c, s, e))
    return rows


def normalize_sample_label(stem: str) -> str:
    """
    Normalize the sample label used in the output TSV so haplotype samples
    are labeled consistently, while non-haplotype (single-assembly) samples
    are left as-is:

        {id}_hap1                -> {id}_haps_hap1
        {id}_hap2                -> {id}_haps_hap2
        {id}_haps_hap1/2         -> unchanged (already normalized)
        {id}   (no hap suffix)   -> unchanged, e.g. "HG01109"
    """
    s = stem
    if s.endswith("_hap1"):
        base = s[:-5]
        return f"{base}_haps_hap1" if "_haps_" not in base else f"{base}_hap1"
    if s.endswith("_hap2"):
        base = s[:-5]
        return f"{base}_haps_hap2" if "_haps_" not in base else f"{base}_hap2"
    return s  # non-haplotype assembly: sample label == file stem


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------
def run_pipeline(
    yaml_path: Path,
    species: str,
    assembly_dir: Path,
    threads: int,
    verbose: bool,
    cleanup_sam: bool,
    flanking_fasta: Optional[Path],
    tsv_name: str
):
    # ---- 1. Load YAML config and flatten it to {region: [left_gene, right_gene]} ----
    import yaml

    cfg = yaml.safe_load(Path(yaml_path).read_text())
    sp_key = species.replace(" ", "_")
    sp_cfg = cfg.get(sp_key, {})
    flanking: Dict[str, List[str]] = {
        r: v for cat in sp_cfg.values() for r, v in cat.get("FLANKING_GENES", {}).items()
    }

    import tempfile

    base_dir = Path(__file__).resolve().parent
    tmp_root = base_dir / "tmp"
    tmp_root.mkdir(parents=True, exist_ok=True)
    fg_dir = tmp_root / f"flanking_genes_{sp_key}"
    mp_dir = tmp_root / "mapped_genes"
    sp_dir = tmp_root / "assembly_splits"

    print(f"[debug] script dir: {base_dir}")
    print(f"[debug] tmp root: {tmp_root}")

    for d in (tmp_root, fg_dir, mp_dir, sp_dir):
        d.mkdir(parents=True, exist_ok=True)

    tsv_path = base_dir / tsv_name
    processed_samples, processed_rows = read_existing_tsv(tsv_path)

    # ---- 2. Prepare the combined flanking-gene FASTA ----
    if flanking_fasta:
        combined_fna = Path(flanking_fasta)
        if verbose:
            print(f"[flank] using provided {combined_fna}")
    else:
        genes = [g for pair in flanking.values() for g in pair if g != '-']
        for g in sorted(set(genes)):
            download_flanking_genes(g, fg_dir, species, verbose)
        combined_fna = fg_dir / "all_genes.fna"
        combine_genes(fg_dir, combined_fna, verbose)

    # ---- 3. Discover assemblies (haplotype-resolved and/or non-haplotype) ----
    assemblies = discover_assemblies(Path(assembly_dir), sp_dir, verbose)

    # ---- 4. Build work list, skipping samples already fully present in the TSV ----
    work: List[Tuple[Path, Path, str]] = []  # (assembly_fa, sam_out, sample_label)
    for fa in assemblies:
        raw_stem = fa.stem                                # e.g. HG01109_hap1, HG01109_haps_hap1, HG01109
        sample_label = normalize_sample_label(raw_stem)   # {id}_haps_hap1/2 for phased, {id} for unphased

        if sample_label in processed_samples:
            if verbose:
                print(f"[skip-tsv] {sample_label} already present in TSV")
            continue

        # SAM filename is based on the original FASTA stem so existing SAMs are reused across runs.
        sam_out = mp_dir / (raw_stem + ".sam")
        work.append((fa, sam_out, sample_label))

    # ---- 5. Map flanking genes onto each assembly (parallelized) ----
    max_workers = calculate_available_resources(max_cores=threads, threads=threads, memory_per_process=12)
    if verbose:
        print(f"Running with max workers: {max_workers}")

    if work:
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            futs = {
                ex.submit(map_flanking, combined_fna, fa, sam, threads, verbose): (fa, sam)
                for fa, sam, _ in work
            }
            for f in as_completed(futs):
                try:
                    f.result()
                except Exception as e:
                    fa, sam = futs[f]
                    print(f"[map-error] {fa.name} -> {e}")
    else:
        if verbose:
            print("[map] nothing to map (all samples already in TSV or no assemblies found)")

    # ---- 6. Derive region coordinates for newly-processed samples only ----
    new_rows: Set[Tuple[str, str, str, int, int]] = set()
    for fa, sam, sample in work:
        if not sam.exists() or sam.stat().st_size == 0:
            if verbose:
                print(f"[warn] missing SAM for {sample}, skipping")
            continue
        rows = coords_for_sample(sam, flanking)
        for region, contig, start, end in rows:
            tup = (sample, region, contig, int(start), int(end))
            if tup not in processed_rows:
                new_rows.add(tup)

    # ---- 7. Merge with existing rows and rewrite the TSV once (race-free) ----
    all_rows = set(processed_rows) | new_rows
    with open(tsv_path, "w") as out:
        out.write("sample\tregion\tcontig\tstart\tend\n")
        for s, r, c, st, en in sorted(all_rows):
            out.write(f"{s}\t{r}\t{c}\t{st}\t{en}\n")

    if verbose:
        print(f"[done] wrote {tsv_path.resolve()} ({len(all_rows)} rows; +{len(new_rows)} new)")

    # ---- 8. Optional cleanup of per-sample SAM files ----
    if cleanup_sam:
        for _fa, sam, _sample in work:
            try:
                sam.unlink()
                if verbose:
                    print(f"[cleanup] removed {sam}")
            except Exception as e:
                print(f"[warn] could not remove {sam}: {e}")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(
        description=(
            "Extract flanking-region coordinates into a TSV. Supports haplotype-"
            "resolved assemblies ({id}_hap1/_hap2.fasta or {id}_haps.fasta) and "
            "plain, non-haplotype assemblies ({id}.fasta) in the same run."
        )
    )
    p.add_argument("--yaml", required=True, help="flanking_genes.yaml")
    p.add_argument("--species", required=True, help='e.g. "Homo sapiens"')
    p.add_argument(
        "--assembly_dir", required=True,
        help=(
            "Folder containing assemblies. Accepts any mix of "
            "{id}_haps.fasta, {id}_hap1.fasta/{id}_hap2.fasta, and plain "
            "{id}.fasta (non-haplotype) files."
        )
    )
    p.add_argument("--threads", type=int, default=4, help="Threads per minimap2 job")
    p.add_argument("--verbose", action="store_true")
    p.add_argument("--cleanup-sam", action="store_true", help="Delete SAMs after TSV written")
    p.add_argument("--flanking_fasta", default=None, help="Optional path to prebuilt all_genes.fna (skip downloads)")
    p.add_argument("--tsv_name", default="region_coordinates.tsv")
    args = p.parse_args()

    run_pipeline(
        yaml_path=Path(args.yaml),
        species=args.species,
        assembly_dir=Path(args.assembly_dir),
        threads=args.threads,
        verbose=args.verbose,
        cleanup_sam=args.cleanup_sam,
        flanking_fasta=Path(args.flanking_fasta) if args.flanking_fasta else None,
        tsv_name=args.tsv_name
    )


if __name__ == "__main__":
    main()
