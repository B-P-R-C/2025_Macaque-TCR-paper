#!/usr/bin/env python3
"""
alignment_visuals.py
=====================
Makes similarity visuals with an alignment
"""

import argparse
import subprocess, tempfile
from Bio import AlignIO, SeqIO
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from pathlib import Path
from Bio.Seq import Seq

# ---- Default plot settings (overridable via CLI, see main()) ----
DEFAULT_ALIGNED_BAM_DIR = "/path/to/aligned_bam"
DEFAULT_TECH_TAG = "pacbio"   # matches Extract_fasta.py's default outdir_tmpl "{id}_pacbio/{id}_exact"
DEFAULT_BIN_SIZE = 500        # bp per bin; average similarity is computed per bin

COLOR_HAPLINE = "#000000"
FIG_HEIGHT = 4

# Similarity track appearance
SIM_Y_CENTER = 1.5         # middle of the figure (between hap tracks)
SIM_HEIGHT   = 0.6         # thickness of similarity bar

# Hap track positions
HAP2_Y = 0.5
HAP1_Y = 2.5

# How to treat gaps in the similarity coloring:
# - True  => gaps contribute to "difference" (more like Geneious for indel-heavy regions)
# - False => gaps are ignored (difference reflects only substitutions)
COUNT_GAPS_AS_DIFF = True


# =============================================================================
# ---- Sequence orientation & alignment
# =============================================================================
def orient_seq_to_reference(ref_seq: str, query_seq: str) -> str:
    """Return query_seq in whichever orientation (forward or reverse-complement) best matches ref_seq."""
    rc = str(Seq(query_seq).reverse_complement())
    L = min(len(ref_seq), len(query_seq))

    fwd_score = sum(a == b for a, b in zip(ref_seq[:L], query_seq[:L]))
    rc_score  = sum(a == b for a, b in zip(ref_seq[:L], rc[:L]))

    return query_seq if fwd_score >= rc_score else rc


def load_single_fasta_sequence(fp: Path) -> str:
    """Read the first (only expected) record of a single-sequence FASTA file."""
    recs = list(SeqIO.parse(str(fp), "fasta"))
    if not recs:
        raise ValueError(f"No records found in {fp}")
    return str(recs[0].seq)


def run_mafft_if_needed(f1: Path, hap2_oriented_seq: str, out_aln: Path, sid: str, region: str):
    """Align hap1 (from file) + oriented hap2 (in memory) with MAFFT, unless out_aln already exists."""
    if Path(out_aln).exists():
        print(f"Skipping MAFFT; {out_aln} already exists")
        return

    with tempfile.NamedTemporaryFile(mode="w", suffix=".fa", delete=False) as tmp:
        # write hap1 from file
        for rec in SeqIO.parse(str(f1), "fasta"):
            SeqIO.write(rec, tmp, "fasta")

        # write hap2 oriented as a new record
        tmp.write(f">{sid}_hap2_{region}\n{hap2_oriented_seq}\n")

        tmp_name = tmp.name

    print(f"Running MAFFT -> {out_aln}")
    cmd = ["mafft", "--auto", "--thread", "2", tmp_name]
    with open(out_aln, "w") as fout:
        subprocess.run(cmd, stdout=fout, check=True)

    Path(tmp_name).unlink()


# =============================================================================
# ---- Binning & plotting
# =============================================================================
def summarize_bins_for_coloring(seq1, seq2, bin_size, count_gaps_as_diff=True):
    """
    For each bin along the alignment, compute:
      - mismatch_rate  (0..1) used for the similarity heat-bar color
      - hap1_gap_frac, hap2_gap_frac (used to draw gaps/breaks in each hap's line)
    """
    L = len(seq1)
    n_bins = int(np.ceil(L / bin_size))

    mismatch_rate = np.zeros(n_bins)
    hap1_gap_frac = np.zeros(n_bins)
    hap2_gap_frac = np.zeros(n_bins)

    for i in range(n_bins):
        start = i * bin_size
        end = min((i + 1) * bin_size, L)
        w1 = seq1[start:end]
        w2 = seq2[start:end]

        total = 0
        diff = 0
        g1 = g2 = 0

        for a, b in zip(w1, w2):
            if a == "-" and b == "-":
                continue  # both gaps: not informative either way

            total += 1

            if a == "-":
                g1 += 1
                if count_gaps_as_diff:
                    diff += 1
            elif b == "-":
                g2 += 1
                if count_gaps_as_diff:
                    diff += 1
            else:
                if a != b:
                    diff += 1

        if total > 0:
            mismatch_rate[i] = diff / total
            hap1_gap_frac[i] = g1 / total
            hap2_gap_frac[i] = g2 / total
        else:
            mismatch_rate[i] = np.nan  # nothing informative in this bin

    return mismatch_rate, hap1_gap_frac, hap2_gap_frac


def plot_alignment_box(aln_fasta, out_prefix, bin_size, cwd2, sid, region):
    """Render the two-haplotype-track + similarity-heat-bar figure and save it as svg/pdf/png."""
    aln = AlignIO.read(aln_fasta, "fasta")
    seq1 = str(aln[0].seq)
    seq2 = str(aln[1].seq)
    L = len(seq1)

    mismatch_rate, hap1_gap, hap2_gap = summarize_bins_for_coloring(
        seq1, seq2, bin_size, count_gaps_as_diff=COUNT_GAPS_AS_DIFF
    )

    n = len(mismatch_rate)
    x = np.arange(n) * bin_size

    fig_w = max(10, (L / 1e6) * 10)
    fig, ax = plt.subplots(figsize=(fig_w, FIG_HEIGHT))

    # --- Hap tracks (break when a bin is fully gap in that hap) ---
    for i in range(n):
        if hap1_gap[i] < 1:
            ax.hlines(HAP1_Y, x[i], min(x[i] + bin_size, L), color=COLOR_HAPLINE, linewidth=3)
        if hap2_gap[i] < 1:
            ax.hlines(HAP2_Y, x[i], min(x[i] + bin_size, L), color=COLOR_HAPLINE, linewidth=3)

    # --- Similarity heat bar ---
    # cmap = plt.get_cmap("RdYlGn_r")  # reversed so 0=green, 1=red - not colorblind friendly
    cmap = plt.cm.viridis  # 0 = darkblue, 0.5 = green, 1 = yellow
    # norm = Normalize(vmin=0.0, vmax=1.0)  # use this instead for a larger mismatch scale
    norm = Normalize(vmin=0.0, vmax=0.05, clip=True)

    y0 = SIM_Y_CENTER - SIM_HEIGHT / 2

    for i in range(n):
        if np.isnan(mismatch_rate[i]):
            continue
        w = min(bin_size, L - x[i])
        rect = Rectangle(
            (x[i], y0),
            w,
            SIM_HEIGHT,
            facecolor=cmap(norm(mismatch_rate[i])),
            edgecolor="none"
        )
        ax.add_patch(rect)

    # --- Axes / labels ---
    ax.set_xlim(0, L)
    ax.set_ylim(0, 3)
    ax.set_yticks([HAP2_Y, SIM_Y_CENTER, HAP1_Y])
    ax.set_yticklabels(["Hap2", "Similarity", "Hap1"])
    ax.set_xlabel("Position (bp)")
    ax.set_title(f"{sid} {region}")

    # --- Legend for hap lines + colorbar for mismatch scale ---
    hap_patch = Patch(facecolor=COLOR_HAPLINE, edgecolor="none", label="Haplotype present")
    ax.legend(handles=[hap_patch], loc="upper right", frameon=False)

    sm = ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])

    cbar = fig.colorbar(sm, ax=ax, pad=0.01, fraction=0.03)
    cbar.set_label(f"Mismatch proportion per {bin_size} bps")
    cbar.set_ticks([0, 0.01, 0.02, 0.03, 0.04, 0.05])

    out_svg = Path(cwd2) / f"{out_prefix}.svg"
    out_pdf = Path(cwd2) / f"{out_prefix}.pdf"
    fig.savefig(out_svg, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    fig.savefig(Path(cwd2) / f"{out_prefix}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


# =============================================================================
# ---- Driver: auto-discover every sample under aligned_bam_dir
# =============================================================================
def run_all(aligned_bam_dir: str, tech_tag: str, bin_size: int):
    cwd = Path(aligned_bam_dir)
    for f0 in cwd.glob(f"*_{tech_tag}"):
        cwda = cwd / f0
        for f in cwda.glob("*_exact"):  # see module docstring re: the "_exact" vs "_extract" typo
            cwd2 = cwda / f
            for f1 in cwd2.glob("*_hap1_*.fasta"):
                parts = f1.name.split("_hap1_")
                sid = parts[0]
                region = parts[1].replace(".fasta", "")
                f2 = cwd2 / f"{sid}_hap2_{region}.fasta"

                if not f2.exists():
                    print(f"Skipping {sid}_{region}: no hap2 found")
                    continue

                aln = cwd2 / f"{sid}_{region}_aligned.fasta"
                outp = f"{sid}_{region}_align"

                out_png = cwd2 / f"{outp}.png"
                out_pdf = cwd2 / f"{outp}.pdf"
                out_svg = cwd2 / f"{outp}.svg"

                # ---- FULL SKIP: everything already exists ----
                if aln.exists() and out_png.exists() and out_pdf.exists() and out_svg.exists():
                    print(f"[SKIP ALL] {sid}_{region} already aligned and plotted")
                    continue

                # ---- Alignment step ----
                if not aln.exists():
                    hap1_seq = load_single_fasta_sequence(f1)
                    hap2_seq = load_single_fasta_sequence(f2)
                    hap2_oriented = orient_seq_to_reference(hap1_seq, hap2_seq)

                    if hap2_oriented != hap2_seq:
                        print(f"[ORIENT] {sid} {region}: hap2 reverse-complemented")

                    run_mafft_if_needed(f1, hap2_oriented, aln, sid, region)
                else:
                    print(f"[SKIP MAFFT] alignment exists for {sid}_{region}")

                # ---- Plot step ----
                print(f"Plotting {outp}")
                plot_alignment_box(aln, outp, bin_size, cwd2, sid, region)

    print("Done.")


def main():
    ap = argparse.ArgumentParser(description="Hap1-vs-hap2 alignment + similarity plots for every sample/region found under aligned_bam_dir.")
    ap.add_argument("--aligned_bam_dir", default=DEFAULT_ALIGNED_BAM_DIR,
                    help="Base directory containing {id}_{tech_tag}/{id}_exact/ subfolders (default: %(default)s)")
    ap.add_argument("--tech_tag", default=DEFAULT_TECH_TAG,
                    help="Tech-tag suffix used in the {id}_{tech_tag} subfolder name (default: %(default)s)")
    ap.add_argument("--bin_size", type=int, default=DEFAULT_BIN_SIZE,
                    help="Bin size in bp for the similarity heat-bar (default: %(default)s)")
    args = ap.parse_args()

    run_all(args.aligned_bam_dir, args.tech_tag, args.bin_size)


if __name__ == "__main__":
    main()
