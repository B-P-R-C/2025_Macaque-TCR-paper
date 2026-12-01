# 2025_Macaque-TCR-paper
Scripts and analyses used for TCR macaque paper

1. CloseRead_pipeline:
   This pipeline uses WGS assemblies and maps raw ONT/PacBio reads to these assemblies.
   Next, it identifies the IG or TCR region based on flanking genes.
   For CloseRead (https://github.com/applied-phylo-lab/CloseRead_ig-assembly-eval) analyses the script generates files needed to run the analyses, and runs CloseRead for PacBio reads.
   More elaborate explanation is available in the designated README.
2. Calculate coverage for genomic regions is available at: https://github.com/SusanOtt/Region_coverage_graphs
3. VDJ-Insights available at: https://github.com/BPRC-Bioinfo/VDJ-Insights
4. Annotation-refinement available at: https://github.com/B-P-R-C/annotation_refinement
5. Gene segment confirmation by raw reads, available at: https://github.com/B-P-R-C/gene_confirmation_via_raw_reads
6. Figure_scripts - The scripts use VDJ-Insights formatted tables as input.
   Phylogenetic-tree-script and CDR1 and CDR2 identification using ANARCII (https://github.com/oxpig/ANARCII)

# Citation
If you use this data, please cite:
Ott et al, 2026

