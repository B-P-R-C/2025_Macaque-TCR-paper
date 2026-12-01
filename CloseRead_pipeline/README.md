# CloseRead pipeline for IG and TCR assemblies

This Snakemake workflow evaluates immunoglobulin (IG) and T-cell receptor (TCR) loci in phased genome assemblies. It uses flanking genes to locate each locus, prepares the locus coordinates for CloseRead (https://github.com/applied-phylo-lab/CloseRead_ig-assembly-eval), and maps long reads to the merged haplotype assembly. CloseRead uses primary alignments to assess read coverage and identify potential assembly errors. The workflow also extracts the locus sequences and compares the two haplotypes with MAFFT.

## Run the workflow

Run the commands below from this directory. Install Snakemake and make sure Conda is available on your `PATH`. With `--use-conda`, Snakemake creates the rule environments from [`envs/minimap2.yaml`](envs/minimap2.yaml) and [`envs/closeread.yaml`](envs/closeread.yaml).

Edit the **USER SETTINGS** section of [`Snakefile_CloseRead`](Snakefile_CloseRead) before running it.

| Setting | What to provide |
| --- | --- |
| `IDS` | Sample IDs to process. |
| `HOME_DIR` | An absolute path to the workflow directory. |
| `BASER`, `HAP1_PATTERN`, `HAP2_PATTERN` | Paths to the two input assembly FASTAs per sample. The default filenames are `{id}_PB_hap1.fasta` and `{id}_PB_hap2.fasta`. |
| `BASIS`, `RAW_FASTQ_PATTERN`, `RAW_FASTQ_SUFFIX` | Paths to the raw read FASTQs. The default layout under `BASIS` is `{id}/{tech}/{id}_{tech}_5000.fastq.gz`. The workflow adds read-processing targets only for sample and platform pairs whose FASTQ exists. |
| `ALLOWED_TECHS` | Set to `{"pacbio"}` for the full workflow. The mapping rule accepts PacBio and Oxford Nanopore (ONT) reads, and the assembly-linking and CloseRead rules in this Snakefile are restricted to PacBio. |
| `FLANKING_SPECIES`, `FLANKING_YAML` | Species and flanking-gene panel. The defaults are `Macaca mulatta` and [`flanking_genes.yaml`](flanking_genes.yaml). See the [MOXD2 workaround](#moxd2-download-failure) if the reference sequence download fails. |
| `RUN_LOCUS_ANALYSIS` | Set to `False` to skip locus FASTA extraction and haplotype similarity plots. |

```bash
snakemake --cores 20 --use-conda -s Snakefile_CloseRead
```

To resume after an interrupted or failed Snakemake run, include `--rerun-incomplete`.

```bash
snakemake --cores 20 --use-conda --rerun-incomplete -s Snakefile_CloseRead
```

The coordinate table, `region_coordinates.tsv`, is written beside the scripts. Under `HOME_DIR`, the workflow writes assembled haplotype FASTAs to `haps/`, CloseRead coordinate files to `customIG/`, and read alignments to `aligned_bam/`. Mapping produces a full sorted BAM that can include secondary and supplementary alignments. For CloseRead, the workflow also makes a primary BAM by filtering out those alignments. CloseRead writes statistics to `errorStats/` and plots to `errorPlots/`. Check `closeread_logs/` if a completion marker in `closeread_done/` reports warnings.

## Run individual steps

The helper scripts can also be run directly. Use the dependencies in `envs/minimap2.yaml` for flanking-gene extraction and those in `envs/closeread.yaml` for locus FASTA extraction and similarity plots. `make_customIG_macaque.py` uses the Python standard library. The examples assume `haps/`, `customIG/`, and `aligned_bam/` are relative to the directory containing the scripts. Adjust the paths if your workflow outputs are under a different directory.

### Locate loci with flanking genes

[`Extracting_flanking-regions.py`](Extracting_flanking-regions.py) follows the VDJ-Insights approach. It maps the genes listed in `flanking_genes.yaml` to the assemblies and writes locus coordinates to `region_coordinates.tsv`. Edit the YAML to change which genes define each locus. Use a directory containing the phased assemblies you want to process.

```bash
python Extracting_flanking-regions.py \
  --assembly_dir haps/ \
  --species "Macaca mulatta" \
  --yaml flanking_genes.yaml \
  --threads 10 --verbose
```

The script skips haplotypes already represented in the output TSV and can reuse SAM files in `tmp/mapped_genes/`. If you change the assemblies or flanking-gene panel and want to recompute existing results, move the old TSV and affected cached SAM files aside before rerunning.

### Generate CloseRead coordinate files

[`make_customIG_macaque.py`](make_customIG_macaque.py) converts the coordinate table to three files per sample, with the suffixes `_pacbio.customIG.txt`, `_nanopore.customIG.txt`, and `_Combined.customIG.txt`. The PacBio CloseRead step uses the PacBio file, and the locus FASTA example below uses the combined file.

```bash
python make_customIG_macaque.py -o customIG/ region_coordinates.tsv
```

Add `--overwrite` to regenerate existing files after updating the TSV.

### Extract IG and TCR locus FASTAs

[`Extract_fasta.py`](Extract_fasta.py) uses the customIG coordinates and the merged assembly FASTA to extract one sequence per resolved locus and haplotype. `--auto_ids` selects samples with both a matching FASTA and a matching coordinate file. Use `--id SAMPLE_ID` to process one sample.

```bash
python Extract_fasta.py --auto_ids \
  --ref_fasta_tmpl 'haps/{id}_haps.fasta' \
  --coords_tmpl 'customIG/{id}_Combined.customIG.txt' \
  --outdir_tmpl 'aligned_bam/{id}_pacbio/{id}_exact'
```

### Plot haplotype sequence similarity

[`alignment_visuals.py`](alignment_visuals.py) uses the extracted FASTAs under `{id}_pacbio/{id}_exact/`. It aligns haplotype pairs with MAFFT and writes an aligned FASTA and similarity plots in PNG, PDF, and SVG format. Pass an absolute path to the output directory and set `--tech_tag` if you used a different suffix in the extraction step.

```bash
python alignment_visuals.py --aligned_bam_dir "$PWD/aligned_bam"
```

Review the MAFFT alignments before using the plots in a report or paper. If you adjust an alignment manually, save it at the existing `{id}_{region}_aligned.fasta` path and move at least one of the corresponding plot files aside. Rerunning the script will reuse the edited alignment and regenerate the plots.

## MOXD2 download failure

If NCBI Datasets fails to download `MOXD2` for `Macaca mulatta`, the flanking-region step can stop, which previously was available. A copy of the MOXD2 rhesus macaque reference FASTA is added in the MOXD-gene-Macaque folder, place it in `tmp/flanking_genes_Macaca_mulatta/` beside the scripts before rerunning Snakemake or the standalone extraction command. The script reuses a non-empty `MOXD2.fna` at that location. 

```bash
mkdir -p tmp/flanking_genes_Macaca_mulatta
cp /path/to/MOXD2.fna tmp/flanking_genes_Macaca_mulatta/MOXD2.fna
```

If you already have a combined flanking-gene FASTA for the configured panel, set `FLANKING_FASTA` in the Snakefile or pass `--flanking_fasta /path/to/all_genes.fna` to `Extracting_flanking-regions.py` to skip the download step.

Another option is to add a different flanking gene within the flanking_genes.yaml.
