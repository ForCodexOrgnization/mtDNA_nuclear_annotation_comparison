# mtDNA–nuclear annotation comparison

Compare shared mitochondrial SNV annotations with native-scale CADD v1.7 GRCh38 annotations. This is a descriptive domain-shift analysis, not a test of pathogenicity prediction performance.

## Setup

```bash
conda env create -f environment.yml
conda activate cadd_compare
mkdir -p data results
```

Place or symlink the following files in `data/`:

- `whole_genome_SNVs_inclAnno.tsv.gz` and its `.tbi` (or `.csi`) index
- `mtDNA_snv_annotations.tsv`
- `mtDNA_snv_annotation_applicability.tsv`

CADD download: https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs_inclAnno.tsv.gz

## Run on Slurm

Submit from the repository root with the environment activated:

```bash
WINDOWS=100 sbatch slurm/compare_cadd_mtdna.slurm
sbatch slurm/compare_cadd_mtdna.slurm
```

Defaults: 2,000 random 1-kb autosomal windows, seed 42, 16 GB RAM, 12 hours. Override `WINDOWS`, `WINDOW_BP`, `SEED`, `CADD`, `MT`, `APP`, `BASE`, or `OUT` as needed. Results are written to `results/<job_id>/`.

## Analysis

Compare Grantham scores, amino-acid substitutions, protein/CDS positions, broad consequences, GC and CpG. Use unique SNVs for consequence summaries, unambiguous missense SNVs for protein comparisons, and unique genomic positions for GC/CpG. Nuclear transcript selection uses consequence priority and CCDS rather than CADD scores. GC/CpG use CADD's 151-bp context formula with circular mitochondrial windows. Relative positions are exploratory harmonizations; verify their definitions against annotation-generation code. cDNA positions and non-equivalent evolutionary scores are excluded from this first round.

Output includes QC, sampled regions, summary statistics, missingness, KS D, standardized mean differences, Wasserstein distances, categorical frequencies, ECDF plots and amino-acid substitution heatmaps. Window sampling introduces spatial dependence; interpret effect sizes descriptively. Actual nuclear results require running against the indexed CADD file on HPC.

## Data policy

Do not commit input datasets, generated results or unpublished figures. These are excluded by `.gitignore`.
