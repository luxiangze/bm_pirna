# `pre_pirna_workflow`: Bombyx mori piRNA Precursor (Cluster) Prediction & Cross-Omics Quantification Pipeline

Nextflow DSL2 + Slurm pipeline for **Stage 0–4** piRNA precursor cluster discovery and dual-omics integration on the SilkBase *Bombyx mori* assembly (`Bomo_genome_assembly.fa`):

- **Stage 0–2A (`main.nf`)**: SilkBase Bowtie1 index + RepeatMasker TE classification enrichment, 12 WT replicates + `WT_all_pooled` / `WT_E_pooled` / `WT_M_pooled` / `WT_eqdepth_pooled` (`seed=42`, 6M reads/WT), Bowtie1 (`-v 1 -a --best --strata -m 1000`), exact O(H) NumPy reallocation (`reallocate_eland3.py`, matching `reallocate.pl` v1.1), `proTRAC_2.4.3.pl` (`24–31 nt`, `-pdens 0.01`, `-1Tor10A 0.75`, `-1Tand10A 0.5`), and WT QC reporting.
- **Stage 2B (`main.nf`)**: Individual proTRAC prediction across all 190 KO smRNA-seq samples (`--save_weighted_maps true --compress_weighted_maps true --run_wt_report false`), retaining `pigz`-compressed `*.weighted.eland3.map.gz` for exact Stage 4 quantification.
- **Stage 3 (`scripts/build_master_clusters.py`)**: Synthesizes the unified Master Reference (`Tier1_WT_consensus` = `WT_all_pooled (n_wt_support>=2)` + `WT_eqdepth_pooled (n_wt_support>=2)` + `wt_rep_only_candidate (>=3/12 WTs)`, plus `Tier2_KO_specific` strict-QC de-repressed clusters), splits 100% of bidirectional clusters (`split_start <= split_end`) into `_armL`/`_armR`, and exports dual-view `master_pirna_clusters.stranded.gtf` (smRNA-seq) and `master_pirna_clusters.unstranded.gtf` (RNA-seq `-s 0`).
- **Stage 4 (`quant_main.nf`)**: Quantifies mature piRNA clusters across all 202 `*.weighted.eland3.map.gz` files (Unique, Fractional, Reallocated counts; genome-mapped & non-piRNA-anchored RPM; per-cluster 1U%/10A%) and precursor transcripts across all 202 unstranded SilkBase RNA-seq STAR BAMs (`featureCounts -p --countReadPairs -s 0`, Unique & `-M --fraction`), then classifies KO genes into transcriptional vs processing/transport quadrants (`scripts/integrate_precursor_mature.py`).

## Quick Start

### 1. Build 202-Sample Paired Manifest & Samplesheets
```bash
pixi run python workflow/pre_pirna_workflow/scripts/build_sample_manifest.py \
  --ko-samplesheet-out workflow/pre_pirna_workflow_ko_20261201/samplesheet_ko190.csv \
  --gate-samplesheet-out workflow/pre_pirna_workflow_ko_20261201/samplesheet_ko_gate.csv
```

### 2. Stage 2B — 190 KO proTRAC Run (Slurm)
```bash
cd workflow/pre_pirna_workflow_ko_20261201
nextflow run ../pre_pirna_workflow/main.nf \
  -c slurm_ko.config \
  --input samplesheet_ko190.csv \
  --save_weighted_maps true \
  --compress_weighted_maps true \
  --run_wt_report false \
  -with-trace ko190.trace.tsv \
  -resume
```

### 3. Stage 3 — Master Reference Construction
```bash
pixi run python workflow/pre_pirna_workflow/scripts/build_master_clusters.py \
  --manifest data/processed/pre_pirna_wt_20261201/sample_manifest_202.tsv \
  --protrac-dirs workflow/pre_pirna_workflow_20261201/results/protrac workflow/pre_pirna_workflow_ko_20261201/results/protrac \
  --mapping-stats-dirs workflow/pre_pirna_workflow_20261201/results/mapping_stats workflow/pre_pirna_workflow_ko_20261201/results/mapping_stats \
  --gene-gtf /share/home/gyk/reference/bm_silkbase/Bomo_gene_models.gtf \
  --repeatmasker-out data/interim/pre_pirna_20261201/Bomo_genome_assembly.fa.classified.out \
  --out-data-dir data/processed/pre_pirna_master_20261201 \
  --out-fig-dir reports/figures/pre_pirna_master_20261201
```

### 4. Stage 4 — 202-Sample Dual-Omics Quantification & 4-Quadrant Integration (Slurm)
```bash
mkdir -p workflow/pre_pirna_quant_20261201 && cd workflow/pre_pirna_quant_20261201
nextflow run ../pre_pirna_workflow/quant_main.nf \
  -c ../pre_pirna_workflow/slurm_quant.config \
  -with-trace stage4_quant.trace.tsv \
  -resume
```
