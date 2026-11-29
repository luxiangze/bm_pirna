# smRNA piRNA Workflow

English | [简体中文](README.zh-CN.md)

A Nextflow DSL2 pipeline converted from `notebooks/bm_pirna_smrna-seq.ipynb` for silkworm small RNA-seq piRNA and transposon analysis. It executes per-sample QC, structural RNA exclusion, transposon-derived piRNA selection, piRNA sequence statistics, fractional-count transposon RPM quantification, cohort fold-change calculation, and optional R visualizations.

Remote FASTQ files (`s3://...` or `rc` alias paths such as `rustfs/...`) are pulled on demand per sample inside `SMRNA_QC` and deleted immediately after QC finishes, avoiding large pre-downloads in `work/stage-*`.

## Pipeline Stages

1. **Reference Bowtie1 Indexes (`BOWTIE_BUILD_*`, optional)**: Reuses prebuilt Bowtie1 indexes when `--structure_rna_index` / `--transposon_index` are provided; otherwise builds indexes from `--structure_rna_fasta` and `--transposon_fasta`.
2. **Quality Control (`SMRNA_QC`, `QC_SUMMARY`)**: Runs FastQC (optional), `cutadapt` quality/adapter trimming and length filtering (`18–37 nt` by default), optional secondary `seqkit seq` length filtering (`23–35 nt` by default), `cutadapt_summary.tsv`, and MultiQC.
3. **Structural RNA Exclusion (`FILTER_STRUCTURAL_RNA`, `MERGE_STRUCTURAL_RNA_COUNTS`)**: Removes reads aligning to tRNA/snRNA/snoRNA/rRNA/lncRNA (`bowtie -v 1 --best --un`) and builds `structure_rna_filtered/filtered_read_counts.tsv` (used as library normalization sizes).
4. **Transposon Selection (`FILTER_TRANSPOSON`, `MERGE_TRANSPOSON_FILTER_COUNTS`)**: Retains reads aligning to transposons (`bowtie -v 3 --best --al` by default, matching `notebooks/bm_pirna_smrna-seq.ipynb`; override with `--transposon_filter_mismatches 0` for strict exact matches).
5. **piRNA Statistics (`PIRNA_STATS_SAMPLE`, `MERGE_PIRNA_STATS`)**: Computes per-sample and cohort length distribution, 1U / 10A nucleotide bias, overall nucleotide composition, and collapsed `>rank-count` FASTA files.
6. **Transposon RPM & Fold Change (`TRANSPOSON_RPM_SAMPLE`, `AGGREGATE_TRANSPOSON_RPM`)**: Aligns collapsed FASTAs with `bowtie -v 1 -a --best --strata`, splits multi-mappers fractionally, normalizes by structural-RNA-filtered `filtered_reads` (RPM), aggregates top-level/sub-class TE RPM matrices (when `--te_class` is set), and computes group-averaged fold changes (when `--sample_map` is set).
7. **R Visualizations (`PLOT_LENGTH_DISTRIBUTION`, `PLOT_NT_DISTRIBUTION`, `PLOT_TE_RPM`)**: Invoked automatically when `--sample_map` is provided and `--skip_plots` is false.

## Quick Start

### 1. Local FASTQs + Prebuilt Bowtie1 Indexes + Plots

```bash
nextflow run workflow/smrna_pirna_workflow \
  --samplesheet /path/to/samplesheet.csv \
  --structure_rna_index data/interim/bowtie_index/bm_structure_rna_index \
  --transposon_index data/interim/bowtie_index/bm_transposon_index \
  --sample_map data/external/sample_map.csv \
  --outdir data/processed/my_smrna_run \
  --workdir work/my_smrna_run \
  -resume
```

### 2. On-Demand RustFS / S3 FASTQs on Slurm

```bash
nextflow run workflow/smrna_pirna_workflow \
  -profile slurm \
  --samplesheet /path/to/samplesheet_s3.csv \
  --structure_rna_index data/interim/bowtie_index/bm_structure_rna_index \
  --transposon_index data/interim/bowtie_index/bm_transposon_index \
  --sample_map data/external/sample_map.csv \
  --outdir /path/to/results \
  --workdir /path/to/work \
  --check_remote \
  -resume
```

### 3. Switching to NCBI TE Reference (`TE_ncbi.fa`)

Reproduces the secondary NCBI transposon analysis section from the notebook:

```bash
nextflow run workflow/smrna_pirna_workflow \
  --samplesheet /path/to/samplesheet.csv \
  --structure_rna_index data/interim/bowtie_index/bm_structure_rna_index \
  --transposon_fasta data/external/TE_ncbi.fa \
  --te_class '' \
  --outdir data/processed/my_smrna_ncbi_te \
  -resume
```

## Samplesheet & Adapter Resolution

- Required columns: `sample` and `fastq` (also accepts `fastq_1` for compatibility). Local paths are resolved relative to the samplesheet directory; `s3://<bucket>/<key>` and `rc` alias paths (`rustfs/...`, `rustfs0/...`) are pulled on demand via `rc`.
- Optional per-row columns: `adapter` and `rm_adapter` (`true`/`false`).
- Adapter resolution order per sample:
  1. Row-level `adapter` / `rm_adapter` in the samplesheet (if either is non-empty).
  2. Matching `sample` row in `--adapter_file` (defaults to `data/external/sample_adapter.csv`; pass `--adapter_file ''` to disable).
  3. `--default_adapter` (if set, enables trimming with that adapter).
  4. Otherwise runs length filtering without adapter trimming (logs a warning).

## Output Layout (`--outdir`)

- `qc/` (when `--save_qc_fastq` is true): `<sample>.fq.gz` and `<length_filter>_length_filtered/<sample>.fq.gz`
- `qc_reports/`: `fastqc/`, `cutadapt/` (`*.cutadapt.json`, `cutadapt_summary.tsv`), `multiqc/multiqc_report.html`
- `bowtie_index/` (when indexes are built from FASTA): `<prefix>.*.ebwt*`
- `structure_rna_filtered/`: `<sample>.fq.gz`, `filtered_read_counts.tsv`
- `transposon_filtered/`: `<sample>.transposon.fq.gz`, `filtered_read_counts.tsv`
- `pirna_stats/`: `summary_stats.tsv`, `length_distribution.tsv`, `first_nt_distribution.tsv`, `tenth_nt_distribution.tsv`, `nt_composition.tsv`, `collapsed/<sample>.fa`
- `transposon_rpm/`: `transposon_rpm_matrix.tsv`, `transposon_count_matrix.tsv`, `te_top_class_rpm_matrix.tsv`, `te_sub_class_rpm_matrix.tsv` (with `--te_class`), `transposon_fold_change.tsv` & `fc_*_vs_*.tsv` (with `--sample_map`)
- `plots/` (with `--sample_map` and `--skip_plots false`): length RPM tables and PNG/PDF figures

## Key Parameters & Profiles

- Profiles: `standard` (local executor + repo `.pixi` tools), `slurm` (Slurm `compute` partition + repo `.pixi` tools), `system` (use tools on host `PATH` instead of `.pixi`).
- `--workdir` (or `-w`): Nextflow task cache directory (default `${launchDir}/work`).
- `--publish_dir_mode`: default `link` (hardlink, zero duplicate disk usage on the same filesystem); pass `copy` when `workdir` and `outdir` are on different filesystems.
- `--qc_max_forks` (default `2`), `--bowtie_max_forks` (default `4`), `--rpm_max_forks` (default `4`), `--qc_cpus` / `--bowtie_cpus` / `--rpm_cpus` (default `8`).
- `--check_remote`: verify all remote FASTQ objects via `rc stat` before launching tasks (also runs under `-preview`).
