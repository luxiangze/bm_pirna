# TEcount Workflow

English | [简体中文](README.zh-CN.md)

Use STAR to align paired-end silkworm mRNA sequencing reads, then use TEcount to count reads assigned to genes and transposable elements. Remote FASTQ files (`s3://...` or `rc` alias paths) are pulled on demand per sample inside `STAR_ALIGN` and deleted immediately once alignment finishes, avoiding multi-hundred-gigabyte pre-staging in `work/stage-*`. Existing BAM files can skip STAR, and a single samplesheet can mix BAM and FASTQ entries. The workflow does not run fastp, build the STAR index, or run edgeR.

## Run the workflow

Run from the repository root (or any run directory; `--outdir` and `workDir` default to `./results` and `./work` relative to the launch directory). By default, only TEcount runs in Apptainer, using `sifs/tetranscripts.sif`. Pass `--tecount_image` to use a different local image. Nextflow must be on the host's `PATH`. FASTQ input also requires `STAR` and `zcat` (plus `rc` for remote FASTQs); merging requires `csvtk`; converting HiTE annotations requires `python3`. If a compatible `TEcount` is installed on the host, use `-profile native` to run without an image.

### SilkBase + RustFS example

```bash
nextflow run workflow/TEcount_workflow \
  --samplesheet workflow/TEcount_workflow_20261127/samplesheet_s3.csv \
  --star_index workflow/RNA-seq_workflow_silkbase/results/genome/index/star \
  --gene_gtf workflow/RNA-seq_workflow_silkbase/results/genome/Bomo_gene_models.filtered.gtf \
  --te_gtf data/external/bm_silkbase_te_tetranscripts.gtf \
  --outdir /path/to/results \
  --workdir /path/to/work \
  --merge -resume
```

To check an existing BAM alone without `--merge` or a STAR index:

```bash
mkdir -p work/tecount_workflow
printf 'sample,fastq_1,fastq_2,bam\nRNPS1,,,%s/work/trasposon_analysis/STAR/RNPS1/Aligned.out.bam\n' "$PWD" \
  > work/tecount_workflow/rnps1.samples.csv
nextflow run workflow/TEcount_workflow \
  --samplesheet work/tecount_workflow/rnps1.samples.csv \
  --outdir work/tecount_workflow/rnps1_check \
  --workdir work/tecount_workflow/rnps1_work -resume
```

### Samplesheet and reference rules

- Paths in the samplesheet are resolved relative to the directory containing the samplesheet unless they are absolute paths, `s3://...` URIs, or `rc` alias paths (`rustfs/...`, `rustfs0/...`).
- Each row must specify either `bam` or both `fastq_1` and `fastq_2` (paired-end gzip-compressed FASTQ files). `nf-core/rnaseq`-style FASTQ-only samplesheets (e.g. `sample,fastq_1,fastq_2,strandedness`, without a `bam` column) are accepted directly, and extra columns such as `strandedness` are ignored.
- BAM records for the same read must be adjacent, as in the `Aligned.out.bam` produced by this workflow. Do not pass a coordinate-sorted BAM directly.
- Reference files default to `reference/` under the repository root. Override them with `--star_index`, `--gene_gtf`, or `--te_gtf`. `--te_gff` converts a HiTE GFF with `scripts/transposon_analysis/hite_to_tetranscripts_gtf.py` and takes precedence over `--te_gtf`. Relative reference paths passed on the command line are resolved from the launch directory. `--tecount_image` must remain a local `.sif` file.

## On-demand remote FASTQ pull & cleanup (RustFS / S3)

- `STAR_ALIGN` passes FASTQ inputs as path/URI strings instead of Nextflow `path` stage inputs, so Nextflow does not pre-download all samples into `work/stage-*`.
- By default `--star_max_forks 1` pulls and aligns **one sample at a time** (and `--tecount_max_forks 2` runs `TE_COUNT` concurrently on finished BAMs). Increase `--star_max_forks` if you want parallel sample pulls/alignments, or override `withName: 'STAR_ALIGN' { maxForks = ... }` in a custom config.
- `s3://<bucket>/<key>` entries in `fastq_1`/`fastq_2` are translated to `<rc_alias>/<bucket>/<key>` (default `--rc_alias rustfs`); direct `<alias>/<bucket>/<key>` paths matching `--rc_aliases` (default `rustfs,rustfs0`) are used as-is.
- `STAR_ALIGN` downloads remote FASTQs via `rc --no-progress -q get` (with `--download_retries`, default `3`) into a task-local `_raw_fastq/` scratch directory, aligns with STAR, and immediately removes `_raw_fastq/` (with a shell `EXIT` trap guaranteeing cleanup even if STAR fails or is cancelled). Local FASTQs are read in place and never modified or deleted.
- Pass `--check_remote` to verify all remote FASTQ objects exist via `rc stat` before launching tasks (works with `-preview` too).
- Note: if a samplesheet itself or `bam`/`star_index`/`gene_gtf`/`te_gtf`/`outdir` uses `s3://`, Nextflow still uses `nf-amazon` (configured in `~/.nextflow/config` or `-c s3.config`) for those paths.

## Output, work directory, and storage layout

- `--outdir`: results directory (default `${launchDir}/results`). Contains:
  - `STAR/<sample>/Aligned.out.bam` and `STAR/<sample>/Log*.out`: unsorted STAR BAM (multimap limit `100`, `--star_cpus` default `14`) and alignment logs.
  - `TEcount/<sample>.cntTable` and `TEcount/<sample>.log`: per-sample gene/TE counts (`--mode multi`) and logs.
  - `TEcount/merged_TEcount.tsv` (when `--merge` is set): inner join by `gene/TE` in samplesheet order (for a single sample, renames the count column to the sample name).
- `--workdir` (or Nextflow `-w` / `-work-dir`): Nextflow task cache directory (default `${launchDir}/work`).
- `--publish_dir_mode`: defaults to `link` (hardlink), so `Aligned.out.bam` shares a single inode between `work` and `results` with **zero duplicate disk usage** while remaining intact if you delete `--workdir` after completion. Hardlinking requires `--workdir` and `--outdir` to be on the same local filesystem; pass `--publish_dir_mode copy` if they span different filesystems or if `--outdir` is remote `s3://`.

To verify RNPS1, compare the new and historical counts by `gene/TE`. The second header field in the raw TEcount table differs because the staged BAM has a different name. Reruns replace published files produced with the same names but do not remove files that the new run does not produce. Use a new `--outdir` if the sample set or output options change, and do not share an output directory across concurrent runs.
