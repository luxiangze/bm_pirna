# TEcount Workflow

English | [简体中文](README.zh-CN.md)

Use STAR to align paired-end silkworm mRNA sequencing reads, then use TEcount to count reads assigned to genes and transposable elements. Existing BAM files can skip STAR. A single samplesheet can mix both input types. The workflow does not run fastp, build the STAR index, or run edgeR.

## Run the workflow

Run from the repository root. By default, only TEcount runs in Apptainer, using `sifs/tetranscripts.sif`. Pass `--tecount_image` to use a different local image. Nextflow must be on the host's `PATH`. FASTQ input also requires `STAR` and `zcat`; merging requires `csvtk`; converting HiTE annotations requires `python3`. If a compatible `TEcount` is installed on the host, use `-profile native` to run without an image.

```bash
nextflow run workflow/TEcount_workflow \
  --samplesheet workflow/TEcount_workflow/samplesheet.example.csv \
  --merge -resume
```

The example samplesheet uses an existing BAM for RNPS1 and cleaned FASTQ files for the control. To check RNPS1 alone, run the following from the repository root. Neither `--merge` nor a STAR index is needed.

```bash
mkdir -p work/tecount_workflow
printf 'sample,fastq_1,fastq_2,bam\nRNPS1,,,%s/work/trasposon_analysis/STAR/RNPS1/Aligned.out.bam\n' "$PWD" \
  > work/tecount_workflow/rnps1.samples.csv
nextflow run workflow/TEcount_workflow \
  --samplesheet work/tecount_workflow/rnps1.samples.csv \
  --outdir work/tecount_workflow/rnps1_check -resume
```

Paths in the samplesheet are relative to the directory (or remote prefix) containing the samplesheet, unless they are absolute paths or remote URIs (`s3://...`, etc.). If you move the example samplesheet, adjust the paths accordingly. Each row must specify either `bam` or both `fastq_1` and `fastq_2` (paired-end gzip-compressed FASTQ files). An `nf-core/rnaseq`-style FASTQ-only samplesheet (e.g. `sample,fastq_1,fastq_2,strandedness`, without a `bam` column) is also accepted directly, and any extra columns such as `strandedness` are ignored. BAM records for the same read must be adjacent, as in the `Aligned.out.bam` produced by this workflow. Do not pass a coordinate-sorted BAM directly.

Reference files default to the repository's `reference/` directory. Override them with `--star_index`, `--gene_gtf`, or `--te_gtf`. If `reference/STARIndex` is a broken symlink, pass `--star_index /path/to/star_index` to point to a working index. `--te_gff` converts a HiTE GFF with the repository's existing script and takes precedence over `--te_gtf`. Relative reference paths passed on the command line are resolved from the launch directory. Both input samplesheet entries (`fastq_1`, `fastq_2`, `bam`), `--samplesheet`, `--star_index`, `--gene_gtf`, `--te_gtf`, `--te_gff`, and `--outdir` accept `s3://` (and other Nextflow-supported remote URIs); `--tecount_image` must remain a local `.sif` file.

## S3 / Object Storage (e.g. RustFS, MinIO)

Just like `nf-core/rnaseq`, Nextflow automatically loads the `nf-amazon` plugin and stages `s3://` inputs into `-work-dir` when S3 URIs are used. Configure credentials and your S3-compatible endpoint in `~/.nextflow/config` or pass a custom config file via `-c s3.config` (never commit real secrets to the repository):

```groovy
aws {
    accessKey = '<YOUR_ACCESS_KEY>'
    secretKey = '<YOUR_SECRET_KEY>'
    region    = 'us-east-1'
    client {
        endpoint        = 'http://10.25.0.1:9000'
        pathStyleAccess = true
    }
}
```

Example with an `nf-core/rnaseq`-style S3 samplesheet:

```csv
sample,fastq_1,fastq_2,strandedness
Mi-2,s3://pirna-rawdata/piRNA_single_knock_down/RNA-seq_2025-08-30_3samples/CleanData/miRNA-M2_1.clean.fq.gz,s3://pirna-rawdata/piRNA_single_knock_down/RNA-seq_2025-08-30_3samples/CleanData/miRNA-M2_2.clean.fq.gz,unstranded
```

```bash
nextflow -c s3.config run workflow/TEcount_workflow \
  --samplesheet s3_samplesheet.csv \
  --merge -resume
```

## Outputs and verification

- Published outputs default to `work/tecount_workflow/`; override this with `--outdir`. The separate Nextflow task cache defaults to `work/.tecount_nextflow/`; override it with `-work-dir`.
- `STAR/<sample>/`: unsorted BAM and STAR logs for FASTQ inputs. The two multimapping parameters remain at `100`. STAR uses `14` threads by default; adjust this with `--star_cpus`.
- `TEcount/<sample>.cntTable` and `TEcount/<sample>.log`: per-sample counts and logs. TEcount runs with `--mode multi`.
- `--merge` also writes `TEcount/merged_TEcount.tsv`. It inner-joins by `gene/TE` (matching the original `csvtk join` default), keeping only entries present in all samples. Columns follow samplesheet order. For a single sample, only the count-column header is renamed to the sample name.

To verify RNPS1, compare the new and historical counts by `gene/TE`. The second header field in the raw TEcount table differs because the staged BAM has a different name. Reruns replace published files produced with the same names but do not remove files that the new run does not produce. Use a new `--outdir` if the sample set or output options change, and do not share an output directory across concurrent runs. By default, the workflow leaves the historical `work/trasposon_analysis/` results untouched.
