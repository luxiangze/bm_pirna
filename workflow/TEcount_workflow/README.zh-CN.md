# TEcount 工作流

[English](README.md) | 简体中文

用 STAR 比对家蚕双端 mRNA 测序数据，再用 TEcount 对基因和转座子计数。支持**按样本逐个按需拉取远程 FASTQ**（`s3://...` 或 `rc` 别名路径），在 `STAR` 比对完成后**立即删除拉取的原始 FASTQ**，避免提前把上百 GB 数据全部缓存进 `work/stage-*`。已有 BAM 可以跳过 STAR 直接计数；同一份样本表可以混用两种入口。工作流不包含 fastp、STAR 建索引或 edgeR。

## 运行

可在仓库根目录或单独的运行目录下启动（`--outdir` 与 `workDir` 默认分别为启动目录下的 `./results` 和 `./work`）。默认只有 TEcount 在 Apptainer 中运行，使用 `sifs/tetranscripts.sif`，可用 `--tecount_image` 指定其他本地镜像文件。宿主机的 `PATH` 需包含 Nextflow；用 FASTQ 时还需要 `STAR` 和 `zcat`（远程 FASTQ 还需 `rc`），合并时需要 `csvtk`，转换 HiTE 注释时需要 `python3`。若宿主机已安装兼容的 `TEcount`，可用 `-profile native` 代替容器，不需要镜像文件。

### SilkBase + RustFS 常用运行示例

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

若只想验证已有 RNPS1 BAM，不需要 `--merge` 或 STAR 索引：

```bash
mkdir -p work/tecount_workflow
printf 'sample,fastq_1,fastq_2,bam\nRNPS1,,,%s/work/trasposon_analysis/STAR/RNPS1/Aligned.out.bam\n' "$PWD" \
  > work/tecount_workflow/rnps1.samples.csv
nextflow run workflow/TEcount_workflow \
  --samplesheet work/tecount_workflow/rnps1.samples.csv \
  --outdir work/tecount_workflow/rnps1_check \
  --workdir work/tecount_workflow/rnps1_work -resume
```

### 样本表与参考文件说明

- 样本表中的本地路径相对样本表所在目录解析；也支持绝对路径、`s3://...` URI 或 `rc` 别名路径（如 `rustfs/...`、`rustfs0/...`）。
- 每行只能填写 `bam` 或同时填写 `fastq_1`、`fastq_2`（双端 gzip FASTQ）。也兼容 `nf-core/rnaseq` 风格的纯 FASTQ 样本表（如 `sample,fastq_1,fastq_2,strandedness`，不含 `bam` 列），多余列如 `strandedness` 会自动忽略。
- BAM 必须让同一 read 的比对记录相邻，例如此流程生成的 STAR `Aligned.out.bam`；不要直接传入按坐标排序的 BAM。
- 参考文件默认取自仓库的 `reference/`，可用 `--star_index`、`--gene_gtf`、`--te_gtf` 覆盖。`--te_gff` 会用仓库现有脚本转换 HiTE GFF，并优先于 `--te_gtf`。命令行传入的参考路径相对启动目录解析；`--tecount_image` 必须为本地 `.sif` 文件。

## 远程 FASTQ 按需拉取与自动清理（RustFS / S3）

- `STAR_ALIGN` 将 FASTQ 作为路径/URI 字符串传入进程，而非 Nextflow 的 `path` 预 stage 输入，因此不会再把整批样本提前下载到 `work/stage-*`。
- 默认 `--star_max_forks 1`（**一次只拉取并比对 1 个样本**），同时 `--tecount_max_forks 2` 可让下游 `TE_COUNT` 对已完成样本并行计数；如需提高并发可调大 `--star_max_forks`，或在自定义配置文件中覆盖 `withName: 'STAR_ALIGN' { maxForks = ... }`。
- `fastq_1`/`fastq_2` 中的 `s3://<bucket>/<key>` 会通过 `--rc_alias`（默认 `rustfs`）映射为 `rustfs/<bucket>/<key>`；直接写 `rustfs/...` 或 `rustfs0/...`（可通过 `--rc_aliases` 配置，默认 `rustfs,rustfs0`）也会直接使用。
- `STAR_ALIGN` 会在当前任务临时目录 `_raw_fastq/` 中用 `rc --no-progress -q get` 拉取 FASTQ（支持 `--download_retries`，默认重试 `3` 次），STAR 比对结束后立即删除 `_raw_fastq/`（并通过 shell `EXIT` trap 确保即使报错或取消也会清理干净）。本地 FASTQ 文件只读不删。
- 如需在正式提交前先核查所有远程 FASTQ 是否存在，可加 `--check_remote`（配合 `-preview` 即可触发 `rc stat` 预检）。
- 注意：如果 `--samplesheet` 本身、已有 `bam`、参考文件或 `--outdir` 本身使用 `s3://`，仍沿用 Nextflow 的 `nf-amazon` 配置（位于 `~/.nextflow/config` 或 `-c s3.config`）。

## 输出、`work` 目录与磁盘占用控制

- `--outdir`：指定结果输出目录（默认 `${launchDir}/results`），仅保留以下结果文件：
  - `STAR/<sample>/Aligned.out.bam` 与 `STAR/<sample>/Log*.out`：未排序 BAM（两个多重比对参数均保留 `100`，线程数 `--star_cpus` 默认 `14`）及 STAR 日志。
  - `TEcount/<sample>.cntTable` 与 `TEcount/<sample>.log`：单样本基因/转座子计数（`--mode multi`）及日志。
  - `TEcount/merged_TEcount.tsv`（开启 `--merge` 时输出）：按 `gene/TE` 内连接合并，列按样本表顺序排列；单样本时将计数列改为样本名。
- `--workdir`（或使用 Nextflow 原生 `-w` / `-work-dir`）：指定 Nextflow 工作缓存目录（默认 `${launchDir}/work`）。
- `--publish_dir_mode`：默认为 `link`（硬链接）。`--workdir` 与 `--outdir` 在同一本地文件系统时，`Aligned.out.bam` 只占 **1 份磁盘空间**，且后续删除 `--workdir` 后 `--outdir` 里的 BAM 依然完整保留；若两者跨文件系统或 `--outdir` 为远程 `s3://`，请传入 `--publish_dir_mode copy`。

验证 RNPS1 时，按 `gene/TE` 比较新旧计数；TEcount 的第二列表头会因为临时 BAM 文件名不同而改变。重跑会更新本次生成的同名发布文件，但不会删除本次未生成的旧文件。若样本或输出选项有变化，建议使用新的 `--outdir`，也不要让并行运行共用同一个输出目录。
