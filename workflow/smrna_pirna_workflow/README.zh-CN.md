# smRNA piRNA 分析工作流

[English](README.md) | 简体中文

基于 `notebooks/bm_pirna_smrna-seq.ipynb` 转换的 Nextflow DSL2 家蚕小 RNA 测序（smRNA-seq）piRNA 与转座子分析工作流。支持按样本并行处理、质控与长度过滤、结构 RNA 去除、转座子来源 piRNA 筛选、piRNA 特征统计（长度、1U/10A 偏好、去重塌缩）、多比对均分转座子 RPM 定量、分组差异倍数（Fold Change）计算以及 R 绘图输出。

对于远程 FASTQ（`s3://...` 或 `rustfs/...` 等 `rc` 别名路径），流程会在 `SMRNA_QC` 任务内**按样本按需拉取**，质控完成后立即清理原始 FASTQ（并通过 `EXIT` trap 保证异常退出也清理），避免提前全部预下载到 `work/stage-*`。

## 分析步骤

1. **构建或复用比对索引（`BOWTIE_BUILD_*` / `BOWTIE2_BUILD_STRUCTURAL_RNA`，可选）**：提供 `--structure_rna_index` / `--transposon_index` / `--genome_index` 时直接复用现成索引；未提供时自动从对应 FASTA 构建。默认纯结构 RNA 库为 `data/external/bm_ncbi/bm_structural_rna_trna_cca_flank20.fa`（由 `scripts/smRNA-seq/build_structural_rna_reference.py` 生成：合并 tRNAscan-SE 核/线粒体及 NCBI RefSeq 结构 RNA 注释，完成内含子剪接、3' 端补 `CCA`、tRNA-His 5' 端补 `G` 及上下游 ±20 bp 侧翼，且彻底剔除 `lncRNA`）。
2. **质控与长度筛选（`SMRNA_QC`、`QC_SUMMARY`）**：运行 FastQC（可选）、`cutadapt` 去接头/质量修剪及主长度过滤（默认 `18–37 nt`）、`seqkit seq` 二级长度过滤（默认 `23–35 nt`），汇总生成 `cutadapt_summary.tsv` 和 MultiQC 报告。
3. **结构 RNA 过滤（`FILTER_STRUCTURAL_RNA`、`MERGE_STRUCTURAL_RNA_COUNTS`）**：默认采用 `bowtie2`（`--end-to-end --very-sensitive -L 15 -N 1`）过滤纯结构 RNA 库（兼容修饰碱基 1-bp 反转录跳读缺失；也可改 `--structure_rna_aligner bowtie1`），输出去结构 RNA FASTQ 与 `structure_rna_filtered/filtered_read_counts.tsv`。
4. **基因组比对文库计数（`COUNT_GENOME_MAPPED`、`MERGE_GENOME_MAPPED_COUNTS`，默认 `--rpm_norm_mode genome_mapped`）**：用 `bowtie -v 1 -k 1` 将去结构 RNA 后的 reads 比对到家蚕参考基因组（统计比对总数），生成 `genome_mapped/filtered_read_counts.tsv` 作为默认 TE RPM 归一化分母，避免外源微生物/支原体序列抬高分母（如需切回原分母可传 `--rpm_norm_mode structure_filtered`）。
5. **转座子来源 piRNA 筛选（`FILTER_TRANSPOSON`、`MERGE_TRANSPOSON_FILTER_COUNTS`）**：保留比对到转座子文库的 reads（默认 `-v 3 --best --al`，与 `notebooks/bm_pirna_smrna-seq.ipynb` 保持一致；如需零错配可传 `--transposon_filter_mismatches 0`）。
6. **piRNA 序列统计（`PIRNA_STATS_SAMPLE`、`MERGE_PIRNA_STATS`）**：统计各样本及汇总的长度分布、第 1 位（1U）/第 10 位（10A）碱基偏好、碱基组成，并生成去重塌缩后的 `>rank-count` FASTA。
7. **转座子 RPM 与倍数变化计算（`TRANSPOSON_RPM_SAMPLE`、`AGGREGATE_TRANSPOSON_RPM`）**：用 `bowtie -v 1 -a --best --strata` 比对塌缩 FASTA，按比对位点数均分多重比对 reads，并按 `--rpm_norm_mode`（默认 `genome_mapped/filtered_read_counts.tsv`）计算 RPM；指定 `--te_class` 时汇总一级/二级 TE 分类 RPM 矩阵，指定 `--sample_map` 时按分组均值计算 Fold Change 与 `log2FC`。
8. **R 可视化绘图（`PLOT_LENGTH_DISTRIBUTION`、`PLOT_NT_DISTRIBUTION`、`PLOT_TE_RPM`）**：提供 `--sample_map` 且未开启 `--skip_plots` 时自动生成长度分布、1U/10A 碱基偏好与 TE 分类 RPM 图表。

## 快速运行示例

### 1. 本地 FASTQ + 复用现成 Bowtie1 索引 + 绘图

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

### 2. RustFS / S3 远程 FASTQ 按需拉取 + Slurm 集群运行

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

### 3. 切换至 NCBI 转座子参考（`TE_ncbi.fa`）

```bash
nextflow run workflow/smrna_pirna_workflow \
  --samplesheet /path/to/samplesheet.csv \
  --structure_rna_index data/interim/bowtie_index/bm_structure_rna_index \
  --transposon_fasta data/external/TE_ncbi.fa \
  --te_class '' \
  --outdir data/processed/my_smrna_ncbi_te \
  -resume
```

## 样本表与接头解析规则

- **必需列**：`sample` 和 `fastq`（也兼容 `fastq_1` 列名）。本地路径相对样本表所在目录解析；`s3://<bucket>/<key>` 及 `rc` 别名路径（`rustfs/...`、`rustfs0/...`）会通过 `rc` 按需下载。
- **可选列**：`adapter` 与 `rm_adapter`（`true`/`false`）。
- **每个样本的接头查找优先级**：
  1. 样本表当前行填写了 `adapter` 或 `rm_adapter` 时优先使用行内配置；
  2. 否则按 `sample` 匹配 `--adapter_file`（默认 `data/external/sample_adapter.csv`，传 `--adapter_file ''` 可禁用）；
  3. 否则若设置了 `--default_adapter` 则使用该接头；
  4. 以上均无时仅执行长度过滤（不切接头，日志给出提示）。

## 输出目录结构（`--outdir`）

- `qc/`（开启 `--save_qc_fastq` 时）：`<sample>.fq.gz` 与 `<length_filter>_length_filtered/<sample>.fq.gz`
- `qc_reports/`：`fastqc/`、`cutadapt/`（`*.cutadapt.json`、`cutadapt_summary.tsv`）、`multiqc/multiqc_report.html`
- `bowtie_index/` / `bowtie2_index/`（从 FASTA 建索引时）：`<prefix>.*.ebwt*` / `<prefix>.*.bt2*`
- `structure_rna_filtered/`：`<sample>.fq.gz`、`filtered_read_counts.tsv`
- `genome_mapped/`（开启 `--rpm_norm_mode genome_mapped` 时）：`filtered_read_counts.tsv`（默认 TE RPM 归一化分母）
- `transposon_filtered/`：`<sample>.transposon.fq.gz`、`filtered_read_counts.tsv`
- `pirna_stats/`：`summary_stats.tsv`、`length_distribution.tsv`、`first_nt_distribution.tsv`、`tenth_nt_distribution.tsv`、`nt_composition.tsv`、`collapsed/<sample>.fa`
- `transposon_rpm/`：`transposon_rpm_matrix.tsv`、`transposon_count_matrix.tsv`、TE 分类矩阵（指定 `--te_class` 时）、`transposon_fold_change.tsv` 与 `fc_*_vs_*.tsv`（指定 `--sample_map` 时）
- `plots/`（指定 `--sample_map` 且未 `--skip_plots` 时）：长度 RPM 表与 PNG/PDF 图像

## 常用参数与 Profile

- **Profiles**：`standard`（本地执行，使用仓库 `.pixi` 工具链）、`slurm`（投递到 Slurm `compute` 分区，使用仓库 `.pixi` 工具链）、`system`（使用宿主机 `PATH` 中的工具与 `Rscript`）。
- `--workdir`（或 `-w`）：指定工作缓存目录（默认 `${launchDir}/work`）。
- `--publish_dir_mode`：默认 `link`（硬链接，同文件系统零双倍占用）；若 `workdir` 与 `outdir` 跨文件系统请改传 `copy`。
- 并发与核数控制：`--qc_max_forks`（默认 `2`）、`--bowtie_max_forks`（默认 `4`）、`--rpm_max_forks`（默认 `4`），以及 `--qc_cpus` / `--bowtie_cpus` / `--rpm_cpus`（默认 `8`）。
- `--check_remote`：提交任务前用 `rc stat` 核对所有远程 FASTQ 是否存在（配合 `-preview` 生效）。
