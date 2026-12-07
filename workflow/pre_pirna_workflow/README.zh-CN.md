# `pre_pirna_workflow`：家蚕 piRNA 前体（Cluster）预测与跨组学定量流程

基于 Nextflow DSL2 + Slurm 的全流程（阶段 0–4），围绕 **SilkBase 家蚕基因组（`Bomo_genome_assembly.fa`）** 完整覆盖：

- **阶段 0–2A（`main.nf`）**：构建 SilkBase Bowtie1 索引与分类补全版 RepeatMasker `.out`；对 12 个 WT 重复及 `WT_all_pooled` / `WT_E_pooled` / `WT_M_pooled` / 等深度池 `WT_eqdepth_pooled`（`seed=42`，6M reads/WT）执行 Bowtie1（`-v 1 -a --best --strata -m 1000`）→ 精确 O(H) NumPy 权重重分配（`reallocate_eland3.py`）→ `proTRAC_2.4.3.pl`（24–31 nt、`-pdens 0.01`、`-1Tor10A 0.75`、`-1Tand10A 0.5`）→ WT 质控汇总。
- **阶段 2B（`main.nf`）**：190 个 KO 样本逐一独立运行 proTRAC，开启 `--compress_weighted_maps true --save_weighted_maps true`，以 `pigz` 压缩保存 `*.weighted.eland3.map.gz`（体积压缩 ~6×），供阶段 4 直接零重复比对定量。
- **阶段 3（`scripts/build_master_clusters.py`）**：构建两级统一参考集 `Master_piRNA_clusters`：
  - **Tier 1（WT 基准集）**：`WT_all_pooled (n_wt_support>=2)` + `WT_eqdepth_pooled (n_wt_support>=2)` + `wt_rep_only_candidate (>=3/12 WT)`，同链 500 bp 合并；
  - **Tier 2（KO 特异性去抑制新簇）**：不与 Tier 1 重叠且通过严格 QC（24–31 nt ≥ 75%、1U 或 10A ≥ 50%、剔除低 1U/10A 非 TE 外显子正义降解产物）；
  - 对所有双向簇放宽 `split_start <= split_end` 拆分正负链臂，导出双视图 GTF（`stranded.gtf` 供 smRNA-seq、`unstranded.gtf` 供无链特异性 RNA-seq `-s 0`）与 BED6。
- **阶段 4（`quant_main.nf`）**：202 样本成熟 piRNA 簇定量（Unique / Fractional / Reallocated + 基因组比对 RPM 与抗成分坍塌的 non-piRNA 锚定 RPM + 1U%/10A%）联动 202 样本 RNA-seq 前体定量（`featureCounts -p --countReadPairs -s 0` Unique 与 `-M --fraction`），完成细胞系匹配（BmE / BmE-Masc）四象限转录调控 vs 加工转运因子分类与阳性对照校准。

## 快速运行命令

### 1. 生成 202 样本清单与 KO 样本表
```bash
pixi run python workflow/pre_pirna_workflow/scripts/build_sample_manifest.py \
  --ko-samplesheet-out workflow/pre_pirna_workflow_ko_20261201/samplesheet_ko190.csv \
  --gate-samplesheet-out workflow/pre_pirna_workflow_ko_20261201/samplesheet_ko_gate.csv
```

### 2. 阶段 2B：190 个 KO 样本 Slurm 批跑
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

### 3. 阶段 3：构建统一前体参考集（Master Reference）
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

### 4. 阶段 4：202 样本跨组学定量与四象限整合（Slurm）
```bash
mkdir -p workflow/pre_pirna_quant_20261201 && cd workflow/pre_pirna_quant_20261201
nextflow run ../pre_pirna_workflow/quant_main.nf \
  -c ../pre_pirna_workflow/slurm_quant.config \
  -with-trace stage4_quant.trace.tsv \
  -resume
```
