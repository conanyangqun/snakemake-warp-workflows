# WGS 胚系单样本分析流程（Snakemake 版）

对应 WARP 的 `WholeGenomeGermlineSingleSample` 流程，保留 bwa / GATK / Picard 常规分析路径，**不包含任何 DRAGEN 步骤**。支持 uBAM、单端 FASTQ、双端 FASTQ 输入，单样本与批量样本使用同一份样本表。

## 目录与结果组织

```
workflows/wgs_germline_single_sample/
├── Snakefile
├── config.yaml              # 主配置（参考路径、开关、镜像）
├── samples.tsv              # 示例样本表
├── test/                    # 干跑用的占位文件与测试配置
└── rules/                   # 各阶段规则（薄层，仅描述依赖关系）

wrappers/                    # 可复用的分析步骤（供其他流程共用）
container_images.tsv         # 全部 Docker 镜像地址，便于手动拉取
```

结果按样本存放于运行工作目录的 `results/`（可配置）下：

```
results/<sample>/
├── ubam/                    # FASTQ 转换或导入的 uBAM
├── aligned/                 # BWA/MBA、标记重复、排序后的 BAM
├── bqsr/                    # 校准表与校准后 BAM（可选 scatter）
├── bam/<sample>.final.bam   # 最终比对 BAM
├── intervals/               # 变异检测用的 interval_list（可选 scatter）
├── variants/                # 分片段 GVCF、合并/重分块 GVCF
├── cram/                    # 可选 CRAM
└── qc/                      # 各类 QC 指标
```

## 流程步骤

| 阶段 | 规则 / wrapper | 对应 WARP 任务 |
| --- | --- | --- |
| FASTQ -> uBAM | `fastq_to_ubam` / `wrappers/picard/fastq_to_sam` | Picard FastqToSam（新增输入方式） |
| uBAM 导入 | `import_ubam` | - |
| uBAM -> BAM | `sam_to_fastq_bwa_mem_mba` | `SamToFastqAndBwaMemAndMba` |
| 标记重复、排序 | `mark_duplicates`、`sort_sam` | `MarkDuplicates`、`SortSam` |
| 污染估计（可选） | `check_contamination` | `CheckContamination` |
| BQSR | `base_recalibrator`、`apply_bqsr`、`gather_bqsr_reports`、`gather_bqsr_bams` | `BaseRecalibrator`、`ApplyBQSR`、`GatherBQSRReports`、`GatherSortedBamFiles` |
| 变异检测 | `haplotype_caller`、`merge_vcfs` | `HaplotypeCaller`（GATK4 GVCF）、`MergeVCFs` |
| 重分块（可选） | `reblock_gvcf` | `ReblockGVCF`，默认关闭 |
| VCF 校验与指标 | `validate_variants`、`collect_variant_calling_metrics` | `ValidateVCF`、`CollectVariantCallingMetrics` |
| WGS QC | `collect_*_metrics`、`calculate_read_group_checksum` | `CollectWgsMetrics`、`CollectRawWgsMetrics`、`CollectMultipleMetrics` 等 |
| CRAM（可选） | `bam_to_cram`、`validate_cram` | `ConvertToCram`、`ValidateSamFile` |

`reblock` 默认不执行；需要时用 `--config reblock=true` 打开。BQSR 与变异检测的 scatter 分别由 `bqsr_scatter`、`haplotype_scatter_count` 控制，默认均为不分散，便于小规模测试。

## 样本表

制表符分隔，首行为表头，以 `#` 开头的行会被忽略：

| 列 | 说明 |
| --- | --- |
| `sample_id` | 样本 ID 与结果目录名；允许重复，相同 ID 的多行合并为同一样本 |
| `input_type` | `ubam` 或 `fastq` |
| `ubam` | `ubam` 模式下的 uBAM 路径，多个用 `;` 分隔 |
| `fq1` / `fq2` | `fastq` 模式下的 R1/R2 路径；`fq2` 为空表示单端；多个文件用 `;` 一一对应 |
| `library`、`platform_unit`、`platform`、`sample_name`、`rg_id` | FASTQ 转 uBAM 时的 read group 信息；缺省分别使用样本 ID、样本 ID、`illumina`、样本 ID、样本 ID |

相同 `sample_id` 的多行视为同一个样本：各行以及单行内分号分隔的 uBAM / FASTQ 都作为该样本的输入单元，合并比对后统一输出至 `results/<sample>/`。同一标本的 FASTQ 单元若 `rg_id` 或 `platform_unit` 重复，会自动追加 `_2`、`_3` 等后缀保证 read group 唯一；同一 `sample_id` 的各行建议使用一致的 `sample_name`（read group 的 SM 标签）。

样本表中的相对路径以 `input_dir` 为基准；`input_dir` 未设置时以样本表所在目录为基准。配置中的 `samples` 可以是绝对路径；相对路径会先按运行工作目录解析，找不到时再回退到流程目录，因此从任意工作目录运行都可以。

## 配置要点

- `output_dir`：结果根目录，相对路径以**运行工作目录**为基准。
- `reference_dir`：参考文件/资源的基准目录；相对路径先按运行工作目录解析，找不到时回退到流程目录。
- `references.*`：参考基因组、BWA 索引、dbSNP、known indels、calling/evaluation/coverage interval list 等。
- `options.*`：流程开关，例如 `perform_bqsr`、`reblock`、`output_cram`、`validate_vcf`、`check_contamination`、`cross_check_fingerprints`。
- `container_dir`：容器镜像的公共基准目录；仅在 `containers.*` 为相对本地路径时生效，`docker://` 等 URI 和绝对路径保持原样。
- `containers.*`：Singularity 使用的镜像 URI 或本地 `.sif` 路径。

## 镜像准备

`container_images.tsv` 列出了流程使用的全部 Docker 镜像。离线机器上可手动拉取为 `.sif`：

```bash
mkdir -p images
singularity pull images/picard-cloud_2.26.10.sif docker://us.gcr.io/broad-gotc-prod/picard-cloud:2.26.10
# 其余镜像同理，见 container_images.tsv
```

拉取后可以把 `container_dir` 设为镜像目录，并在 `containers.<key>` 中只写相对文件名；也可以继续写绝对路径，例如：

```yaml
container_dir: "/data/images"

containers:
  picard: "picard-cloud_2.26.10.sif"
```

不改写配置也可以直接使用 `docker://...` URI，由 Singularity 在首次运行时自行拉取（需要联网）。

## 运行

假设从任意工作目录 `/data/run` 运行：

```bash
cd /data/run

# 只检查 DAG，不执行、不下载
snakemake -n --cores 1 \
  -s /path/to/snakemake-warp-workflows/workflows/wgs_germline_single_sample/Snakefile \
  --configfile /path/to/snakemake-warp-workflows/workflows/wgs_germline_single_sample/config.yaml \
  --config samples=/data/run/samples.tsv output_dir=/data/run/results

# 真实运行（使用 Singularity 容器）
snakemake --use-singularity --cores 8 \
  -s /path/to/snakemake-warp-workflows/workflows/wgs_germline_single_sample/Snakefile \
  --configfile /data/run/config.yaml
```

单样本只需在样本表中放一行；批量样本放多行即可。也可以在命令行用 `--config` 覆盖任意配置键，例如打开重分块：`--config reblock=true`。

## 测试数据信息

WARP 提供的小型测试数据（来自 `test_inputs/Plumbing/G96830.NA12878.json`，需自行下载到本地后写入样本表）：

```
gs://broad-public-datasets/NA12878_downsampled_for_testing/unmapped/H06HDADXX130110.1.ATCACGAT.20k_reads.bam
gs://broad-public-datasets/NA12878_downsampled_for_testing/unmapped/H06HDADXX130110.2.ATCACGAT.20k_reads.bam
gs://broad-public-datasets/NA12878_downsampled_for_testing/unmapped/H06JUADXX130110.1.ATCACGAT.20k_reads.bam
```

参考基因组与资源位于公共桶 `gs://gcp-public-data--broad-references/hg38/v0/`，包括 `Homo_sapiens_assembly38.fasta`（及 `.fai`/`.dict`/BWA 索引/`.alt`）、`Homo_sapiens_assembly38.dbsnp138.vcf.gz`、`wgs_calling_regions.hg38.interval_list`、`wgs_coverage_regions.hg38.interval_list` 等。小数据量测试可设置 `check_contamination=false`、`cross_check_fingerprints=false`。

本仓库的 `test/` 目录仅包含零字节占位文件和一个测试样本表（uBAM、双端 FASTQ、单端 FASTQ 各一例，并包含一行重复的 `sampleA` 用于验证同一样本合并输入），用于在不下载数据的情况下检查 DAG：

```bash
cd /tmp
snakemake -n --cores 1 \
  -s /path/to/snakemake-warp-workflows/workflows/wgs_germline_single_sample/Snakefile \
  --configfile /path/to/snakemake-warp-workflows/workflows/wgs_germline_single_sample/test/config.test.yaml
```

当前开发机未安装 Snakemake，因此仓库内只完成了 Python/YAML 语法检查；上述 `-n` 命令需要在已安装 Snakemake 的环境中执行。
