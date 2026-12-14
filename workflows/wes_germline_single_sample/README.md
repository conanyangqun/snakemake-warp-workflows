# WES 全外显子胚系单样本分析流程（Snakemake 版）

对应 WARP 的 `ExomeGermlineSingleSample`，使用 bwa / GATK / Picard 常规分析路径，不包含任何 DRAGEN 步骤。支持 uBAM、单端 FASTQ、双端 FASTQ 输入，单样本与批量样本共用同一份样本表。

WES 与已实现的 WGS 流程共享绝大部分代码：本流程直接 include `../wgs_germline_single_sample/rules/` 下的规则与公共函数，仅在 `rules/common.wes.smk`、`rules/wes_qc.smk`、`rules/wes_outputs.smk` 中实现 WES 差异；分析步骤仍全部抽离在仓库根目录的 `wrappers/` 中。

## 目录与结果组织

```
workflows/wes_germline_single_sample/
├── Snakefile                 # 入口：复用 WGS 规则 + WES 差异规则
├── config.yaml               # WES 差异配置；通用配置继承 WGS config.yaml
├── samples.tsv               # 示例样本表
├── container_images.tsv      # 本流程全部 Docker 镜像地址，便于手动拉取
├── test/                     # 干跑用占位文件、测试配置与样本表
└── rules/                    # WES 差异规则
```

结果按样本存放于运行工作目录的 `results/`（可配置）下，目录结构与 WGS 一致：

```
results/<sample>/
├── ubam/                     # FASTQ 转换或导入的 uBAM
├── aligned/                  # BWA/MBA、标记重复、排序后的 BAM
├── bqsr/                     # 校准表与校准后 BAM
├── bam/<sample>.final.bam    # 最终比对 BAM
├── intervals/                # 变异检测用的 calling interval_list
├── variants/                 # 分片段 (g)VCF、合并/重分块 (g)VCF
├── cram/                     # 可选 CRAM
└── qc/                       # 各类 QC 指标，包括 hs_metrics 与子集化污染资源
```

## 流程步骤

| 阶段 | 规则 / wrapper | 与 WARP 的对应关系 |
| --- | --- | --- |
| FASTQ -> uBAM / uBAM 导入 | `fastq_to_ubam`、`import_ubam` | 新增输入方式，Picard FastqToSam |
| uBAM -> BAM | `sam_to_fastq_bwa_mem_mba` | `SamToFastqAndBwaMemAndMba` |
| 标记重复、排序 | `mark_duplicates`、`sort_sam` | `MarkDuplicates`、`SortSam` |
| 污染资源裁剪（可选） | `subset_contamination_resources` | `GenerateSubsettedContaminationResources`（WES 特有） |
| 污染估计（可选） | `check_contamination` | `CheckContamination` |
| BQSR | `base_recalibrator`、`apply_bqsr`、`gather_bqsr_reports`、`gather_bqsr_bams` | BQSR 系列任务 |
| 变异检测 | `haplotype_caller`、`merge_vcfs` | `HaplotypeCaller`、`MergeVCFs` |
| 重分块（可选） | `reblock_gvcf` | `ReblockGVCF`，默认不执行 |
| VCF 校验与指标 | `validate_variants`、`collect_variant_calling_metrics` | `ValidateVCF`、`CollectVariantCallingMetrics` |
| WES QC | `collect_hs_metrics` | `CollectHsMetrics`（替代 WGS 的 CollectWgsMetrics） |
| 其他 QC / CRAM | `collect_*_metrics`、`calculate_read_group_checksum`、`bam_to_cram`、`validate_cram` | 与 WGS 共用 |

与 WGS 的主要差异：

- 使用 `wes_references.target_interval_list`、`wes_references.bait_interval_list` 作为捕获区间；calling/evaluation interval list 仍来自通用 `references.*`。
- 使用 `CollectHsMetrics` 替代 `CollectWgsMetrics` / `CollectRawWgsMetrics`；WES 测试配置中关闭 GC bias 指标。
- 污染估计前可用 bedtools 按 target interval 裁剪 UD/bed/mu 资源（默认开启），对应 WARP 的 WES 特有步骤。
- `reblock` 按需求设置为可选且默认关闭；开启时与 WGS 一样使用 GATK `ReblockGVCF`。

## 样本表

制表符分隔，首行为表头，以 `#` 开头的行会被忽略：

| 列 | 说明 |
| --- | --- |
| `sample_id` | 样本 ID，唯一，结果目录名 |
| `input_type` | `ubam` 或 `fastq` |
| `ubam` | `ubam` 模式下的 uBAM 路径，多个用 `;` 分隔 |
| `fq1` / `fq2` | `fastq` 模式下的 R1/R2 路径；`fq2` 为空表示单端；多个文件用 `;` 一一对应 |
| `library`、`platform_unit`、`platform`、`sample_name`、`rg_id` | FASTQ 转 uBAM 时的 read group 信息 |
| 结果目录 | 始终为 `results/<sample>/`，多个样本互不影响 |

样本表路径由 `samples` 指定，相对路径先按运行工作目录解析；相对 `input_dir` 的输入文件先按运行工作目录解析，找不到时回退到样本表所在目录与流程目录，因此可以从任意工作目录运行。

## 配置要点

- 通用配置（参考基因组、BWA 索引、dbSNP、known indels、`options.*`、容器地址等）继承 `../wgs_germline_single_sample/config.yaml`，命令行 `--configfile` 可覆盖任意键。
- `wes_references.*`：target/bait interval list 和 bait set 名称；WES 测试配置使用流程 `test/dummy/` 下的占位文件。
- `wes_options.subset_contamination_resources`：是否按 target interval 裁剪污染资源，默认 `true`。
- `options.reblock`：默认 `false`；命令行加 `--config reblock=true` 可开启。
- `output_dir`：结果根目录，相对路径以**运行工作目录**为基准。
- `reference_dir`：参考基因组与资源基准目录；相对路径先按运行工作目录解析，找不到时回退到流程目录。
- `container_dir`：本地 `.sif` 镜像的公共基准目录；`docker://` URI 与绝对路径保持原样。

## 镜像准备

`container_images.tsv` 列出了 WES 流程使用的全部 Docker 镜像。离线机器上可手动拉取为 `.sif`：

```bash
mkdir -p images
singularity pull images/picard-cloud_v2.26.10.sif docker://us.gcr.io/broad-gotc-prod/picard-cloud:2.26.10
# 其余镜像同理，见 container_images.tsv
```

拉取后可在配置中设置 `container_dir: "/path/to/images"`，并将 `containers.<key>` 写成对应相对文件名；也可以直接写绝对路径或保留 `docker://...`（需要联网由 Singularity 首次拉取）。

## 运行

运行目录不是流程目录。假设从 `/data/run` 运行：

```bash
cd /data/run

# 只检查 DAG，不执行、不下载
snakemake -n --cores 1 \
  -s /path/to/snakemake-warp-workflows/workflows/wes_germline_single_sample/Snakefile \
  --config samples=/path/to/samples.tsv output_dir=/data/run/results \
    reference_dir=/path/to/hg38 container_dir=/path/to/images

# 真实运行（Singularity 容器）
snakemake --use-singularity --cores 8 \
  -s /path/to/snakemake-warp-workflows/workflows/wes_germline_single_sample/Snakefile \
  --configfile /path/to/config.yaml
```

单样本只需在样本表中放一行；批量样本放多行即可。命令行 `--config` 可覆盖任意配置键，例如打开重分块：`--config reblock=true`。

## 测试数据信息

WARP 的工程测试数据（`test_inputs/Plumbing/RP-929.NA12878.json`）：

- uBAM：`gs://pd-test-storage-private/ExomeGermlineSingleSample/input/plumbing/RP-929.NA12878/HJ5LVADXX.1.downsampled.unmapped.bam`
- 样本名：`NA12878 PLUMBING`，base name：`NA12878_PLUMBING`
- calling / evaluation interval list：`exome_calling_regions.v1.interval_list`、`exome_evaluation_regions.v1.interval_list`
- target / bait interval list（bait set `whole_exome_illumina_coding_v1`）：
  - `gs://broad-references-private/HybSelOligos/whole_exome_illumina_coding_v1/whole_exome_illumina_coding_v1.Homo_sapiens_assembly38.targets.interval_list`
  - `gs://broad-references-private/HybSelOligos/whole_exome_illumina_coding_v1/whole_exome_illumina_coding_v1.Homo_sapiens_assembly38.baits.interval_list`
- 参考基因组与资源位于 `gs://gcp-public-data--broad-references/hg38/v0/`，包括 `Homo_sapiens_assembly38.fasta`（及 `.fai`、`.dict`、BWA 索引、`.alt`）、dbSNP、known indels 与污染资源。
- 该测试数据 reads 主要位于 chr20，适合流程连通性检查；科学验证数据还包括 SynDip、NA19238、CEU 父母等（见本地 warp 仓库的 `test_inputs/test_data_overview.md`）。

本仓库的 `test/` 目录只包含零字节占位文件、测试配置和样本表（uBAM、双端 FASTQ、单端 FASTQ 各一例），用于不下载数据的 DAG 检查：

```bash
cd /tmp
snakemake -n --cores 1 \
  -s /path/to/snakemake-warp-workflows/workflows/wes_germline_single_sample/Snakefile \
  --configfile /path/to/snakemake-warp-workflows/workflows/wes_germline_single_sample/test/config.test.yaml
```

该命令只做 DAG 构建，不安装软件、不下载数据库。当前开发机已安装 Snakemake 9.27.1，上述干跑命令已验证通过。

## 待改进点

目前WES流程与WGS流程严重耦合。后续考虑两种优化方案：
- WES与WGS合并为单个流程，通过配置实现差异化分析。
- 利用snakemake的子流程等模块化方案，尽量共用两者中的通用部分。
