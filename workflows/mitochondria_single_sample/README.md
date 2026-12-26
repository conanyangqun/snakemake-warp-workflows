# 线粒体单样本分析流程（Snakemake 版）

对应 WARP 的 `MitochondriaSingleSample`（`aou_9.0.1`，基于 mtSwirl `v2.5_MongoSwirl_Single`），输入为 hg38 比对好的 WGS BAM 或 CRAM，输出线粒体 SNP/Indel 最终 VCF、逐碱基覆盖度与诊断统计表。支持 uBAM/CRAM 输入，单样本与批量样本共用同一份样本表。

## 目录与结果组织

```
workflows/mitochondria_single_sample/
├── Snakefile                 # 入口
├── config.yaml               # 主配置（参考路径、脚本、开关、镜像）
├── samples.tsv               # 示例样本表
├── container_images.tsv      # 全部 Docker 镜像地址，便于手动拉取
├── rules/                    # 各阶段规则（薄层，仅描述依赖关系）
│   ├── common.smk            # 路径解析、样本表读取与各阶段文件路径
│   ├── subset_and_r1.smk     # Step1 子集化与还原、Step2 Round 1
│   ├── self_ref.smk          # Step3 构建个性化自参考
│   ├── align_and_call_r2.smk # Step4 Round 2 重比对与检出
│   └── liftover_and_qc.smk   # Step5 回提与统计、Step6（可选）NUMT 覆盖度
└── test/                     # 干跑用占位文件、测试配置与样本表

wrappers/                     # 可复用的分析步骤（供其他流程共用）
```

结果按样本存放于运行工作目录的 `results/`（可配置）下：

```
results/<sample>/
├── subset/                   # chrM/NUMT 子集化 BAM、还原 uBAM
├── r1/                       # Round 1 线粒体与核 DNA VCF、污染过滤结果
├── self_ref/                 # 个性化自参考 FASTA、链文件、区间列表、force-call VCF
├── r2/                       # Round 2 比对 BAM、Mutect2 原始与过滤 VCF
├── final/liftover/           # 回提后的最终 VCF、拒绝 VCF、自参考覆盖度
├── numt/                     # 可选 NUMT 逐碱基覆盖度
├── qc/                       # 各类 QC 指标与诊断统计表
└── logs/                     # 各步骤日志
```

## 流程步骤

| 阶段 | 规则 / wrapper | 对应 WARP WDL 任务 |
| --- | --- | --- |
| 子集化与还原 | `subset_bam_to_chrm_and_revert` / `gatk/subset_bam_to_chrm_and_revert` | `MongoSubsetBamToChrMAndRevert` |
| Round 1 核 DNA 检出 | `call_nuc_dna` / `gatk/call_nuc_hc`、`gatk/call_nuc_m2` | `MongoHC` / `MongoNucM2` |
| Round 1 线粒体检出 | `run_m2_initial_filter_split` / `gatk/run_m2_initial_filter_split` | `MongoRunM2InitialFilterSplit` |
| 污染与单倍群估计 | `get_contamination` / `haplochecker/get_contamination` | `GetContamination` |
| Round 1 污染过滤 | `m2_filter_contamination_split` / `gatk/m2_filter_contamination_split` | `MongoM2FilterContaminationSplit` |
| 构建自参考 | `produce_self_reference` / `genomes_in_the_cloud/produce_self_reference` | `MongoProduceSelfReference` |
| 链交换与 BED 回提 | `chain_swap_liftover_bed` / `ucsc/chain_swap_liftover_bed` | `MongoChainSwapLiftoverBed` |
| Round 2 重比对与覆盖度 | `align_to_mt_reg_shifted_and_metrics` / `genomes_in_the_cloud/align_to_mt_reg_shifted_and_metrics` | `MongoAlignToMtRegShiftedAndMetrics` |
| Round 2 线粒体检出 | `call_mt_and_shifted` / `gatk/call_mt_and_shifted` | `MongoCallMtAndShifted` |
| 控制区回提与合并过滤 | `liftover_combine_merge_filter_contam_split` / `gatk/liftover_combine_merge_filter_contam_split` | `MongoLiftoverCombineMergeFilterContamSplit` |
| VCF 回提与覆盖度 | `liftover_vcf_and_get_coverage` / `genomes_in_the_cloud/liftover_vcf_and_get_coverage` | `MongoLiftoverVCFAndGetCoverage` |
| 覆盖度回提与统计 | `liftover_self_and_collect_outputs` / `ucsc/liftover_self_and_collect_outputs` | `MongoLiftoverSelfAndCollectOutputs` |
| NUMT 覆盖度（可选） | `nuc_coverage_at_every_base`、`liftover_and_join_coverage` 及 `create_span_nuc_intervals`、`chain_swap_nuc`、`move_chain_to_zero` | `NucCoverageAtEveryBase`、`LiftOverAndJoinCoverage`、`CreateSpanIntervalsWithDict`、`MoveChainToZero`、`ChainSwap` |

`compute_numt_coverage` 默认 `false`，需要时用 `--config compute_numt_coverage=true` 打开；`use_haplotype_caller_nucdna` 默认 `true`，关闭后核 DNA 改用 Mutect2。

## 样本表

制表符分隔，首行为表头，以 `#` 开头的行会被忽略：

| 列 | 说明 |
| --- | --- |
| `sample_id` | 样本 ID 与结果目录名，不允许重复 |
| `bam` | hg38 比对好的 WGS BAM 或 CRAM 路径 |
| `bai` | 可选索引路径；留空时自动推导为 `<bam>.bai`（BAM）或 `<bam>.crai`（CRAM） |
| `sample_name` | 可选，WDL 中用于输出文件名的样本名；缺省使用 `sample_id` |

样本表中的相对路径以 `input_dir` 为基准；`input_dir` 未设置时以样本表所在目录为基准。相对路径会先按运行工作目录解析，找不到时回退到样本表所在目录与流程目录，因此从任意工作目录运行都可以。

## 配置要点

- `output_dir`：结果根目录，相对路径以**运行工作目录**为基准。
- `reference_dir`：参考基因组与资源基准目录；相对路径先按运行工作目录解析，找不到时回退到流程目录。
- `scripts_dir`：mtSwirl 辅助脚本目录（见下文测试数据信息）；相对路径解析规则同 `reference_dir`。
- `references.*`：hg38 / chrM 参考 FASTA、dict、区间列表、blacklist BED 与 NUMT 区间列表。
- `scripts.*`：`fix_liftover.py`、`compatibilify_fa_intervals_consensus.R`、`check_variant_bounds.R`、`check_overlapping_homoplasmies.R`、`jsontools.py`。
- `options.*`：流程开关与参数，例如 `use_haplotype_caller_nucdna`、`compute_numt_coverage`、`skip_restore_hardclips`、`n_shift`、`vaf_filter_threshold`、`f_score_beta`、`verifyBamID`、`printreads_extra_args` 等。
- `container_dir`：容器镜像的公共基准目录；仅在 `containers.*` 为相对本地路径时生效，`docker://` 等 URI 和绝对路径保持原样。
- `containers.*`：Singularity 使用的镜像 URI 或本地 `.sif` 路径。

## 镜像准备

`container_images.tsv` 列出了流程使用的全部 Docker 镜像（含 WARP WDL 硬编码镜像与由输入参数指定的镜像）。离线机器上可手动拉取为 `.sif`：

```bash
mkdir -p images
singularity pull images/gatk_v4.2.6.0.sif docker://us.gcr.io/broad-gatk/gatk:4.2.6.0
# 其余镜像同理，见 container_images.tsv
```

拉取后可设置 `container_dir: "/data/images"`，并在 `containers.<key>` 中只写相对文件名；也可以继续写绝对路径或保留 `docker://...`（由 Singularity 首次运行时自行拉取，需要联网）。

## 运行

假设从任意工作目录 `/data/run` 运行：

```bash
cd /data/run

# 只检查 DAG，不执行、不下载
snakemake -n --cores 1 \
  -s /path/to/snakemake-warp-workflows/workflows/mitochondria_single_sample/Snakefile \
  --configfile /path/to/snakemake-warp-workflows/workflows/mitochondria_single_sample/config.yaml \
  --config samples=/data/run/samples.tsv output_dir=/data/run/results \
    reference_dir=/data/references/hg38/v0 scripts_dir=/data/mtSwirl/WDL/scripts

# 真实运行（使用 Singularity 容器）
snakemake --use-singularity --cores 8 \
  -s /path/to/snakemake-warp-workflows/workflows/mitochondria_single_sample/Snakefile \
  --configfile /data/run/config.yaml
```

单样本只需在样本表中放一行；批量样本放多行即可。命令行 `--config` 可覆盖任意配置键，例如打开 NUMT 覆盖度：`--config compute_numt_coverage=true`。

## 测试数据信息

WARP 本流程没有公开的 `test_inputs` JSON；以下参考资源和辅助脚本来自 mtSwirl 的 `WDL/files/prepopulated_inputs.json`（`https://github.com/rahulg603/mtSwirl`），下载后写入 `config.yaml` 即可：

参考文件（位于公共桶 `gs://gcp-public-data--broad-references/hg38/v0/`）：

```
Homo_sapiens_assembly38.fasta
Homo_sapiens_assembly38.fasta.fai
Homo_sapiens_assembly38.dict
chrM/Homo_sapiens_assembly38.chrM.fasta
chrM/Homo_sapiens_assembly38.chrM.fasta.fai
chrM/Homo_sapiens_assembly38.chrM.dict
chrM/chrM.hg38.interval_list
chrM/blacklist_sites.hg38.chrM.bed
chrM/blacklist_sites.hg38.chrM.bed.idx
chrM/control_region_shifted.chrM.interval_list
chrM/non_control_region.chrM.interval_list
```

来自 mtSwirl 仓库的文件：

- `WDL/files/NUMTv3_all385.hg38.interval_list` → `nuc_interval_list`（NUMT 核基因组区间）
- `WDL/scripts/fix_liftover.py`、`compatibilify_fa_intervals_consensus.R`、`check_variant_bounds.R`、`check_overlapping_homoplasmies.R`、`jsontools.py`

示例输入 WGS BAM/CRAM 可使用 WGS 流程的 NA12878 小样本测试数据（`gs://broad-public-datasets/NA12878_downsampled_for_testing/`，需先比对到 hg38 并生成索引）。

本仓库的 `test/` 目录仅包含零字节占位文件、测试配置和样本表（BAM 自动推导索引与 CRAM 显式索引各一例），用于在不安装软件、不下载数据库的情况下检查 DAG：

```bash
cd /tmp
snakemake -n --cores 1 \
  -s /path/to/snakemake-warp-workflows/workflows/mitochondria_single_sample/Snakefile \
  --configfile /path/to/snakemake-warp-workflows/workflows/mitochondria_single_sample/test/config.test.yaml
```

当前开发机未安装 Snakemake，因此仓库内只完成了 Python/YAML 语法检查与配置/路径解析的本地验证；上述 `-n` 命令需要在已安装 Snakemake 的环境中执行（CI 会自动执行 dry-run）。
