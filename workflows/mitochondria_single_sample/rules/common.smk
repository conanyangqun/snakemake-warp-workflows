"""
线粒体单样本流程的公共配置、路径解析、样本表读取与结果路径定义。

本文件只依赖 Snakemake 的 ``config``、``workflow`` 全局对象，不耦合其他流程，
以便从任意工作目录运行时保持路径解析一致。
"""

import csv
import os
import re
from typing import Any, Dict, List, Optional, Sequence, Union

WORKFLOW_DIR = globals().get("WORKFLOW_DIR") or os.path.abspath(
    str(workflow.included_stack[0].get_basedir())
)
WRAPPER_ROOT = globals().get("WRAPPER_ROOT") or os.path.abspath(
    os.path.join(WORKFLOW_DIR, "..", "..", "wrappers")
)
RUNDIR = os.getcwd()


def wrap(path: str) -> str:
    """把 wrapper 相对路径转换为 Snakemake 可用的 file:// URI。

    Args:
        path (str): 相对于仓库 wrappers 目录的 wrapper 路径。

    Returns:
        str: Snakemake ``wrapper:`` 指令可直接使用的 file:// URI。
    """
    return "file://" + os.path.join(WRAPPER_ROOT, path)


def cont(key: str) -> str:
    """按配置键返回对应的容器镜像地址。

    配置 ``container_dir`` 后，相对本地镜像路径会基于该目录解析；``docker://``
    等 URI 和绝对路径保持原样。

    Args:
        key (str): ``config.yaml`` 中 ``containers`` 下的键名。

    Returns:
        str: Singularity 可识别的镜像 URI 或本地 .sif 路径。

    Raises:
        KeyError: 配置中不存在该容器键时抛出。
    """
    value = str(config["containers"][key])
    is_uri = re.match(r"^[A-Za-z][A-Za-z0-9+.-]*://", value) is not None
    if not CONTAINER_DIR or is_uri or os.path.isabs(value):
        return value
    return resolve(value, CONTAINER_DIR)


def opt(key: str, default: Any = None) -> Any:
    """读取流程选项，缺失时返回默认值。

    命令行 ``--config key=value`` 写入顶层键，优先于 ``options`` 中的默认值。

    Args:
        key (str): ``config.yaml`` 中 ``options`` 下的键名。
        default (Any): 键不存在时返回的默认值。

    Returns:
        Any: 选项值；未配置时返回 ``default``。
    """
    return config.get(key, config["options"].get(key, default))


def flag(key: str, default: bool = False) -> bool:
    """把配置值解析为布尔值，兼容命令行传入的字符串形式。

    Args:
        key (str): ``config.yaml`` 中 ``options`` 下的键名。
        default (bool): 键不存在时使用的默认值。

    Returns:
        bool: 配置开关是否开启。
    """
    value = opt(key, default)
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"1", "true", "yes", "y", "on"}


def expand_env(value: Any) -> str:
    """展开路径中的环境变量与用户主目录符号。

    Args:
        value (Any): 待展开的值，通常为字符串或路径。

    Returns:
        str: 展开后的字符串。
    """
    return os.path.expandvars(os.path.expanduser(str(value)))


def resolve(path: Optional[str], base: str) -> Optional[str]:
    """把路径解析为绝对路径；空值返回 None。

    Args:
        path (Optional[str]): 待解析路径；为空时直接返回 None。
        base (str): 相对路径的基准目录。

    Returns:
        Optional[str]: 绝对路径；输入为空时返回 None。
    """
    if path is None or path == "":
        return None
    path = expand_env(path)
    if os.path.isabs(path):
        return path
    return os.path.abspath(os.path.join(base, path))


def resolve_fallback(path: Optional[str], primary: str, fallback: str) -> Optional[str]:
    """优先按主目录解析相对路径，主目录不存在时回退到备用目录。

    Args:
        path (Optional[str]): 待解析路径。
        primary (str): 首选基准目录，通常是运行工作目录。
        fallback (str): 备用基准目录，通常是流程所在目录。

    Returns:
        Optional[str]: 解析后的绝对路径；输入为空时返回 None。
    """
    if not path:
        return None
    candidate = resolve(path, primary)
    if not os.path.isabs(expand_env(path)) and not os.path.exists(candidate):
        alternative = resolve(path, fallback)
        if os.path.exists(alternative):
            return alternative
    return candidate


def split_values(value: Optional[Union[str, Sequence[str]]]) -> List[str]:
    """把分号分隔字符串或序列拆分为去空白的字符串列表。

    Args:
        value (Optional[Union[str, Sequence[str]]]): 分号分隔的字符串、序列或 None。

    Returns:
        List[str]: 去空白后的非空字符串列表；输入为空时返回空列表。
    """
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        return [str(v).strip() for v in value if str(v).strip()]
    return [v.strip() for v in str(value).split(";") if v.strip()]


OUT = resolve(config.get("output_dir") or "results", RUNDIR)
SAMPLES_FILE = resolve_fallback(config.get("samples") or "samples.tsv", RUNDIR, WORKFLOW_DIR)
SAMPLES_DIR = os.path.dirname(SAMPLES_FILE) if SAMPLES_FILE else RUNDIR
INPUT_DIR = resolve_fallback(config.get("input_dir") or ".", RUNDIR, WORKFLOW_DIR)
REF_DIR = resolve_fallback(config.get("reference_dir") or ".", RUNDIR, WORKFLOW_DIR)
SCRIPTS_DIR = resolve_fallback(config.get("scripts_dir") or ".", RUNDIR, WORKFLOW_DIR)
CONTAINER_DIR = resolve_fallback(config.get("container_dir"), RUNDIR, WORKFLOW_DIR)


def sample_path(sample: str, *parts: str) -> str:
    """返回结果目录下样本专属的子路径（``OUT/<sample>/<parts...>``）。

    Args:
        sample (str): 样本 ID 或 Snakemake 的 ``{sample}`` 通配符。
        *parts (str): 样本目录下的后续路径片段。

    Returns:
        str: 以样本目录开头的绝对路径。
    """
    return os.path.join(OUT, str(sample), *parts)


def qc_path(sample: str, filename: str) -> str:
    """返回样本 QC 目录下的文件路径。"""
    return sample_path(sample, "qc", filename)


def log_path(sample: str, *parts: str) -> str:
    """返回样本日志目录下的文件路径。"""
    return sample_path(sample, "logs", *parts)


def resolve_input(path: str) -> str:
    """按 input_dir、样本表目录、运行目录、流程目录的顺序解析输入文件路径。

    Args:
        path (str): 样本表中的输入路径。

    Returns:
        str: 解析后的绝对路径；若所有候选都不存在，返回按 input_dir 解析的结果。
    """
    if os.path.isabs(expand_env(path)):
        return resolve(path, INPUT_DIR)
    for base in (INPUT_DIR, SAMPLES_DIR, RUNDIR, WORKFLOW_DIR):
        candidate = resolve(path, base)
        if os.path.exists(candidate):
            return candidate
    return resolve(path, INPUT_DIR)


def read_samples(path: str) -> Dict[str, Dict[str, Any]]:
    """读取样本表，解析每个样本的输入 WGS BAM/CRAM 与索引。

    制表符分隔，首行为表头，以 ``#`` 开头的行会被忽略。每行代表一个样本，
    ``sample_id`` 不允许重复。相对路径以 ``input_dir`` 为基准，找不到时依次
    回退到样本表所在目录、运行工作目录与流程目录，因此可从任意工作目录运行。

    Args:
        path (str): 样本表路径。

    Returns:
        Dict[str, Dict[str, Any]]: 以 sample_id 为键、包含 bam/bai/sample_name
        的样本配置字典。

    Raises:
        ValueError: 样本表为空、缺少 bam 列、重复 sample_id 或索引无法推导时抛出。
    """
    with open(path) as handle:
        rows = list(
            csv.DictReader(
                (line for line in handle if line.strip() and not line.lstrip().startswith("#")),
                delimiter="\t",
            )
        )
    samples: Dict[str, Dict[str, Any]] = {}
    for row in rows:
        sample_id = (row.get("sample_id") or "").strip()
        if not sample_id:
            continue
        if sample_id in samples:
            raise ValueError("duplicated sample_id in sample sheet: " + sample_id)
        bam = (row.get("bam") or "").strip()
        if not bam:
            raise ValueError("sample %s: bam is required" % sample_id)
        bam_path = resolve_input(bam)
        bai = (row.get("bai") or "").strip()
        if bai:
            bai_path = resolve_input(bai)
        elif bam_path.lower().endswith(".cram"):
            bai_path = bam_path + ".crai"
        elif bam_path.lower().endswith(".bam"):
            bai_path = bam_path[:-4] + ".bai"
        else:
            raise ValueError("sample %s: cannot infer index for %s" % (sample_id, bam))
        samples[sample_id] = {
            "bam": bam_path,
            "bai": bai_path,
            "sample_name": (row.get("sample_name") or sample_id).strip(),
        }
    if not samples:
        raise ValueError("no samples found in " + path)
    return samples


SAMPLES = read_samples(SAMPLES_FILE)
SAMPLE_IDS = sorted(SAMPLES)


def ref(key: str) -> Optional[str]:
    """返回配置中指定参考文件或资源的绝对路径。

    Args:
        key (str): ``config.yaml`` 中 ``references`` 下的键名。

    Returns:
        Optional[str]: 参考文件的绝对路径；未配置时返回 None。
    """
    return resolve(config["references"].get(key), REF_DIR)


def ref_optional(key: str) -> Optional[str]:
    """返回可选参考文件的绝对路径，未配置时返回 None。"""
    value = config["references"].get(key)
    return resolve(value, REF_DIR) if value else None


def script(key: str) -> Optional[str]:
    """返回 mtSwirl 辅助脚本的绝对路径。

    Args:
        key (str): ``config.yaml`` 中 ``scripts`` 下的键名。

    Returns:
        Optional[str]: 脚本绝对路径；未配置时返回 None。
    """
    return resolve(config.get("scripts", {}).get(key), SCRIPTS_DIR)


def subset_dir(sample: str) -> str:
    """返回样本 Step1（子集化与还原）结果目录。"""
    return sample_path(sample, "subset")


def r1_dir(sample: str) -> str:
    """返回样本 Round 1 结果目录。"""
    return sample_path(sample, "r1")


def self_ref_dir(sample: str) -> str:
    """返回样本自参考文件结果目录。"""
    return sample_path(sample, "self_ref")


def r2_dir(sample: str) -> str:
    """返回样本 Round 2 结果目录。"""
    return sample_path(sample, "r2")


def final_dir(sample: str) -> str:
    """返回样本 liftover 与最终输出目录。"""
    return sample_path(sample, "final")


def numt_dir(sample: str) -> str:
    """返回样本 NUMT 覆盖度结果目录。"""
    return sample_path(sample, "numt")


def self_ref_out(sample: str) -> str:
    """返回 MongoProduceSelfReference 包装器输出目录。"""
    return os.path.join(self_ref_dir(sample), "produce")


def align_r2_out(sample: str) -> str:
    """返回 MongoAlignToMtRegShiftedAndMetrics 包装器输出目录。"""
    return os.path.join(r2_dir(sample), "align")


def liftover_out(sample: str) -> str:
    """返回 MongoLiftoverVCFAndGetCoverage 包装器输出目录。"""
    return os.path.join(final_dir(sample), "liftover")


def stage_paths(sample: str) -> Dict[str, str]:
    """返回指定样本各分析阶段内部文件逻辑名到绝对路径的映射。

    Args:
        sample (str): 样本 ID 或 Snakemake 的 ``{sample}`` 通配符。

    Returns:
        Dict[str, str]: 阶段内部文件逻辑名到绝对路径的映射。
    """
    s = str(sample)
    sd = subset_dir(s)
    r1 = r1_dir(s)
    sr = self_ref_out(s)
    ar = align_r2_out(s)
    r2 = r2_dir(s)
    lo = liftover_out(s)
    numt = numt_dir(s)
    qc = sample_path(s, "qc")
    suffix = ".self.ref"
    n_shift = int(opt("n_shift", 8000))
    mt_ib = os.path.basename(ref("mt_interval_list") or "mt.interval_list").replace(
        ".interval_list", ""
    )
    nc_ib = os.path.basename(
        ref("non_control_region_interval_list") or "non_control.interval_list"
    ).replace(".interval_list", "")
    bl_ib = os.path.basename(ref("blacklisted_sites") or "blacklisted.bed").replace(".bed", "")
    selfref_suffix = ".SelfRefLiftover.interval_list"
    out = os.path.join(sr, s)
    base = out + suffix
    s_both = out + "andNuc" + suffix
    s_shifted = base + ".shifted_by_{}_bases".format(n_shift)
    s_shifted_cat = s_shifted + ".cat"
    lo_base = os.path.join(lo, s + suffix + ".split")

    return {
        # Step1
        "subset_bam": os.path.join(sd, s + ".proc.bam"),
        "subset_bai": os.path.join(sd, s + ".proc.bai"),
        "subset_unmapped_bam": os.path.join(sd, s + ".unmap.bam"),
        "subset_duplicate_metrics": os.path.join(qc, s + ".subset.duplicate_metrics.txt"),
        "subset_wgs_metrics": os.path.join(qc, s + ".subset.wgs_metrics.txt"),
        "subset_theoretical_sensitivity": os.path.join(qc, s + ".subset.theoretical_sensitivity.txt"),
        "reads_dropped": os.path.join(qc, s + ".reads_dropped.txt"),
        "mean_coverage": os.path.join(qc, s + ".mean_coverage.txt"),
        "median_coverage": os.path.join(qc, s + ".median_coverage.txt"),
        # Round 1 mt Mutect2
        "r1_mt_raw_vcf": os.path.join(r1, s + ".mt.raw.vcf"),
        "r1_mt_raw_vcf_idx": os.path.join(r1, s + ".mt.raw.vcf.idx"),
        "r1_mt_stats": os.path.join(r1, s + ".mt.raw.vcf.stats"),
        "r1_mt_filtered_vcf": os.path.join(r1, s + ".mt.filtered.vcf"),
        "r1_mt_filtered_vcf_idx": os.path.join(r1, s + ".mt.filtered.vcf.idx"),
        "r1_mt_vcf_for_haplochecker": os.path.join(r1, s + ".mt.splitAndPassOnly.vcf"),
        "r1_mt_bamout": os.path.join(r1, s + ".mt.bamout.bam"),
        # Round 1 contamination
        "r1_contamination_output": os.path.join(qc, s + ".contamination_metrics.txt"),
        "r1_has_contamination": os.path.join(qc, s + ".has_contamination.txt"),
        "r1_major_hg": os.path.join(qc, s + ".major_haplogroup.txt"),
        "r1_minor_hg": os.path.join(qc, s + ".minor_haplogroup.txt"),
        "r1_mean_het_major": os.path.join(qc, s + ".mean_het_major.txt"),
        "r1_mean_het_minor": os.path.join(qc, s + ".mean_het_minor.txt"),
        # Round 1 contamination filter
        "r1_vcf": os.path.join(r1, s + ".vcf"),
        "r1_vcf_idx": os.path.join(r1, s + ".vcf.idx"),
        "r1_split_vcf": os.path.join(r1, s + ".split.vcf"),
        "r1_split_vcf_idx": os.path.join(r1, s + ".split.vcf.idx"),
        "r1_contamination": os.path.join(qc, s + ".contamination.txt"),
        # Round 1 nuc DNA
        "r1_nuc_raw_vcf": os.path.join(r1, s + ".nuc.raw.vcf"),
        "r1_nuc_raw_vcf_idx": os.path.join(r1, s + ".nuc.raw.vcf.idx"),
        "r1_nuc_raw_vcf_stats": os.path.join(r1, s + ".nuc.raw.vcf.stats"),
        "r1_nuc_filtered_vcf": os.path.join(r1, s + ".nuc.vcf"),
        "r1_nuc_filtered_vcf_idx": os.path.join(r1, s + ".nuc.vcf.idx"),
        "r1_nuc_bamout": os.path.join(r1, s + ".nuc.bamout.bam"),
        "r1_nuc_pass_vcf": os.path.join(r1, s + ".nuc.pass.vcf"),
        "r1_nuc_pass_vcf_idx": os.path.join(r1, s + ".nuc.pass.vcf.idx"),
        "r1_nuc_split_vcf": os.path.join(r1, s + ".nuc.pass.split.vcf"),
        "r1_nuc_split_vcf_idx": os.path.join(r1, s + ".nuc.pass.split.vcf.idx"),
        "r1_nuc_variants_pass": os.path.join(qc, s + ".nuc_variants_pass.txt"),
        # Self reference (produce dir)
        "mt_self": base + ".fasta",
        "mt_self_index": base + ".fasta.fai",
        "mt_self_dict": base + ".dict",
        "mt_shifted_self": s_shifted + ".fasta",
        "mt_shifted_self_index": s_shifted + ".fasta.fai",
        "mt_shifted_self_dict": s_shifted + ".dict",
        "mt_andNuc_self": s_both + ".fasta",
        "mt_andNuc_self_index": s_both + ".fasta.fai",
        "mt_andNuc_self_dict": s_both + ".dict",
        "mt_andNuc_shifted_self": s_shifted_cat + ".fasta",
        "mt_andNuc_shifted_self_index": s_shifted_cat + ".fasta.fai",
        "mt_andNuc_shifted_self_dict": s_shifted_cat + ".dict",
        "ref_to_self_chain": os.path.join(sr, "reference_to_" + s + ".chain"),
        "ref_to_self_nuc_chain": os.path.join(sr, "reference_to_" + s + "NucOnly.chain"),
        "shift_back_chain": s_shifted + ".shift_back_{}_bases.chain".format(n_shift),
        "shift_fwd_chain": s_shifted + ".shift_fwd_{}_bases.chain".format(n_shift),
        "ref_homoplasmies_vcf": out + ".mtref.homoplasmies.vcf",
        "force_call_vcf": base + ".reversed.selfRef.homoplasmies.vcf.bgz",
        "force_call_vcf_idx": base + ".reversed.selfRef.homoplasmies.vcf.bgz.tbi",
        "force_call_filters_vcf": base + ".reversed.withfilters.selfRef.homoplasmies.vcf.bgz",
        "force_call_filters_vcf_idx": base + ".reversed.withfilters.selfRef.homoplasmies.vcf.bgz.tbi",
        "force_call_vcf_shifted": base + ".reversed.selfRef.shifted.homoplasmies.vcf.bgz",
        "force_call_vcf_shifted_idx": base + ".reversed.selfRef.shifted.homoplasmies.vcf.bgz.tbi",
        "mt_interval_list_self": os.path.join(sr, mt_ib + "." + s + selfref_suffix),
        "non_control_interval_self": os.path.join(sr, nc_ib + "." + s + selfref_suffix),
        "control_shifted_self": os.path.join(sr, "control_region_shifted.chrM." + s + selfref_suffix),
        "nuc_variants_dropped": os.path.join(qc, s + ".nuc.variants_dropped.txt"),
        "mtdna_consensus_overlaps": os.path.join(qc, s + ".mtdna_consensus_overlaps.txt"),
        "nuc_consensus_overlaps": os.path.join(qc, s + ".nucdna_consensus_overlaps.txt"),
        # Self reference (other rules)
        "self_to_ref_chain": os.path.join(self_ref_dir(s), s + "_to_reference.chain"),
        "blacklisted_sites_self": os.path.join(
            self_ref_dir(s), bl_ib + "." + s + ".liftedOver.bed"
        ),
        "blacklisted_sites_index_self": os.path.join(
            self_ref_dir(s), bl_ib + "." + s + ".liftedOver.bed.idx"
        ),
        "chain_swap_rejected": os.path.join(
            self_ref_dir(s), bl_ib + "." + s + ".liftedOverRejects.unmapped"
        ),
        "nuc_to_ref_chain": os.path.join(
            self_ref_dir(s), s + "_nuc_to_reference.chain"
        ),
        "nuc_interval_list_self": os.path.join(
            self_ref_dir(s), "nuc_self_to_ref" + ".SelfRefLiftover.interval_list"
        ),
        "nuc_interval_list_shifted_self": os.path.join(
            self_ref_dir(s), "nuc_shifted_self_to_ref" + ".SelfRefLiftover.interval_list"
        ),
        "nuc_self_to_ref_chain": os.path.join(
            self_ref_dir(s), s + "_nuc_to_reference.chain.toZero.chain"
        ),
        # Round 2 align
        "mt_aligned_bam": os.path.join(ar, s + suffix + ".remap.bam"),
        "mt_aligned_bai": os.path.join(ar, s + suffix + ".remap.bai"),
        "shifted_mt_aligned_bam": os.path.join(ar, s + suffix + ".remap.shifted.bam"),
        "shifted_mt_aligned_bai": os.path.join(ar, s + suffix + ".remap.shifted.bai"),
        "nuc_and_mt_aligned_bam": os.path.join(ar, s + suffix + ".remap_pre_mt_filt.bam"),
        "nuc_and_mt_aligned_bai": os.path.join(ar, s + suffix + ".remap_pre_mt_filt.bai"),
        "nuc_and_shifted_mt_aligned_bam": os.path.join(
            ar, s + suffix + ".remap.shifted_pre_mt_filt.bam"
        ),
        "nuc_and_shifted_mt_aligned_bai": os.path.join(
            ar, s + suffix + ".remap.shifted_pre_mt_filt.bai"
        ),
        "r2_duplicate_metrics": os.path.join(qc, s + ".r2.duplicate_metrics.txt"),
        "r2_wgs_metrics": os.path.join(qc, s + ".r2.wgs_metrics.txt"),
        "r2_theoretical_sensitivity": os.path.join(qc, s + ".r2.theoretical_sensitivity.txt"),
        "r2_mean_coverage": os.path.join(qc, s + ".r2.mean_coverage.txt"),
        "r2_median_coverage": os.path.join(qc, s + ".r2.median_coverage.txt"),
        # Round 2 call
        "r2_raw_vcf": os.path.join(r2, s + ".raw.vcf"),
        "r2_raw_vcf_idx": os.path.join(r2, s + ".raw.vcf.idx"),
        "r2_stats": os.path.join(r2, s + ".raw.vcf.stats"),
        "r2_shifted_raw_vcf": os.path.join(r2, s + ".shifted.raw.vcf"),
        "r2_shifted_raw_vcf_idx": os.path.join(r2, s + ".shifted.raw.vcf.idx"),
        "r2_shifted_stats": os.path.join(r2, s + ".shifted.raw.vcf.stats"),
        "r2_bamout": os.path.join(r2, s + ".bamout.bam"),
        "r2_shifted_bamout": os.path.join(r2, s + ".shifted.bamout.bam"),
        "r2_vcf": os.path.join(r2, s + ".vcf"),
        "r2_vcf_idx": os.path.join(r2, s + ".vcf.idx"),
        "r2_split_vcf": os.path.join(r2, s + ".split.vcf"),
        "r2_split_vcf_idx": os.path.join(r2, s + ".split.vcf.idx"),
        "r2_contamination": os.path.join(qc, s + ".r2.contamination.txt"),
        "r2_number_failed": os.path.join(qc, s + ".r2.n_failed_vars.txt"),
        # Final liftover
        "final_vcf": lo_base + ".selfToRef.final.vcf",
        "final_rejected_vcf": lo_base + ".selfToRef.rejected.vcf",
        "liftover_fix_pipeline_log": lo_base + "_fix_liftover.log",
        "self_coverage_table": lo_base + ".per_base_coverage.tsv",
        "gap_coverage": lo_base + ".round2liftover.deletions_coverage.tsv",
        "liftoverStats": lo_base + ".round2liftover.all_int_outputs.final.txt",
        "final_base_level_coverage_metrics": os.path.join(
            qc, s + ".final_base_level_coverage_metrics.tsv"
        ),
        "diagnostic_statistics": os.path.join(qc, s + "_mtanalysis_diagnostic_statistics.tsv"),
        # NUMT coverage (optional)
        "numt_table_old_ref": os.path.join(numt, "reference_pre_realignment.tsv"),
        "numt_table_new_self": os.path.join(numt, "self_post_realignment.tsv"),
        "numt_table_new_self_shifted": os.path.join(numt, "self_post_realignment_shifted.tsv"),
        "numt_joined_coverage": os.path.join(numt, s + ".nuc.appended.liftedOver.tsv.bgz"),
    }


WILDCARD_PATHS = stage_paths("{sample}")


def outp(key: str) -> str:
    """返回含 ``{sample}`` 通配符的输出路径模板，供 rule 的 ``output:`` 指令使用。

    Snakemake 仅允许在 ``input:`` / ``params:`` 中使用函数，``output:`` 必须是
    可由通配符静态解析的路径字符串，因此这里预先用 ``"{sample}"`` 构造模板。

    Args:
        key (str): ``stage_paths`` 返回字典中的逻辑文件名键。

    Returns:
        str: 含 ``{sample}`` 通配符的绝对路径模板。
    """
    return WILDCARD_PATHS[key]


def outp_many(*keys: str) -> List[str]:
    """返回多个含 ``{sample}`` 通配符的输出路径模板列表。

    用于 wrapper 以目录形式写出、但下游规则需要按具体文件解析依赖的场景：
    Snakemake 不会把 ``directory()`` 输出内的子文件自动视为该规则的产出，
    因此必须在同一规则的 ``output:`` 中显式列出这些文件。

    Args:
        *keys (str): ``stage_paths`` 返回字典中的逻辑文件名键。

    Returns:
        List[str]: 含 ``{sample}`` 通配符的绝对路径模板列表。
    """
    return [WILDCARD_PATHS[key] for key in keys]


def all_outputs() -> List[str]:
    """返回 rule all 所需的所有样本级最终文件与 QC 文件。

    Returns:
        List[str]: 所有样本的最终 VCF、覆盖度、统计表及按配置开启的可选输出路径列表。
    """
    outputs: List[str] = []
    keys = [
        "subset_bam", "subset_bai", "subset_unmapped_bam",
        "mean_coverage", "median_coverage", "reads_dropped",
        "subset_wgs_metrics", "subset_duplicate_metrics", "subset_theoretical_sensitivity",
        "r1_mt_filtered_vcf", "r1_mt_vcf_for_haplochecker", "r1_vcf", "r1_split_vcf",
        "r1_contamination_output", "r1_major_hg",
        "mt_self", "ref_to_self_chain",
        "r2_vcf", "r2_split_vcf",
        "final_vcf", "final_rejected_vcf", "liftover_fix_pipeline_log",
        "diagnostic_statistics", "final_base_level_coverage_metrics",
    ]
    if flag("use_haplotype_caller_nucdna", True):
        keys += ["r1_nuc_pass_vcf", "r1_nuc_split_vcf", "r1_nuc_variants_pass"]
    if flag("compute_numt_coverage", False):
        keys.append("numt_joined_coverage")
    for sample in SAMPLE_IDS:
        p = stage_paths(sample)
        outputs.extend(p[key] for key in keys)
    return outputs
