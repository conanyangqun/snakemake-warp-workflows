import csv
import glob
import os
import re
from typing import Any, Dict, List, Optional, Sequence, Union

SHARED_WORKFLOW_DIR = os.path.abspath(str(workflow.included_stack[0].get_basedir()))
WRAPPER_ROOT = os.path.abspath(os.path.join(SHARED_WORKFLOW_DIR, "..", "..", "wrappers"))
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

    Args:
        key (str): ``config.yaml`` 中 ``options`` 下的键名。
        default (Any): 键不存在时返回的默认值。

    Returns:
        Any: 选项值；未配置时返回 ``default``。
    """
    # 命令行 --config key=value 写入顶层键，优先于 options 中的默认值。
    return config.get(key, config["options"].get(key, default))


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


def sample_path(sample: str, *parts: str) -> str:
    """返回结果目录下样本专属的子路径（``OUT/<sample>/<parts...>``）。

    Args:
        sample (str): 样本 ID 或 Snakemake 的 ``{sample}`` 通配符。
        *parts (str): 样本目录下的后续路径片段。

    Returns:
        str: 以样本目录开头的绝对路径。
    """
    return os.path.join(OUT, str(sample), *parts)


SAMPLES_FILE = resolve_fallback(config.get("samples") or "samples.tsv", RUNDIR, WORKFLOW_DIR)
INPUT_DIR = resolve_fallback(config.get("input_dir") or ".", RUNDIR, WORKFLOW_DIR)
REF_DIR = resolve_fallback(config.get("reference_dir") or ".", RUNDIR, WORKFLOW_DIR)
CONTAINER_DIR = resolve_fallback(config.get("container_dir"), RUNDIR, WORKFLOW_DIR)


def read_samples(path: str) -> Dict[str, Dict[str, List[Dict[str, Any]]]]:
    """读取样本表，解析 uBAM/FASTQ 输入并规范化每个样本的输入单元。

    相同 ``sample_id`` 的多行视为同一个样本：各行（以及单行内分号分隔的多个
    文件）提供的 uBAM/FASTQ 都会合并为该样本的输入单元，一起比对、合并和
    后续分析。合并后重复的 FASTQ read group / platform_unit 会自动追加后缀
    以保证同一标本内唯一。

    Args:
        path (str): 样本表路径，制表符分隔，以 ``#`` 开头的行会被忽略。

    Returns:
        Dict[str, Dict[str, List[Dict[str, Any]]]]: 以 sample_id 为键、以含
        ``units`` 的字典为值的样本配置；每个 unit 描述一个 uBAM 或 FASTQ 读段组。

    Raises:
        ValueError: FASTQ 输入缺少 fq1、fq1/fq2 数量不一致、input_type 未知、
            某行没有输入文件或样本表为空时抛出。
    """
    with open(path) as handle:
        rows = list(
            csv.DictReader(
                (line for line in handle if line.strip() and not line.lstrip().startswith("#")),
                delimiter="\t",
            )
        )
    samples: Dict[str, Dict[str, List[Dict[str, Any]]]] = {}
    for row in rows:
        sample_id = (row.get("sample_id") or "").strip()
        if not sample_id:
            continue
        input_type = (row.get("input_type") or "").strip().lower()
        units: List[Dict[str, Any]] = []
        if input_type == "ubam":
            for ubam_path in split_values(row.get("ubam")):
                units.append({"type": "ubam", "path": resolve(ubam_path, INPUT_DIR)})
        elif input_type == "fastq":
            fq1 = split_values(row.get("fq1"))
            fq2 = split_values(row.get("fq2"))
            if not fq1:
                raise ValueError("sample %s: fastq input requires fq1" % sample_id)
            if fq2 and len(fq2) != len(fq1):
                raise ValueError("sample %s: fq1/fq2 counts differ" % sample_id)
            for index, forward in enumerate(fq1):
                suffix = "_%d" % (index + 1) if len(fq1) > 1 else ""
                rg_id = (row.get("rg_id") or row.get("platform_unit") or sample_id).strip()
                platform_unit = (row.get("platform_unit") or sample_id).strip()
                units.append(
                    {
                        "type": "fastq",
                        "fq1": resolve(forward, INPUT_DIR),
                        "fq2": resolve(fq2[index], INPUT_DIR) if fq2 else None,
                        "sample_name": (row.get("sample_name") or sample_id).strip(),
                        "library": (row.get("library") or sample_id).strip(),
                        "platform_unit": platform_unit + suffix,
                        "platform": (row.get("platform") or "illumina").strip(),
                        "rg_id": rg_id + suffix,
                    }
                )
        else:
            raise ValueError("sample %s: unknown input_type %s" % (sample_id, input_type))
        if not units:
            raise ValueError("sample %s: no input files" % sample_id)
        samples.setdefault(sample_id, {"units": []})["units"].extend(units)
    if not samples:
        raise ValueError("no samples found in " + path)

    # 同一标本的多行 FASTQ 可能沿用相同的 rg_id / platform_unit（含默认值），
    # 按单元出现顺序追加后缀去重，避免合并 BAM 时出现重复 read group。
    for sample in samples.values():
        used_rg_ids = set()
        used_platform_units = set()
        for unit in sample["units"]:
            if unit["type"] != "fastq":
                continue
            rg_id = unit["rg_id"]
            platform_unit = unit["platform_unit"]
            if rg_id in used_rg_ids or platform_unit in used_platform_units:
                index = 2
                while (
                    "%s_%d" % (rg_id, index) in used_rg_ids
                    or "%s_%d" % (platform_unit, index) in used_platform_units
                ):
                    index += 1
                rg_id = "%s_%d" % (rg_id, index)
                platform_unit = "%s_%d" % (platform_unit, index)
                unit["rg_id"] = rg_id
                unit["platform_unit"] = platform_unit
            used_rg_ids.add(rg_id)
            used_platform_units.add(platform_unit)
    return samples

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


SAMPLES = read_samples(SAMPLES_FILE)
SAMPLE_IDS = sorted(SAMPLES)
HC_SCATTER = int(opt("haplotype_scatter_count", 1))
BQSR_SCATTER = flag("bqsr_scatter", False)
MAKE_GVCF = flag("make_gvcf", True)
MAKE_BAMOUT = flag("make_bamout", False)
REBLOCK = MAKE_GVCF and flag("reblock", False) # make_gvcf = True && reblock = True 才生效

def vcf_suffix() -> str:
    """返回当前模式使用的 (g)VCF 文件后缀。"""
    return ".g.vcf.gz" if MAKE_GVCF else ".vcf.gz"


def ref(key: str) -> Optional[str]:
    """返回配置中指定参考文件或资源的绝对路径。

    Args:
        key (str): ``config.yaml`` 中 ``references`` 下的键名。

    Returns:
        Optional[str]: 参考文件的绝对路径；未配置时返回 None。
    """
    return resolve(config["references"].get(key), REF_DIR)


def ref_optional(key: str) -> Optional[str]:
    """返回可选参考文件的绝对路径，未配置时返回 None。

    Args:
        key (str): ``references`` 下的可选键名，例如 ``haplotype_database_file``。

    Returns:
        Optional[str]: 绝对路径；未配置或为空时返回 None。
    """
    value = config["references"].get(key)
    return resolve(value, REF_DIR) if value else None


def ref_list(key: str) -> List[str]:
    """返回配置中一组参考文件的绝对路径列表。

    Args:
        key (str): ``references`` 下值为列表或分号字符串的键名。

    Returns:
        List[str]: 各参考文件的绝对路径列表；未配置时为空列表。
    """
    return [resolve(value, REF_DIR) for value in split_values(config["references"].get(key))]


def unit_count(sample: str) -> int:
    """返回样本的输入单元数量。

    Args:
        sample (str): 样本 ID。

    Returns:
        int: 该样本的 uBAM/FASTQ 输入单元数量。

    Raises:
        KeyError: 样本 ID 不存在时抛出。
    """
    return len(SAMPLES[sample]["units"])


def unit_ids(sample: str) -> List[str]:
    """返回样本从 1 开始编号的输入单元 ID 列表。

    Args:
        sample (str): 样本 ID。

    Returns:
        List[str]: 形如 ``["1", "2"]`` 的输入单元编号列表。
    """
    return [str(index + 1) for index in range(unit_count(sample))]


def unit_spec(wildcards: Any) -> Dict[str, Any]:
    """根据 wildcards 返回当前样本、当前输入单元的配置。

    Args:
        wildcards (Any): Snakemake 传入的 wildcards 对象，需包含
            ``sample`` 与 ``unit`` 两个通配符。

    Returns:
        Dict[str, Any]: 输入单元配置字典，包含 type、路径和 read group 信息。

    Raises:
        KeyError: 样本或单元编号不存在时抛出。
    """
    return SAMPLES[wildcards.sample]["units"][int(wildcards.unit) - 1]


def u_path(sample: str, unit: str) -> str:
    """返回样本输入单元对应的 uBAM 路径。

    Args:
        sample (str): 样本 ID。
        unit (str): 输入单元编号。

    Returns:
        str: uBAM 绝对路径。
    """
    return sample_path(sample, "ubam", "unit_%s.u.bam" % unit)


def aln_bam(sample: str, unit: str) -> str:
    """返回样本输入单元比对后 BAM 的路径。

    Args:
        sample (str): 样本 ID。
        unit (str): 输入单元编号。

    Returns:
        str: 比对后未排序 BAM 的绝对路径。
    """
    return sample_path(sample, "aligned", "unit_%s.bam" % unit)


def aln_log(sample: str, unit: str) -> str:
    """返回样本输入单元 BWA 标准错误日志路径。

    Args:
        sample (str): 样本 ID。
        unit (str): 输入单元编号。

    Returns:
        str: BWA stderr 日志的绝对路径。
    """
    return sample_path(sample, "aligned", "unit_%s.bwa.log" % unit)


def sorted_bam(sample: str) -> str:
    """返回样本按坐标排序的去重 BAM 路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: 排序后 BAM 的绝对路径。
    """
    return sample_path(sample, "aligned", sample + ".sorted.bam")


def sorted_index(sample: str) -> str:
    """返回样本排序 BAM 的索引路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: .bai 索引文件的绝对路径。
    """
    return sample_path(sample, "aligned", sample + ".sorted.bai")


def recal_table(sample: str) -> str:
    """返回样本汇总后的 BQSR 校准表路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: BQSR 校准表文件的绝对路径。
    """
    return sample_path(sample, "bqsr", sample + ".recal.table")


def recal_bam(sample: str) -> str:
    """返回未分块 BQSR 流程的校准后 BAM 路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: 校准后 BAM 的绝对路径。
    """
    return sample_path(sample, "bqsr", sample + ".recalibrated.bam")


def gather_bam(sample: str) -> str:
    """返回分块 BQSR 汇总后的 BAM 路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: 汇总后 BAM 的绝对路径。
    """
    return sample_path(sample, "bam", sample + ".gathered.bam")


def final_bam(sample: str) -> str:
    """返回样本最终比对 BAM 的统一路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: 最终 BAM 的绝对路径。
    """
    return sample_path(sample, "bam", sample + ".final.bam")


def final_index(sample: str) -> str:
    """返回样本最终比对 BAM 的索引路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: 最终 BAM 索引的绝对路径。
    """
    return sample_path(sample, "bam", sample + ".final.bai")


def index_of(bam: str) -> str:
    """根据 BAM 路径推导对应的 .bai 索引路径。

    Args:
        bam (str): BAM 文件路径，后缀应为 ``.bam``。

    Returns:
        str: 将 ``.bam`` 替换为 ``.bai`` 后的路径。
    """
    return bam[:-4] + ".bai"


def contamination_file(sample: str) -> str:
    """返回样本污染估计结果文件路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: 污染率文本文件（单行数值）的绝对路径。
    """
    return sample_path(sample, "qc", sample + ".contamination.txt")


def contamination_resources(wildcards: Any) -> List[str]:
    """
    返回污染估计使用的 UD/bed/mu 资源路径，供 WES 覆盖。
    """
    return [
        ref("contamination_sites_ud"),
        ref("contamination_sites_bed"),
        ref("contamination_sites_mu"),
    ]


def hc_vcf(sample: str, index: str) -> str:
    """返回单个变异检测分片的 (g)VCF 路径。

    Args:
        sample (str): 样本 ID。
        index (str): 分片编号，从 ``1`` 开始。

    Returns:
        str: 分片 (g)VCF 的绝对路径。
    """
    return sample_path(
        sample, "variants", "scatter", "interval_%s%s" % (index, vcf_suffix())
    )


def merged_vcf(sample: str) -> str:
    """返回样本合并后的 (g)VCF 路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: 合并 (g)VCF 的绝对路径。
    """
    return sample_path(sample, "variants", sample + vcf_suffix())


def reblocked_vcf(sample: str) -> str:
    """返回样本重分块后的 GVCF 路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: 重分块 GVCF 的绝对路径。
    """
    return sample_path(sample, "variants", sample + ".rb" + vcf_suffix())


def final_vcf(sample: str) -> str:
    """返回样本最终 (g)VCF 的统一路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: 最终 (g)VCF 的绝对路径。
    """
    return sample_path(sample, "variants", sample + ".final" + vcf_suffix())


def hc_bamout(sample: str, index: str) -> str:
    """返回单个变异检测分片的原始 bamout 路径。

    Args:
        sample (str): 样本 ID。
        index (str): 分片编号，从 ``1`` 开始。

    Returns:
        str: 分片原始 bamout 的绝对路径。
    """
    return sample_path(sample, "variants", "scatter", "interval_%s.bamout.bam" % index)


def hc_sorted_bamout(sample: str, index: str) -> str:
    """返回单个变异检测分片排序后的 bamout 路径。

    Args:
        sample (str): 样本 ID。
        index (str): 分片编号，从 ``1`` 开始。

    Returns:
        str: 排序后分片 bamout 的绝对路径。
    """
    return sample_path(
        sample, "variants", "scatter", "interval_%s.bamout.sorted.bam" % index
    )


def hc_sorted_bamout_index(sample: str, index: str) -> str:
    """返回单个变异检测分片排序后 bamout 的索引路径。

    Args:
        sample (str): 样本 ID。
        index (str): 分片编号，从 ``1`` 开始。

    Returns:
        str: 排序后分片 bamout 索引的绝对路径。
    """
    return sample_path(
        sample, "variants", "scatter", "interval_%s.bamout.sorted.bai" % index
    )


def final_bamout(sample: str) -> str:
    """返回样本合并后的 bamout 路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: 合并 bamout 的绝对路径。
    """
    return sample_path(sample, "variants", sample + ".bamout.bam")


def final_bamout_index(sample: str) -> str:
    """返回样本合并后 bamout 的索引路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: 合并 bamout 索引的绝对路径。
    """
    return sample_path(sample, "variants", sample + ".bamout.bai")


def cram_path(sample: str) -> str:
    """返回样本 CRAM 输出路径。

    Args:
        sample (str): 样本 ID。

    Returns:
        str: CRAM 文件的绝对路径。
    """
    return sample_path(sample, "cram", sample + ".cram")


def final_bam_source(wildcards: Any) -> List[str]:
    """根据 BQSR 配置返回最终 BAM 及其索引的来源文件。

    Args:
        wildcards (Any): Snakemake wildcards 对象，需包含 ``sample``。

    Returns:
        List[str]: 依次含最终 BAM 与其索引路径的列表；
        来源由 ``bqsr_scatter``、``perform_bqsr`` 配置决定。
    """
    if BQSR_SCATTER:
        bam = gather_bam(wildcards.sample)
    elif opt("perform_bqsr", True):
        bam = recal_bam(wildcards.sample)
    else:
        bam = sorted_bam(wildcards.sample)
    return [bam, index_of(bam)]


def final_vcf_source(wildcards: Any) -> List[str]:
    """根据重分块配置返回最终 (g)VCF 及其索引的来源文件。

    Args:
        wildcards (Any): Snakemake wildcards 对象，需包含 ``sample``。

    Returns:
        List[str]: 依次含最终 (g)VCF 与其索引路径的列表；
        来源由 ``reblock`` 配置决定。
    """
    if REBLOCK:
        vcf = reblocked_vcf(wildcards.sample)
    else:
        vcf = merged_vcf(wildcards.sample)
    return [vcf, vcf + ".tbi"]


def contamination_value(wildcards: Any) -> float:
    """返回变异检测使用的污染率，未启用估计时返回 0。

    Args:
        wildcards (Any): Snakemake wildcards 对象，需包含 ``sample``。

    Returns:
        float: 污染率；当 ``check_contamination`` 为 False 或结果文件不存在时为 0.0。

    Raises:
        ValueError: 污染率文件内容不是合法浮点数时抛出。
    """
    if not opt("check_contamination", False):
        return 0.0
    path = contamination_file(wildcards.sample)
    if not os.path.exists(path):
        return 0.0
    with open(path) as handle:
        return float(handle.read().strip())


def known_sites_input(wildcards: Any) -> List[str]:
    """返回 BQSR 使用的已知位点 VCF 列表（dbSNP 加 known indels）。

    Args:
        wildcards (Any): Snakemake wildcards 对象；此函数保留该参数以符合
            输入函数的调用约定，实际不使用。

    Returns:
        List[str]: 已知位点 VCF 的绝对路径列表，第一项为 dbSNP。
    """
    return [ref("dbsnp_vcf")] + ref_list("known_indels_vcfs")


def all_outputs() -> List[str]:
    """返回 rule all 所需的所有样本级最终文件与 QC 文件。

    Args:
        无参数。

    Returns:
        List[str]: 所有样本的最终 BAM、(g)VCF、QC 指标及按配置开启的可选输出路径列表。
    """
    outputs: List[str] = []
    for sample in SAMPLE_IDS:
        outputs.extend([
            final_bam(sample),
            final_index(sample),
            final_vcf(sample),
        ])
        # WGS 专属 QC 规则只在配置了覆盖区间时定义，输出列表必须同步。
        if ref("wgs_coverage_interval_list"):
            outputs.extend([
                sample_path(sample, "qc", sample + ".wgs_metrics"),
                sample_path(sample, "qc", sample + ".raw_wgs_metrics"),
            ])
        outputs.extend([
            sample_path(sample, "qc", sample + ".read_group.alignment_summary_metrics"),
            sample_path(sample, "qc", sample + ".aggregation.alignment_summary_metrics"),
            sample_path(sample, "qc", sample + ".read_group_checksum.md5"),
            sample_path(sample, "qc", sample + ".variant_calling_summary_metrics"),
            sample_path(sample, "qc", sample + ".duplicate_metrics.txt"),
        ])
        outputs.extend(
            sample_path(sample, "qc", "unit_%s.quality_yield_metrics.txt" % unit)
            for unit in unit_ids(sample)
        )
        if MAKE_BAMOUT:
            outputs.extend([final_bamout(sample), final_bamout_index(sample)])
        if opt("validate_vcf", True):
            outputs.append(
                sample_path(sample, "qc", sample + ".validate_variants.passed")
            )
        if opt("output_cram", True):
            outputs.append(cram_path(sample))
        if opt("output_cram", True) and opt("validate_cram", False):
            outputs.append(
                sample_path(sample, "qc", sample + ".validate_cram_report.txt")
            )
        if opt("cross_check_fingerprints", False) and ref_optional("haplotype_database_file"):
            outputs.append(
                sample_path(sample, "qc", sample + ".cross_check_fingerprints.txt")
            )
        if opt("check_contamination", False):
            outputs.append(contamination_file(sample))
    return outputs
