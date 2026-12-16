"""
WES 特有的配置、路径与资源函数。
通用的路径解析、样本表解析和 (g)VCF 逻辑来自
``../wgs_germline_single_sample/rules/common.smk``；本文件只补充 WES 的
target/bait interval list、污染资源子集化以及 CollectHsMetrics 输出。
"""

from typing import Any, List


def wes_ref(key: str):
    """
    返回 WES 参考资源路径（先按运行目录，再回退到流程目录）。
    """
    value = config.get("wes_references", {}).get(key)
    return resolve(value, REF_DIR)
    # return resolve_fallback(value, RUNDIR, WORKFLOW_DIR)


def wes_opt(key: str, default: Any = None) -> Any:
    """
    读取 ``wes_options`` 中的 WES 特有选项。
    """
    return config.get("wes_options", {}).get(key, default)


def wes_flag(key: str, default: bool = False) -> bool:
    """
    把 ``wes_options`` 中的开关解析为布尔值。
    """
    value = wes_opt(key, default)
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"1", "true", "yes", "y", "on"}


def subset_contamination(prefix: str) -> bool:
    """
    是否按 target interval 子集化污染估计资源。
    """
    return wes_flag("subset_contamination_resources", True)


def subset_contamination_prefix(sample: str) -> str:
    """
    返回样本污染资源子集化结果的公共前缀。
    """
    return sample_path(sample, "qc", sample + ".contamination")


def subset_contamination_source(key: str):
    """
    返回污染资源文件的来源路径，子集化时指向本步结果。
    """
    if not subset_contamination(""):
        return ref(key)
    
    # 取子集
    # <sample>/qc/<sample>.contamination.dat.UD/bed/mu
    return subset_contamination_prefix("{sample}") + ".dat." + {
        "contamination_sites_ud": "UD",
        "contamination_sites_bed": "bed",
        "contamination_sites_mu": "mu",
    }[key]


def hs_metrics_path(sample: str) -> str:
    """
    返回样本 CollectHsMetrics 输出路径。
    """
    return sample_path(sample, "qc", sample + ".hybrid_selection_metrics.txt")


def wes_quality_outputs(sample: str) -> List[str]:
    """
    返回每个样本必须生成的 WES 特异 QC 输出。
    """
    outputs = [hs_metrics_path(sample)]
    if subset_contamination(""):
        outputs.extend(
            subset_contamination_prefix(sample) + ".dat." + suffix
            for suffix in ("UD", "bed", "mu")
        )
    return outputs
