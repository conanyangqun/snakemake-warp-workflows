"""
根据 WGS rule all 的输出列表派生 WES 最终输出列表。
"""

from typing import Any, List


def wes_all_outputs() -> List[str]:
    """
    返回 rule all 使用的 WES 最终输出集合。
    """
    outputs: List[str] = []

    # 去除WGS QC文件
    remove = {
        sample_path(sample, "qc", sample + ".wgs_metrics")
        for sample in SAMPLE_IDS
    } | {
        sample_path(sample, "qc", sample + ".raw_wgs_metrics")
        for sample in SAMPLE_IDS
    }

    # 获取WGS所有输出文件
    for path in all_outputs():
        if path in remove:
            continue
        outputs.append(path)

    for sample in SAMPLE_IDS:
        outputs.extend(wes_quality_outputs(sample))
    return outputs
