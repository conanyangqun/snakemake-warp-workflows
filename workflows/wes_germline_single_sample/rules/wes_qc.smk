from typing import Any, List


# TODO: 考虑合并此处与WGS流程中common.smk中的函数
# 根据导入顺序，覆盖WGS中的同名函数
def contamination_resources(wildcards: Any) -> List[str]:
    """
    覆盖 WGS 的污染资源函数，按 target interval 子集化后使用。
    """
    if not subset_contamination(""):
        # WGS
        return [
            ref("contamination_sites_ud"),
            ref("contamination_sites_bed"),
            ref("contamination_sites_mu"),
        ]
    
    # WES
    prefix = subset_contamination_prefix(wildcards.sample)
    return [prefix + ".dat.UD", prefix + ".dat.bed", prefix + ".dat.mu"]


# WES 的污染估计资源先按 target interval 裁剪
# 不启用子集化时直接跳过。
if subset_contamination(""):
    rule subset_contamination_resources:
        """
        按 target interval 裁剪 VerifyBamID 的 UD/bed/mu 资源。
        """
        input:
            ud=ref("contamination_sites_ud"),
            bed=ref("contamination_sites_bed"),
            mu=ref("contamination_sites_mu"),
            target_intervals=wes_ref("target_interval_list"),
        output:
            ud=subset_contamination_prefix("{sample}") + ".dat.UD",
            bed=subset_contamination_prefix("{sample}") + ".dat.bed",
            mu=subset_contamination_prefix("{sample}") + ".dat.mu",
        log:
            sample_path("{sample}", "logs", "subset_contamination_resources.log")
        container:
            cont("bedtools")
        wrapper:
            wrap("bedtools/subset_contamination_resources/2.27.1")


# WES 用 CollectHsMetrics 替代 WGS 的 CollectWgsMetrics/CollectRawWgsMetrics。
rule collect_hs_metrics:
    """计算杂交捕获（WES）特异的 QC 指标。"""
    input:
        bam=final_bam("{sample}"),
        bai=final_index("{sample}"),
        ref_fasta=ref("ref_fasta"),
        bait_intervals=wes_ref("bait_interval_list"),
        target_intervals=wes_ref("target_interval_list"),
    output:
        metrics=hs_metrics_path("{sample}"),
    log:
        sample_path("{sample}", "logs", "collect_hs_metrics.log")
    container:
        cont("picard")
    wrapper:
        wrap("picard/collect_hs_metrics/2.26.10")
