from typing import Any, List


def hc_interval_indexes(sample: str) -> List[str]:
    """返回变异检测分片的编号列表，编号由 checkpoint 结果决定。

    Args:
        sample (str): 样本 ID，用于定位 ``scatter_calling_intervals`` checkpoint 输出。

    Returns:
        List[str]: 分片编号字符串列表；未启用 scatter 时为 ``["1"]``。
    """
    if HC_SCATTER == 1:
        return ["1"]
    checkpoint_result = checkpoints.scatter_calling_intervals.get(sample=sample)
    pattern = os.path.join(checkpoint_result.output[0], "interval_*.interval_list")
    return [str(index + 1) for index in range(len(glob.glob(pattern)))]


def hc_interval_input(wildcards: Any) -> str:
    """返回当前分片对应的 interval_list 路径。

    Args:
        wildcards (Any): Snakemake wildcards 对象，需包含 ``sample`` 与 ``i``。

    Returns:
        str: 当前分片的 interval_list 绝对路径。

    Raises:
        IndexError: 分片编号超出 checkpoint 输出文件数量时抛出。
    """
    if HC_SCATTER == 1:
        return os.path.join(
            OUT, "intervals", wildcards.sample, "scatter", "interval_1.interval_list"
        )
    checkpoint_result = checkpoints.scatter_calling_intervals.get(sample=wildcards.sample)
    pattern = os.path.join(checkpoint_result.output[0], "interval_*.interval_list")
    return sorted(glob.glob(pattern))[int(wildcards.i) - 1]


def hc_vcfs_input(wildcards: Any) -> List[str]:
    """返回样本所有变异检测分片的 GVCF 路径列表。

    Args:
        wildcards (Any): Snakemake wildcards 对象，需包含 ``sample``。

    Returns:
        List[str]: 按分片编号排序的 GVCF 绝对路径列表，供 MergeVCFs 汇总。
    """
    return [hc_vcf(wildcards.sample, index) for index in hc_interval_indexes(wildcards.sample)]


if HC_SCATTER > 1:
    # 分块检出变异
    checkpoint scatter_calling_intervals:
        input:
            intervals=ref("calling_interval_list"),
        output:
            directory(os.path.join(OUT, "intervals", "{sample}", "scatter")),
        params:
            scatter_count=HC_SCATTER,
            break_bands_at_multiples_of=opt("break_bands_at_multiples_of", 100000),
        container:
            cont("picard_python")
        wrapper:
            wrap("utils/scatter_interval_list/2.26.10")
else:
    # 单次检出变异
    rule scatter_calling_intervals:
        input:
            intervals=ref("calling_interval_list"),
        output:
            os.path.join(OUT, "intervals", "{sample}", "scatter", "interval_1.interval_list"),
        shell:
            "ln -sf {input.intervals:q} {output:q}"


rule haplotype_caller:
    """
    HC检出变异
    """
    input:
        bam=final_bam("{sample}"),
        bai=final_index("{sample}"),
        ref_fasta=ref("ref_fasta"),
        intervals=hc_interval_input,
    output:
        vcf=hc_vcf("{sample}", "{i}"),
        index=hc_vcf("{sample}", "{i}") + ".tbi",
    params:
        contamination=contamination_value, # 来自于污染检测
    container:
        cont("gatk")
    wrapper:
        wrap("gatk/haplotype_caller/4.6.1.0")


rule merge_vcfs:
    """
    合并所有的GVCFs
    """
    input:
        vcfs=hc_vcfs_input,
    output:
        vcf=merged_vcf("{sample}"),
        index=merged_vcf("{sample}") + ".tbi",
    container:
        cont("picard")
    wrapper:
        wrap("picard/merge_vcfs/2.26.10")

# 是否执行GVCF的reblock
if REBLOCK:
    rule reblock_gvcf:
        """
        对GCVF进行reblocking
        """
        input:
            vcf=merged_vcf("{sample}"),
            index=merged_vcf("{sample}") + ".tbi",
            ref_fasta=ref("ref_fasta"),
        output:
            vcf=reblocked_vcf("{sample}"),
            index=reblocked_vcf("{sample}") + ".tbi",
        container:
            cont("gatk")
        wrapper:
            wrap("gatk/reblock_gvcf/4.6.1.0")


rule select_final_vcf:
    """
    选择最终的GVCF文件（reblock 或 未reblock）
    """
    input:
        final_vcf_source,
    output:
        vcf=final_vcf("{sample}"),
        index=final_vcf("{sample}") + ".tbi",
    shell:
        "ln -sf {input[0]:q} {output.vcf:q} && ln -sf {input[1]:q} {output.index:q}"

# 是否验证VCF
if opt("validate_vcf", True):
    rule validate_variants:
        """
        验证VCF文件
        """
        input:
            vcf=final_vcf("{sample}"),
            index=final_vcf("{sample}") + ".tbi",
            ref_fasta=ref("ref_fasta"),
            calling_intervals=ref("calling_interval_list"),
            dbsnp=ref("dbsnp_vcf"),
        output:
            marker=os.path.join(OUT, "qc", "{sample}", "{sample}.validate_variants.passed"),
        params:
            extra_args="--no-overlaps" if REBLOCK else "",
        container:
            cont("gatk")
        wrapper:
            wrap("gatk/validate_variants/4.6.1.0")


rule collect_variant_calling_metrics:
    """
    收集变异的QC指标
    """
    input:
        vcf=final_vcf("{sample}"),
        index=final_vcf("{sample}") + ".tbi",
        dbsnp=ref("dbsnp_vcf"),
        ref_dict=ref("ref_dict"),
        evaluation_intervals=ref("evaluation_interval_list"),
    output:
        summary=os.path.join(OUT, "qc", "{sample}", "{sample}.variant_calling_summary_metrics"),
        detail=os.path.join(OUT, "qc", "{sample}", "{sample}.variant_calling_detail_metrics"),
    params:
        output_prefix=lambda wildcards: os.path.join(OUT, "qc", wildcards.sample, wildcards.sample),
        is_gvcf=True,
    container:
        cont("picard")
    wrapper:
        wrap("picard/collect_variant_calling_metrics/2.26.10")
