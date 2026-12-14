from typing import Any, List


def bqsr_group_ids(sample: str) -> List[str]:
    """返回 BQSR 分组编号列表；未启用分块时返回单一分组。

    Args:
        sample (str): 样本 ID，用于定位 ``create_sequence_grouping`` checkpoint 输出。

    Returns:
        List[str]: 分组编号字符串列表；未启用分块时为 ``["1"]``。

    Raises:
        OSError: checkpoint 生成的分组文件无法读取时抛出。
    """
    if not BQSR_SCATTER:
        return ["1"]
    checkpoint_result = checkpoints.create_sequence_grouping.get(sample=sample)
    with open(checkpoint_result.output[0]) as handle:
        return [str(index + 1) for index, line in enumerate(handle) if line.strip()]


def bqsr_intervals(wildcards: Any, with_unmapped: bool = False) -> List[str]:
    """返回当前 BQSR 分组使用的区间列表，可选择包含未比对 reads。

    Args:
        wildcards (Any): Snakemake wildcards 对象，需包含 ``sample`` 与 ``g``。
        with_unmapped (bool): 为 True 时读取含 ``unmapped`` 的分组文件，供
            ApplyBQSR 使用；为 False 时供 BaseRecalibrator 使用。

    Returns:
        List[str]: 当前分组的区间字符串列表；未启用分块时返回 calling interval list 路径。

    Raises:
        IndexError: 分组编号超出 checkpoint 输出行数时抛出。
        OSError: 分组文件无法读取时抛出。
    """
    if not BQSR_SCATTER:
        return [ref("calling_interval_list")]
    checkpoint_result = checkpoints.create_sequence_grouping.get(sample=wildcards.sample)
    path = checkpoint_result.output[1] if with_unmapped else checkpoint_result.output[0]
    with open(path) as handle:
        lines = [line.strip() for line in handle if line.strip()]
    return lines[int(wildcards.g) - 1].split("\t")


if opt("perform_bqsr", True):
    if BQSR_SCATTER:
        # BQSR分块
        checkpoint create_sequence_grouping:
            """
            创建BQSR分组文件
            """
            input:
                ref_dict=ref("ref_dict"),
            output:
                grouping=sample_path("{sample}", "bqsr", "sequence_grouping.txt"),
                grouping_with_unmapped=sample_path(
                    "{sample}", "bqsr", "sequence_grouping_with_unmapped.txt"
                ),
            log:
                sample_path("{sample}", "logs", "create_sequence_grouping.log")
            container:
                cont("python")
            wrapper:
                wrap("utils/create_sequence_grouping/3.9")

        rule base_recalibrator:
            """
            在分块文件上执行BQSR
            """
            input:
                bam=sorted_bam("{sample}"),
                bai=sorted_index("{sample}"),
                ref_fasta=ref("ref_fasta"),
                known_sites=known_sites_input,
            output:
                report=sample_path("{sample}", "bqsr", "group_{g}.recal.table"),
            log:
                sample_path("{sample}", "logs", "base_recalibrator", "group_{g}.log")
            params:
                intervals=lambda wildcards: bqsr_intervals(wildcards),
            container:
                cont("gatk_bqsr")
            wrapper:
                wrap("gatk/base_recalibrator/4.3.0.0")

        rule gather_bqsr_reports:
            """
            合并所有BQSR分块结果
            """
            input:
                reports=lambda wildcards: [
                    sample_path(wildcards.sample, "bqsr", "group_%s.recal.table" % group)
                    for group in bqsr_group_ids(wildcards.sample)
                ],
            output:
                report=recal_table("{sample}"),
            log:
                sample_path("{sample}", "logs", "gather_bqsr_reports.log")
            container:
                cont("gatk_bqsr")
            wrapper:
                wrap("gatk/gather_bqsr_reports/4.3.0.0")

        rule apply_bqsr:
            """
            分块执行BQSR
            """
            input:
                bam=sorted_bam("{sample}"),
                bai=sorted_index("{sample}"),
                ref_fasta=ref("ref_fasta"),
                recal_table=recal_table("{sample}"),
            output:
                bam=sample_path("{sample}", "bqsr", "group_{g}.recalibrated.bam"),
                bai=sample_path("{sample}", "bqsr", "group_{g}.recalibrated.bai"),
                md5=sample_path("{sample}", "bqsr", "group_{g}.recalibrated.bam.md5"),
            log:
                sample_path("{sample}", "logs", "apply_bqsr", "group_{g}.log")
            params:
                intervals=lambda wildcards: bqsr_intervals(wildcards, with_unmapped=True),
                bin_base_qualities = True,
            container:
                cont("gatk_bqsr")
            wrapper:
                wrap("gatk/apply_bqsr/4.3.0.0")

        rule gather_bqsr_bams:
            """
            合并所有BQSR校正后的BAM
            """
            input:
                bams=lambda wildcards: [
                    sample_path(
                        wildcards.sample, "bqsr", "group_%s.recalibrated.bam" % group
                    )
                    for group in bqsr_group_ids(wildcards.sample)
                ],
            output:
                bam=gather_bam("{sample}"),
                bai=index_of(gather_bam("{sample}")),
                md5=gather_bam("{sample}") + ".md5",
            log:
                sample_path("{sample}", "logs", "gather_bqsr_bams.log")
            params:
                compression_level=opt("compression_level", 2),
            container:
                cont("picard")
            wrapper:
                wrap("picard/gather_bam_files/2.26.10")

    else:
        # BQSR不分块
        rule base_recalibrator:
            """
            创建BQSR文件
            """
            input:
                bam=sorted_bam("{sample}"),
                bai=sorted_index("{sample}"),
                ref_fasta=ref("ref_fasta"),
                known_sites=known_sites_input,
            output:
                report=recal_table("{sample}"),
            log:
                sample_path("{sample}", "logs", "base_recalibrator.log")
            params:
                intervals=lambda wildcards: [ref("calling_interval_list")],
            container:
                cont("gatk_bqsr")
            wrapper:
                wrap("gatk/base_recalibrator/4.3.0.0")

        rule apply_bqsr:
            """
            应用BQSR文件
            """
            input:
                bam=sorted_bam("{sample}"),
                bai=sorted_index("{sample}"),
                ref_fasta=ref("ref_fasta"),
                recal_table=recal_table("{sample}"),
            output:
                bam=recal_bam("{sample}"),
                bai=index_of(recal_bam("{sample}")),
                md5=recal_bam("{sample}") + ".md5",
            log:
                sample_path("{sample}", "logs", "apply_bqsr.log")
            params:
                intervals=lambda wildcards: [ref("calling_interval_list")],
                bin_base_qualities = True,
            container:
                cont("gatk_bqsr")
            wrapper:
                wrap("gatk/apply_bqsr/4.3.0.0")
