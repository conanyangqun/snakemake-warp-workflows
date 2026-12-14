from typing import Any


def selected_ubam_source(wildcards: Any) -> str:
    """返回导入或 FASTQ 转换得到的当前输入单元 uBAM 路径。

    Args:
        wildcards (Any): Snakemake wildcards 对象，需包含 ``sample`` 与 ``unit``。

    Returns:
        str: 位于 ``ubam/imported`` 或 ``ubam/from_fastq`` 下的 uBAM 绝对路径。

    Raises:
        KeyError: 样本或单元编号不存在时抛出。
    """
    spec = unit_spec(wildcards)
    directory = "imported" if spec["type"] == "ubam" else "from_fastq"
    return sample_path(
        wildcards.sample, "ubam", directory, "unit_%s.u.bam" % wildcards.unit
    )


rule import_ubam:
    """
    将 uBAM 文件链接到输出目录
    """
    input:
        source=lambda wildcards: unit_spec(wildcards)["path"],
    output:
        ubam=sample_path("{sample}", "ubam", "imported", "unit_{unit}.u.bam"),
    log:
        sample_path("{sample}", "logs", "import_ubam", "unit_{unit}.log")
    shell:
        """
        exec > {log:q} 2>&1
        ln -sf {input.source:q} {output.ubam:q}
        """


rule fastq_to_ubam:
    """
    将 FASTQ 文件转换为 uBAM文件
    """
    input:
        fq1=lambda wildcards: unit_spec(wildcards)["fq1"],
        fq2=lambda wildcards: unit_spec(wildcards)["fq2"] or [],
    output:
        ubam=sample_path("{sample}", "ubam", "from_fastq", "unit_{unit}.u.bam"),
    log:
        sample_path("{sample}", "logs", "fastq_to_ubam", "unit_{unit}.log")
    params:
        sample=lambda wildcards: unit_spec(wildcards)["sample_name"],
        library=lambda wildcards: unit_spec(wildcards)["library"],
        platform_unit=lambda wildcards: unit_spec(wildcards)["platform_unit"],
        platform=lambda wildcards: unit_spec(wildcards)["platform"],
        rg_id=lambda wildcards: unit_spec(wildcards)["rg_id"],
    container:
        cont("picard")
    wrapper:
        wrap("picard/fastq_to_sam/2.26.10")


rule select_ubam:
    """
    协调规则：将 uBAM 输入或 FASTQ转换的 uBAM 统一输出到一个 uBAM
    """
    input:
        source=selected_ubam_source,
    output:
        ubam=u_path("{sample}", "{unit}"),
    log:
        sample_path("{sample}", "logs", "select_ubam", "unit_{unit}.log")
    shell:
        """
        exec > {log:q} 2>&1
        ln -sf {input.source:q} {output.ubam:q}
        """


rule collect_quality_yield_metrics:
    """
    统计原始数据的QC指标
    """
    input:
        bam=u_path("{sample}", "{unit}"),
    output:
        metrics=sample_path("{sample}", "qc", "unit_{unit}.quality_yield_metrics.txt"),
    log:
        sample_path("{sample}", "logs", "collect_quality_yield_metrics", "unit_{unit}.log")
    container:
        cont("picard")
    wrapper:
        wrap("picard/collect_quality_yield_metrics/2.26.10")
