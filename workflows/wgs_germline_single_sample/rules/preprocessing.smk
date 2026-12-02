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
    return os.path.join(
        OUT, "ubam", directory, wildcards.sample, "unit_%s.u.bam" % wildcards.unit
    )


rule import_ubam:
    """
    将 uBAM 文件链接到输出目录
    """
    input:
        source=lambda wildcards: unit_spec(wildcards)["path"],
    output:
        ubam=os.path.join(OUT, "ubam", "imported", "{sample}", "unit_{unit}.u.bam"),
    shell:
        "ln -sf {input.source:q} {output.ubam:q}"


rule fastq_to_ubam:
    """
    将 FASTQ 文件转换为 uBAM文件
    """
    input:
        fq1=lambda wildcards: unit_spec(wildcards)["fq1"],
        fq2=lambda wildcards: unit_spec(wildcards)["fq2"] or [],
    output:
        ubam=os.path.join(OUT, "ubam", "from_fastq", "{sample}", "unit_{unit}.u.bam"),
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
    shell:
        "ln -sf {input.source:q} {output.ubam:q}"


rule collect_quality_yield_metrics:
    """
    统计原始数据的QC指标
    """
    input:
        bam=u_path("{sample}", "{unit}"),
    output:
        metrics=os.path.join(OUT, "qc", "{sample}", "unit_{unit}.quality_yield_metrics.txt"),
    container:
        cont("picard")
    wrapper:
        wrap("picard/collect_quality_yield_metrics/2.26.10")
