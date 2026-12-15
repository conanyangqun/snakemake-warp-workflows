if opt("cross_check_fingerprints", False) and ref_optional("haplotype_database_file"):
    rule cross_check_fingerprints:
        """
        交叉验证指纹
        """
        input:
            bams = [sorted_bam("{sample}")],
            bais = [sorted_index("{sample}")],
            haplotype_database=ref("haplotype_database_file"),
        output:
            metrics=sample_path("{sample}", "qc", "{sample}.cross_check_fingerprints.txt"),
        log:
            sample_path("{sample}", "logs", "cross_check_fingerprints.log")
        params:
            lod_threshold=-20.0,
            cross_check_fingerprins_by="READGROUP",
        container:
            cont("picard")
        wrapper:
            wrap("picard/crosscheck_fingerprints/2.26.10")


if opt("check_contamination", False):
    rule check_contamination:
        """
        检查污染情况
        """
        input:
            bam=sorted_bam("{sample}"),
            bai=sorted_index("{sample}"),
            ref_fasta=ref("ref_fasta"),
            ud=lambda wildcards: contamination_resources(wildcards)[0],
            bed=lambda wildcards: contamination_resources(wildcards)[1],
            mu=lambda wildcards: contamination_resources(wildcards)[2],
        output:
            selfsm=sample_path("{sample}", "qc", "{sample}.selfSM"),
            contamination=contamination_file("{sample}"),
        log:
            sample_path("{sample}", "logs", "check_contamination.log")
        params:
            output_prefix=lambda wildcards: sample_path(
                wildcards.sample, "qc", wildcards.sample
            ),
            contamination_underestimation_factor=0.75,
            disable_sanity_check=opt("contamination_disable_sanity_check", False),
        container:
            cont("verify_bam_id")
        wrapper:
            wrap("verify_bam_id/check_contamination/1.0.1")


rule collect_readgroup_metrics:
    """
    计算 RG 级别的QC指标
    """
    input:
        bam=final_bam("{sample}"),
        bai=final_index("{sample}"),
        ref_fasta=ref("ref_fasta"),
    output:
        sample_path("{sample}", "qc", "{sample}.read_group.alignment_summary_metrics"),
        sample_path("{sample}", "qc", "{sample}.read_group.gc_bias.detail_metrics"),
        sample_path("{sample}", "qc", "{sample}.read_group.gc_bias.pdf"),
        sample_path("{sample}", "qc", "{sample}.read_group.gc_bias.summary_metrics"),
    log:
        sample_path("{sample}", "logs", "collect_readgroup_metrics.log")
    params:
        output_prefix=lambda wildcards: sample_path(
            wildcards.sample, "qc", wildcards.sample + ".read_group"
        ),
        programs=["CollectAlignmentSummaryMetrics"],
        levels=["READ_GROUP"],
        assume_sorted=True,
        collect_gc_bias_metrics=True,
    container:
        cont("picard")
    wrapper:
        wrap("picard/collect_multiple_metrics/2.26.10")


rule collect_aggregation_metrics:
    """
    计算样本级别的QC指标
    """
    input:
        bam=final_bam("{sample}"),
        bai=final_index("{sample}"),
        ref_fasta=ref("ref_fasta"),
    output:
        sample_path("{sample}", "qc", "{sample}.aggregation.alignment_summary_metrics"),
        sample_path("{sample}", "qc", "{sample}.aggregation.bait_bias_detail_metrics"),
        sample_path("{sample}", "qc", "{sample}.aggregation.bait_bias_summary_metrics"),
        sample_path("{sample}", "qc", "{sample}.aggregation.gc_bias.detail_metrics"),
        sample_path("{sample}", "qc", "{sample}.aggregation.gc_bias.pdf"),
        sample_path("{sample}", "qc", "{sample}.aggregation.gc_bias.summary_metrics"),
        sample_path("{sample}", "qc", "{sample}.aggregation.insert_size_histogram.pdf"),
        sample_path("{sample}", "qc", "{sample}.aggregation.insert_size_metrics"),
        sample_path("{sample}", "qc", "{sample}.aggregation.pre_adapter_detail_metrics"),
        sample_path("{sample}", "qc", "{sample}.aggregation.pre_adapter_summary_metrics"),
        sample_path("{sample}", "qc", "{sample}.aggregation.quality_distribution.pdf"),
        sample_path("{sample}", "qc", "{sample}.aggregation.quality_distribution_metrics"),
        sample_path("{sample}", "qc", "{sample}.aggregation.error_summary_metrics"),
    log:
        sample_path("{sample}", "logs", "collect_aggregation_metrics.log")
    params:
        output_prefix=lambda wildcards: sample_path(
            wildcards.sample, "qc", wildcards.sample + ".aggregation"
        ),
        programs=[
            "CollectAlignmentSummaryMetrics",
            "CollectInsertSizeMetrics",
            "CollectSequencingArtifactMetrics",
            "QualityScoreDistribution",
        ],
        levels=["SAMPLE", "LIBRARY"],
        assume_sorted=True,
        collect_gc_bias_metrics=True,
    container:
        cont("picard")
    wrapper:
        wrap("picard/collect_multiple_metrics/2.26.10")

# 若提供样本的指纹VCF文件，考虑校验指纹
# 对应WARP流程的QC.CheckFingerprintTask

rule calculate_read_group_checksum:
    """
    计算 RG 级别的校验和
    """
    input:
        bam=final_bam("{sample}"),
    output:
        checksum=sample_path("{sample}", "qc", "{sample}.read_group_checksum.md5"),
    log:
        sample_path("{sample}", "logs", "calculate_read_group_checksum.log")
    container:
        cont("picard")
    wrapper:
        wrap("picard/calculate_read_group_checksum/2.26.10")


# 这两个规则属于 WGS 专属 QC，依赖 wgs_coverage_interval_list。
# WES 复用本文件时不需要该区间；若不配置，Snakemake 会把 None 当成
# 非法 input，导致整个流程在解析阶段就报 RuleException。这里按配置
# 是否存在来定义规则，未配置时不生成规则及其输出要求。
if ref("wgs_coverage_interval_list"):
    rule collect_wgs_metrics:
        """
        计算 WGS 级别的QC指标
        """
        input:
            bam=final_bam("{sample}"),
            bai=final_index("{sample}"),
            ref_fasta=ref("ref_fasta"),
            intervals=ref("wgs_coverage_interval_list"),
        output:
            metrics=sample_path("{sample}", "qc", "{sample}.wgs_metrics"),
        log:
            sample_path("{sample}", "logs", "collect_wgs_metrics.log")
        params:
            command="CollectWgsMetrics",
            read_length=opt("read_length", 250),
        container:
            cont("picard")
        wrapper:
            wrap("picard/collect_wgs_metrics/2.26.10")

    rule collect_raw_wgs_metrics:
        """
        计算 WGS 级别的原始QC指标
        """
        input:
            bam=final_bam("{sample}"),
            bai=final_index("{sample}"),
            ref_fasta=ref("ref_fasta"),
            intervals=ref("wgs_coverage_interval_list"),
        output:
            metrics=sample_path("{sample}", "qc", "{sample}.raw_wgs_metrics"),
        log:
            sample_path("{sample}", "logs", "collect_raw_wgs_metrics.log")
        params:
            command="CollectRawWgsMetrics",
            read_length=opt("read_length", 250),
        container:
            cont("picard")
        wrapper:
            wrap("picard/collect_wgs_metrics/2.26.10")
