if opt("cross_check_fingerprints", False) and ref_optional("haplotype_database_file"):
    rule cross_check_fingerprints:
        """
        交叉验证指纹
        """
        input:
            bams=lambda wildcards: [
                aln_bam(wildcards.sample, unit) for unit in unit_ids(wildcards.sample)
            ],
            haplotype_database=ref("haplotype_database_file"),
        output:
            metrics=os.path.join(OUT, "qc", "{sample}", "{sample}.cross_check_fingerprints.txt"),
        params:
            lod_threshold=-20.0,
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
            ud=ref("contamination_sites_ud"),
            bed=ref("contamination_sites_bed"),
            mu=ref("contamination_sites_mu"),
        output:
            selfsm=os.path.join(OUT, "qc", "{sample}", "{sample}.selfSM"),
            contamination=contamination_file("{sample}"),
        params:
            output_prefix=lambda wildcards: os.path.join(
                OUT, "qc", wildcards.sample, wildcards.sample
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
        os.path.join(OUT, "qc", "{sample}", "{sample}.read_group.alignment_summary_metrics"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.read_group.gc_bias.detail_metrics"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.read_group.gc_bias.pdf"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.read_group.gc_bias.summary_metrics"),
    params:
        output_prefix=lambda wildcards: os.path.join(
            OUT, "qc", wildcards.sample, wildcards.sample + ".read_group"
        ),
        programs=["CollectAlignmentSummaryMetrics"],
        levels=["READ_GROUP"],
        assume_sorted=True,
        collect_gc_bias_metrics=opt("collect_gc_bias_metrics", True),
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
        os.path.join(OUT, "qc", "{sample}", "{sample}.aggregation.alignment_summary_metrics"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.aggregation.bait_bias_detail_metrics"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.aggregation.bait_bias_summary_metrics"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.aggregation.gc_bias.detail_metrics"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.aggregation.gc_bias.pdf"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.aggregation.gc_bias.summary_metrics"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.aggregation.insert_size_histogram.pdf"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.aggregation.insert_size_metrics"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.aggregation.pre_adapter_detail_metrics"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.aggregation.pre_adapter_summary_metrics"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.aggregation.quality_distribution.pdf"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.aggregation.quality_distribution_metrics"),
        os.path.join(OUT, "qc", "{sample}", "{sample}.aggregation.error_summary_metrics"),
    params:
        output_prefix=lambda wildcards: os.path.join(
            OUT, "qc", wildcards.sample, wildcards.sample + ".aggregation"
        ),
        programs=[
            "CollectAlignmentSummaryMetrics",
            "CollectInsertSizeMetrics",
            "CollectSequencingArtifactMetrics",
            "QualityScoreDistribution",
        ],
        levels=["SAMPLE", "LIBRARY"],
        assume_sorted=True,
        collect_gc_bias_metrics=opt("collect_gc_bias_metrics", True),
    container:
        cont("picard")
    wrapper:
        wrap("picard/collect_multiple_metrics/2.26.10")


rule calculate_read_group_checksum:
    """
    计算 RG 级别的校验和
    """
    input:
        bam=final_bam("{sample}"),
    output:
        checksum=os.path.join(OUT, "qc", "{sample}", "{sample}.read_group_checksum.md5"),
    container:
        cont("picard")
    wrapper:
        wrap("picard/calculate_read_group_checksum/2.26.10")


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
        metrics=os.path.join(OUT, "qc", "{sample}", "{sample}.wgs_metrics"),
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
        metrics=os.path.join(OUT, "qc", "{sample}", "{sample}.raw_wgs_metrics"),
    params:
        command="CollectRawWgsMetrics",
        read_length=opt("read_length", 250),
    container:
        cont("picard")
    wrapper:
        wrap("picard/collect_wgs_metrics/2.26.10")
