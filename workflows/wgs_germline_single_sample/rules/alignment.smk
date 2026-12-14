rule sam_to_fastq_bwa_mem_mba:
    """
    将 单个uBAM 转换为 FASTQ 并执行比对、合并元信息
    """
    input:
        ubam=u_path("{sample}", "{unit}"),
        ref_fasta=ref("ref_fasta"),
        ref_alt=ref("ref_alt"),
        ref_amb=ref("ref_amb"),
        ref_ann=ref("ref_ann"),
        ref_bwt=ref("ref_bwt"),
        ref_pac=ref("ref_pac"),
        ref_sa=ref("ref_sa"),
    output:
        bam=aln_bam("{sample}", "{unit}"),
        log=aln_log("{sample}", "{unit}"),
    log:
        sample_path("{sample}", "logs", "sam_to_fastq_bwa_mem_mba", "unit_{unit}.log")
    threads: int(opt("alignment_threads", 8))
    params:
        compression_level=opt("compression_level", 2),
        unmap_contaminant_reads=opt("unmap_contaminant_reads", True),
        allow_empty_ref_alt=opt("allow_empty_ref_alt", False),
        hard_clip_reads = opt("hard_clip_reads", False),
    container:
        cont("bwa")
    wrapper:
        wrap("bwa/sam_to_fastq_and_bwa_mem_and_mba/1.0.2")


rule collect_unsorted_readgroup_metrics:
    """
    统计比对后 RG-BAM 的QC信息
    """
    input:
        bam=aln_bam("{sample}", "{unit}"),
    output:
        sample_path("{sample}", "qc", "unit_{unit}.unsorted.base_distribution_by_cycle.pdf"),
        sample_path("{sample}", "qc", "unit_{unit}.unsorted.base_distribution_by_cycle_metrics"),
        sample_path("{sample}", "qc", "unit_{unit}.unsorted.insert_size_histogram.pdf"),
        sample_path("{sample}", "qc", "unit_{unit}.unsorted.insert_size_metrics"),
        sample_path("{sample}", "qc", "unit_{unit}.unsorted.quality_by_cycle.pdf"),
        sample_path("{sample}", "qc", "unit_{unit}.unsorted.quality_by_cycle_metrics"),
        sample_path("{sample}", "qc", "unit_{unit}.unsorted.quality_distribution.pdf"),
        sample_path("{sample}", "qc", "unit_{unit}.unsorted.quality_distribution_metrics"),
    log:
        sample_path("{sample}", "logs", "collect_unsorted_readgroup_metrics", "unit_{unit}.log")
    params:
        output_prefix=lambda wildcards: sample_path(
            wildcards.sample, "qc", "unit_%s.unsorted" % wildcards.unit
        ),
        programs=[
            "CollectBaseDistributionByCycle",
            "CollectInsertSizeMetrics",
            "MeanQualityByCycle",
            "QualityScoreDistribution",
        ],
        levels=["ALL_READS"],
        assume_sorted=True,
        collect_gc_bias_metrics=False,
    container:
        cont("picard")
    wrapper:
        wrap("picard/collect_multiple_metrics/2.26.10")


rule mark_duplicates:
    """
    合并 sample-bam 并标记冗余
    """
    input:
        bams=lambda wildcards: [
            aln_bam(wildcards.sample, unit) for unit in unit_ids(wildcards.sample)
        ],
    output:
        bam=sample_path("{sample}", "aligned", "{sample}.duplicates_marked.bam"),
        metrics=sample_path("{sample}", "qc", "{sample}.duplicate_metrics.txt"),
    log:
        sample_path("{sample}", "logs", "mark_duplicates.log")
    params:
        compression_level=opt("compression_level", 2),
    container:
        cont("picard")
    wrapper:
        wrap("picard/mark_duplicates/2.26.10")


rule sort_sam:
    """
    排序 BAM
    """
    input:
        bam=sample_path("{sample}", "aligned", "{sample}.duplicates_marked.bam"),
    output:
        bam=sorted_bam("{sample}"),
        bai=sorted_index("{sample}"),
        md5=sorted_bam("{sample}") + ".md5",
    log:
        sample_path("{sample}", "logs", "sort_sam.log")
    params:
        compression_level=opt("compression_level", 2),
    container:
        cont("picard")
    wrapper:
        wrap("picard/sort_sam/2.26.10")


rule select_final_bam:
    """
    根据是否进行 BQSR（分块、不分块）汇总 BAM 文件
    """
    input:
        final_bam_source,
    output:
        bam=final_bam("{sample}"),
        bai=final_index("{sample}"),
    log:
        sample_path("{sample}", "logs", "select_final_bam.log")
    shell:
        """
        exec > {log:q} 2>&1
        ln -sf {input[0]:q} {output.bam:q} && ln -sf {input[1]:q} {output.bai:q}
        """
