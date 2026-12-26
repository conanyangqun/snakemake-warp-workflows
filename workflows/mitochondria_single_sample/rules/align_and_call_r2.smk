"""Step4：比对到个性化自参考（含偏移自参考）并执行 Round 2 变异检出。"""

from typing import Any


def p(wildcards: Any):
    """返回当前样本的各阶段文件路径映射。"""
    return stage_paths(wildcards.sample)


rule align_to_mt_reg_shifted_and_metrics:
    """
    将 uBAM 分别比对到自参考与偏移自参考，去重、排序并统计覆盖度
    """
    input:
        input_bam=lambda w: p(w)["subset_unmapped_bam"],
        mt=lambda w: p(w)["mt_self"],
        mt_index=lambda w: p(w)["mt_self_index"],
        mt_dict=lambda w: p(w)["mt_self_dict"],
        mt_cat=lambda w: p(w)["mt_andNuc_self"],
        mt_cat_index=lambda w: p(w)["mt_andNuc_self_index"],
        mt_cat_dict=lambda w: p(w)["mt_andNuc_self_dict"],
        mt_shifted=lambda w: p(w)["mt_shifted_self"],
        mt_shifted_index=lambda w: p(w)["mt_shifted_self_index"],
        mt_shifted_dict=lambda w: p(w)["mt_shifted_self_dict"],
        mt_shifted_cat=lambda w: p(w)["mt_andNuc_shifted_self"],
        mt_shifted_cat_index=lambda w: p(w)["mt_andNuc_shifted_self_index"],
        mt_shifted_cat_dict=lambda w: p(w)["mt_andNuc_shifted_self_dict"],
        mt_interval_list=lambda w: p(w)["mt_interval_list_self"],
    output:
        directory(align_r2_out("{sample}")),
        outp_many(
            "mt_aligned_bam", "mt_aligned_bai",
            "shifted_mt_aligned_bam", "shifted_mt_aligned_bai",
            "nuc_and_mt_aligned_bam", "nuc_and_mt_aligned_bai",
            "nuc_and_shifted_mt_aligned_bam", "nuc_and_shifted_mt_aligned_bai",
        ),
        duplicate_metrics=outp("r2_duplicate_metrics"),
        wgs_metrics=outp("r2_wgs_metrics"),
        theoretical_sensitivity=outp("r2_theoretical_sensitivity"),
        mean_coverage=outp("r2_mean_coverage"),
        median_coverage=outp("r2_median_coverage"),
    log:
        log_path("{sample}", "align_to_mt_reg_shifted_and_metrics.log")
    threads: int(opt("n_cpu_bwa", 2))
    params:
        sample_base_name=lambda w: SAMPLES[w.sample]["sample_name"],
        suffix=".self.ref",
        read_length=int(opt("max_read_length", 151)),
        coverage_cap=int(opt("coverage_cap", 100000)),
        n_cpu=int(opt("n_cpu_bwa", 2)),
        qc_dir=lambda w: sample_path(w.sample, "qc"),
    container:
        cont("genomes_cloud")
    wrapper:
        wrap("genomes_in_the_cloud/align_to_mt_reg_shifted_and_metrics/2.4.2")


rule call_mt_and_shifted:
    """
    Round 2 在非控制区与偏移控制区分别执行 Mutect2 检出
    """
    input:
        input_bam=lambda w: p(w)["mt_aligned_bam"],
        input_bai=lambda w: p(w)["mt_aligned_bai"],
        mt_self=lambda w: p(w)["mt_self"],
        mt_self_index=lambda w: p(w)["mt_self_index"],
        mt_self_dict=lambda w: p(w)["mt_self_dict"],
        mt_interval_list=lambda w: p(w)["non_control_interval_self"],
        force_call_vcf=lambda w: p(w)["force_call_vcf"],
        force_call_vcf_idx=lambda w: p(w)["force_call_vcf_idx"],
        shifted_input_bam=lambda w: p(w)["shifted_mt_aligned_bam"],
        shifted_input_bai=lambda w: p(w)["shifted_mt_aligned_bai"],
        shifted_mt_self=lambda w: p(w)["mt_shifted_self"],
        shifted_mt_self_index=lambda w: p(w)["mt_shifted_self_index"],
        shifted_mt_self_dict=lambda w: p(w)["mt_shifted_self_dict"],
        shifted_mt_interval_list=lambda w: p(w)["control_shifted_self"],
        shifted_force_call_vcf=lambda w: p(w)["force_call_vcf_shifted"],
        shifted_force_call_vcf_idx=lambda w: p(w)["force_call_vcf_shifted_idx"],
        mean_coverage_file=lambda w: p(w)["r2_mean_coverage"],
    output:
        raw_vcf=outp("r2_raw_vcf"),
        raw_vcf_idx=outp("r2_raw_vcf_idx"),
        stats=outp("r2_stats"),
        shifted_raw_vcf=outp("r2_shifted_raw_vcf"),
        shifted_raw_vcf_idx=outp("r2_shifted_raw_vcf_idx"),
        shifted_stats=outp("r2_shifted_stats"),
        bamout=outp("r2_bamout"),
        shifted_bamout=outp("r2_shifted_bamout"),
    log:
        log_path("{sample}", "call_mt_and_shifted.log")
    params:
        sample_base_name=lambda w: SAMPLES[w.sample]["sample_name"],
        suffix=".self.ref",
        m2_extra_args=opt("m2_extra_args", ""),
        shifted_m2_extra_args=opt("m2_extra_args", ""),
        max_reads_per_alignment_start=75,
        compress=flag("compress_output_vcf", False),
        make_bamout=False,
    container:
        cont("gatk")
    wrapper:
        wrap("gatk/call_mt_and_shifted/4.2.6.0")


rule liftover_combine_merge_filter_contam_split:
    """
    将偏移控制区 VCF 回提并与非控制区合并、过滤污染、拆分多等位位点
    """
    input:
        mt_self=lambda w: p(w)["mt_self"],
        mt_self_index=lambda w: p(w)["mt_self_index"],
        mt_self_dict=lambda w: p(w)["mt_self_dict"],
        shifted_vcf=lambda w: p(w)["r2_shifted_raw_vcf"],
        shifted_vcf_idx=lambda w: p(w)["r2_shifted_raw_vcf_idx"],
        non_shifted_vcf=lambda w: p(w)["r2_raw_vcf"],
        non_shifted_vcf_idx=lambda w: p(w)["r2_raw_vcf_idx"],
        shifted_stats=lambda w: p(w)["r2_shifted_stats"],
        non_shifted_stats=lambda w: p(w)["r2_stats"],
        shift_back_chain=lambda w: p(w)["shift_back_chain"],
        blacklisted_sites=lambda w: p(w)["blacklisted_sites_self"],
        blacklisted_sites_index=lambda w: p(w)["blacklisted_sites_index_self"],
        has_contamination=lambda w: p(w)["r1_has_contamination"],
        mean_het_major=lambda w: p(w)["r1_mean_het_major"],
        mean_het_minor=lambda w: p(w)["r1_mean_het_minor"],
    output:
        filtered_vcf=outp("r2_vcf"),
        filtered_vcf_idx=outp("r2_vcf_idx"),
        split_vcf=outp("r2_split_vcf"),
        split_vcf_index=outp("r2_split_vcf_idx"),
        contamination=outp("r2_contamination"),
        number_failed=outp("r2_number_failed"),
    log:
        log_path("{sample}", "liftover_combine_merge_filter_contam_split.log")
    params:
        sample_base_name=lambda w: SAMPLES[w.sample]["sample_name"],
        suffix=".self.ref",
        verifyBamID=opt("verifyBamID", None),
        m2_extra_filtering_args=opt("m2_filter_extra_args", ""),
        max_alt_allele_count=4,
        vaf_filter_threshold=opt("vaf_filter_threshold", None),
        f_score_beta=opt("f_score_beta", None),
        compress=flag("compress_output_vcf", False),
    container:
        cont("gatk")
    wrapper:
        wrap("gatk/liftover_combine_merge_filter_contam_split/4.2.6.0")
