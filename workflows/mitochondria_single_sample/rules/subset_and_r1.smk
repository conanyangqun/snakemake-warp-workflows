"""Step1（子集化与还原）与 Step2（Round 1 比对参考上的检出与污染估计）。"""

from typing import Any


def p(wildcards: Any):
    """返回当前样本的各阶段文件路径映射。"""
    return stage_paths(wildcards.sample)


rule subset_bam_to_chrm_and_revert:
    """
    将 WGS BAM/CRAM 子集化到 chrM 与 NUMT 区间，还原为 uBAM 并统计覆盖度
    """
    input:
        bam=lambda w: SAMPLES[w.sample]["bam"],
        bai=lambda w: SAMPLES[w.sample]["bai"],
        ref_fasta=ref("ref_fasta"),
        ref_fasta_index=ref("ref_fasta_index"),
        ref_dict=ref("ref_dict"),
        mt_interval_list=ref("mt_interval_list"),
        nuc_interval_list=ref("nuc_interval_list"),
    output:
        bam=lambda w: p(w)["subset_bam"],
        bai=lambda w: p(w)["subset_bai"],
        unmapped_bam=lambda w: p(w)["subset_unmapped_bam"],
        duplicate_metrics=lambda w: p(w)["subset_duplicate_metrics"],
        wgs_metrics=lambda w: p(w)["subset_wgs_metrics"],
        theoretical_sensitivity=lambda w: p(w)["subset_theoretical_sensitivity"],
        reads_dropped=lambda w: p(w)["reads_dropped"],
        mean_coverage=lambda w: p(w)["mean_coverage"],
        median_coverage=lambda w: p(w)["median_coverage"],
    log:
        log_path("{sample}", "subset_bam_to_chrm_and_revert.log")
    params:
        sample_name=lambda w: SAMPLES[w.sample]["sample_name"],
        mem=int(opt("printreads_mem", 4)),
        read_length=int(opt("max_read_length", 151)),
        coverage_cap=int(opt("coverage_cap", 100000)),
        skip_restore_hardclips=flag("skip_restore_hardclips", False),
        printreads_extra_args=opt("printreads_extra_args", ""),
        requester_pays_project=opt("requester_pays_project", ""),
        force_manual_download=flag("force_manual_download", False),
    container:
        cont("gatk_samtools")
    wrapper:
        wrap("gatk/subset_bam_to_chrm_and_revert/4.2.6.0")


if flag("use_haplotype_caller_nucdna", True):

    rule call_nuc_dna:
        """
        Round 1 核 DNA HaplotypeCaller 检出（默认）
        """
        input:
            bam=lambda w: p(w)["subset_bam"],
            bai=lambda w: p(w)["subset_bai"],
            ref_fasta=ref("ref_fasta"),
            ref_fasta_index=ref("ref_fasta_index"),
            ref_dict=ref("ref_dict"),
            nuc_interval_list=ref("nuc_interval_list"),
        output:
            pass_vcf=lambda w: p(w)["r1_nuc_pass_vcf"],
            pass_vcf_index=lambda w: p(w)["r1_nuc_pass_vcf_idx"],
            split_vcf=lambda w: p(w)["r1_nuc_split_vcf"],
            split_vcf_index=lambda w: p(w)["r1_nuc_split_vcf_idx"],
            post_filt_vars=lambda w: p(w)["r1_nuc_variants_pass"],
        log:
            log_path("{sample}", "call_nuc_hc.log")
        params:
            sample_name=lambda w: SAMPLES[w.sample]["sample_name"],
            suffix=".nuc",
            hc_dp_lower_bound=int(opt("haplotype_caller_nucdna_dp_lower_bound", 10)),
            max_reads_per_alignment_start=75,
            hc_extra_args=opt("hc_extra_args", ""),
            contamination=0.0,
            compress=flag("compress_output_vcf", False),
            make_bamout=False,
            mem=4,
        container:
            cont("gatk")
        wrapper:
            wrap("gatk/call_nuc_hc/4.2.6.0")

else:

    rule call_nuc_dna:
        """
        Round 1 核 DNA Mutect2 检出（use_haplotype_caller_nucdna=false）
        """
        input:
            bam=lambda w: p(w)["subset_bam"],
            bai=lambda w: p(w)["subset_bai"],
            ref_fasta=ref("ref_fasta"),
            ref_fasta_index=ref("ref_fasta_index"),
            ref_dict=ref("ref_dict"),
            nuc_interval_list=ref("nuc_interval_list"),
            blacklisted_sites=ref("blacklisted_sites"),
            blacklisted_sites_index=ref("blacklisted_sites_index"),
        output:
            raw_vcf=lambda w: os.path.join(r1_dir(w.sample), w.sample + ".nuc.raw.vcf"),
            raw_vcf_idx=lambda w: os.path.join(r1_dir(w.sample), w.sample + ".nuc.raw.vcf.idx"),
            raw_vcf_stats=lambda w: os.path.join(r1_dir(w.sample), w.sample + ".nuc.raw.vcf.stats"),
            filtered_vcf=lambda w: os.path.join(r1_dir(w.sample), w.sample + ".nuc.vcf"),
            filtered_vcf_idx=lambda w: os.path.join(r1_dir(w.sample), w.sample + ".nuc.vcf.idx"),
            pass_vcf=lambda w: p(w)["r1_nuc_pass_vcf"],
            pass_vcf_index=lambda w: p(w)["r1_nuc_pass_vcf_idx"],
            post_filt_vars=lambda w: p(w)["r1_nuc_variants_pass"],
            split_vcf=lambda w: p(w)["r1_nuc_split_vcf"],
            split_vcf_index=lambda w: p(w)["r1_nuc_split_vcf_idx"],
            bamout=lambda w: os.path.join(r1_dir(w.sample), w.sample + ".nuc.bamout.bam"),
        log:
            log_path("{sample}", "call_nuc_m2.log")
        params:
            sample_name=lambda w: SAMPLES[w.sample]["sample_name"],
            suffix=".nuc",
            m2_extra_args=opt("m2_extra_args", ""),
            m2_extra_filtering_args=opt("m2_filter_extra_args", ""),
            max_alt_allele_count=4,
            vaf_filter_threshold=0.95,
            f_score_beta=opt("f_score_beta", None),
            verifyBamID=opt("verifyBamID", None),
            max_reads_per_alignment_start=75,
            compress=flag("compress_output_vcf", False),
            make_bamout=False,
            mem=4,
        container:
            cont("gatk")
        wrapper:
            wrap("gatk/call_nuc_m2/4.2.6.0")


rule run_m2_initial_filter_split:
    """
    Round 1 线粒体 Mutect2 检出、初步过滤并输出 haplochecker 输入 VCF
    """
    input:
        bam=lambda w: p(w)["subset_bam"],
        bai=lambda w: p(w)["subset_bai"],
        ref_fasta=ref("mt_fasta"),
        ref_fasta_index=ref("mt_fasta_index"),
        ref_dict=ref("mt_dict"),
        mt_interval_list=ref("mt_interval_list"),
        blacklisted_sites=ref("blacklisted_sites"),
        blacklisted_sites_index=ref("blacklisted_sites_index"),
        mean_coverage_file=lambda w: p(w)["mean_coverage"],
    output:
        raw_vcf=lambda w: p(w)["r1_mt_raw_vcf"],
        raw_vcf_idx=lambda w: p(w)["r1_mt_raw_vcf_idx"],
        stats=lambda w: p(w)["r1_mt_stats"],
        filtered_vcf=lambda w: p(w)["r1_mt_filtered_vcf"],
        filtered_vcf_idx=lambda w: p(w)["r1_mt_filtered_vcf_idx"],
        vcf_for_haplochecker=lambda w: p(w)["r1_mt_vcf_for_haplochecker"],
        bamout=lambda w: p(w)["r1_mt_bamout"],
    log:
        log_path("{sample}", "run_m2_initial_filter_split.log")
    params:
        sample_name=lambda w: SAMPLES[w.sample]["sample_name"],
        suffix="",
        m2_extra_args=opt("m2_extra_args", ""),
        m2_filter_extra_args=str(opt("m2_filter_extra_args", "")) + " --min-median-mapping-quality 0",
        max_alt_allele_count=4,
        vaf_filter_threshold=0.0,
        f_score_beta=opt("f_score_beta", None),
        verifyBamID=opt("verifyBamID", None),
        max_reads_per_alignment_start=75,
        compress=flag("compress_output_vcf", False),
    container:
        cont("gatk")
    wrapper:
        wrap("gatk/run_m2_initial_filter_split/4.2.6.0")


rule get_contamination:
    """
    使用 haplochecker 估计线粒体污染与主要单倍群
    """
    input:
        vcf=lambda w: p(w)["r1_mt_vcf_for_haplochecker"],
        mean_coverage_file=lambda w: p(w)["mean_coverage"],
    output:
        contamination_file=lambda w: p(w)["r1_contamination_output"],
        has_contamination=lambda w: p(w)["r1_has_contamination"],
        major_hg=lambda w: p(w)["r1_major_hg"],
        minor_hg=lambda w: p(w)["r1_minor_hg"],
        mean_het_major=lambda w: p(w)["r1_mean_het_major"],
        mean_het_minor=lambda w: p(w)["r1_mean_het_minor"],
    log:
        log_path("{sample}", "get_contamination.log")
    params:
        sample_name=lambda w: SAMPLES[w.sample]["sample_name"],
    container:
        cont("haplochecker")
    wrapper:
        wrap("haplochecker/get_contamination/1.0")


rule m2_filter_contamination_split:
    """
    Round 1 结合污染估计过滤 Mutect2 结果并拆分多等位位点
    """
    input:
        raw_vcf=lambda w: p(w)["r1_mt_filtered_vcf"],
        raw_vcf_index=lambda w: p(w)["r1_mt_filtered_vcf_idx"],
        raw_vcf_stats=lambda w: p(w)["r1_mt_stats"],
        ref_fasta=ref("mt_fasta"),
        ref_fasta_index=ref("mt_fasta_index"),
        ref_dict=ref("mt_dict"),
        blacklisted_sites=ref("blacklisted_sites"),
        blacklisted_sites_index=ref("blacklisted_sites_index"),
        has_contamination=lambda w: p(w)["r1_has_contamination"],
        mean_het_major=lambda w: p(w)["r1_mean_het_major"],
        mean_het_minor=lambda w: p(w)["r1_mean_het_minor"],
    output:
        filtered_vcf=lambda w: p(w)["r1_vcf"],
        filtered_vcf_idx=lambda w: p(w)["r1_vcf_idx"],
        split_vcf=lambda w: p(w)["r1_split_vcf"],
        split_vcf_index=lambda w: p(w)["r1_split_vcf_idx"],
        contamination=lambda w: p(w)["r1_contamination"],
    log:
        log_path("{sample}", "m2_filter_contamination_split.log")
    params:
        sample_name=lambda w: SAMPLES[w.sample]["sample_name"],
        suffix="",
        verifyBamID=opt("verifyBamID", None),
        m2_filter_extra_args=str(opt("m2_filter_extra_args", "")) + " --min-median-mapping-quality 0",
        max_alt_allele_count=4,
        vaf_filter_threshold=opt("vaf_filter_threshold", None),
        f_score_beta=opt("f_score_beta", None),
        compress=flag("compress_output_vcf", False),
    container:
        cont("gatk")
    wrapper:
        wrap("gatk/m2_filter_contamination_split/4.2.6.0")
