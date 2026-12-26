"""Step5：将 Round 2 结果回提至 hg38 并收集覆盖度与诊断统计；Step6（可选）NUMT 覆盖度。"""

from typing import Any, Dict


def p(wildcards: Any):
    """返回当前样本的各阶段文件路径映射。"""
    return stage_paths(wildcards.sample)


def stats_files(wildcards: Any) -> Dict[str, str]:
    """返回诊断统计表所需的各标量指标文件路径。"""
    paths = p(wildcards)
    return {
        "mean_coverage": paths["r2_mean_coverage"],
        "median_coverage": paths["r2_median_coverage"],
        "major_haplogroup": paths["r1_major_hg"],
        "contamination": paths["r1_contamination"],
        "nuc_variants_pass": paths["r1_nuc_variants_pass"],
        "n_reads_unpaired_dropped": paths["reads_dropped"],
        "nuc_variants_dropped": paths["nuc_variants_dropped"],
        "mtdna_consensus_overlaps": paths["mtdna_consensus_overlaps"],
        "nuc_consensus_overlaps": paths["nuc_consensus_overlaps"],
    }


rule liftover_vcf_and_get_coverage:
    """
    将 Round 2 VCF 回提至 hg38 坐标并生成自参考逐碱基覆盖度
    """
    input:
        original_filtered_vcf=lambda w: p(w)["r1_vcf"],
        new_self_ref_vcf=lambda w: p(w)["r2_split_vcf"],
        reversed_hom_ref_vcf=lambda w: p(w)["force_call_filters_vcf"],
        mt_self=lambda w: p(w)["mt_self"],
        mt_self_index=lambda w: p(w)["mt_self_index"],
        mt_self_dict=lambda w: p(w)["mt_self_dict"],
        mt_self_shifted=lambda w: p(w)["mt_shifted_self"],
        mt_self_shifted_index=lambda w: p(w)["mt_shifted_self_index"],
        mt_self_shifted_dict=lambda w: p(w)["mt_shifted_self_dict"],
        chain_self_to_ref=lambda w: p(w)["self_to_ref_chain"],
        chain_ref_to_self=lambda w: p(w)["ref_to_self_chain"],
        input_bam_regular_ref=lambda w: p(w)["mt_aligned_bam"],
        input_bam_regular_ref_index=lambda w: p(w)["mt_aligned_bai"],
        input_bam_shifted_ref=lambda w: p(w)["shifted_mt_aligned_bam"],
        input_bam_shifted_ref_index=lambda w: p(w)["shifted_mt_aligned_bai"],
        self_control_region_shifted_reference_interval_list=lambda w: p(w)["control_shifted_self"],
        self_non_control_region_interval_list=lambda w: p(w)["non_control_interval_self"],
        HailLiftover=script("hail_liftover"),
        ref_fasta=ref("mt_fasta"),
        ref_fasta_index=ref("mt_fasta_index"),
        ref_dict=ref("mt_dict"),
    output:
        directory(liftover_out("{sample}")),
        outp_many(
            "final_vcf", "final_rejected_vcf", "liftover_fix_pipeline_log",
            "self_coverage_table", "gap_coverage", "liftoverStats",
        ),
    log:
        log_path("{sample}", "liftover_vcf_and_get_coverage.log")
    params:
        sample_name=lambda w: SAMPLES[w.sample]["sample_name"],
        self_suffix=".self.ref",
        n_shift=int(opt("n_shift", 8000)),
    container:
        cont("genomes_cloud")
    wrapper:
        wrap("genomes_in_the_cloud/liftover_vcf_and_get_coverage/2.4.2")


rule liftover_self_and_collect_outputs:
    """
    将自参考覆盖度回提至 hg38 坐标并汇总诊断统计表
    """
    input:
        self_ref_table=lambda w: p(w)["self_coverage_table"],
        chain=lambda w: p(w)["self_to_ref_chain"],
        homoplasmic_deletions_coverage=lambda w: p(w)["gap_coverage"],
        liftover_table=lambda w: p(w)["liftoverStats"],
        mean_coverage_file=lambda w: p(w)["r2_mean_coverage"],
        median_coverage_file=lambda w: p(w)["r2_median_coverage"],
        major_haplogroup_file=lambda w: p(w)["r1_major_hg"],
        contamination_file=lambda w: p(w)["r1_contamination"],
        nuc_variants_pass_file=lambda w: p(w)["r1_nuc_variants_pass"],
        reads_dropped_file=lambda w: p(w)["reads_dropped"],
        nuc_variants_dropped_file=lambda w: p(w)["nuc_variants_dropped"],
        mtdna_consensus_overlaps_file=lambda w: p(w)["mtdna_consensus_overlaps"],
        nuc_consensus_overlaps_file=lambda w: p(w)["nuc_consensus_overlaps"],
    output:
        reference_coverage=outp("final_base_level_coverage_metrics"),
        table=outp("diagnostic_statistics"),
    log:
        log_path("{sample}", "liftover_self_and_collect_outputs.log")
    params:
        sample_name=lambda w: SAMPLES[w.sample]["sample_name"],
        stats_files=stats_files,
    container:
        cont("ucsc")
    wrapper:
        wrap("ucsc/liftover_self_and_collect_outputs/3.0")


if flag("compute_numt_coverage", False):

    rule nuc_coverage_at_every_base:
        """
        计算重比对前、自参考及偏移自参考上的 NUMT 逐碱基覆盖度
        """
        input:
            input_bam_regular_ref=lambda w: p(w)["subset_bam"],
            input_bam_regular_ref_index=lambda w: p(w)["subset_bai"],
            input_bam_self_ref=lambda w: p(w)["nuc_and_mt_aligned_bam"],
            input_bam_self_ref_index=lambda w: p(w)["nuc_and_mt_aligned_bai"],
            input_bam_self_ref_shifted=lambda w: p(w)["nuc_and_shifted_mt_aligned_bam"],
            input_bam_self_ref_shifted_index=lambda w: p(w)["nuc_and_shifted_mt_aligned_bai"],
            nuc_interval_list=ref("nuc_interval_list"),
            ref_fasta=ref("ref_fasta"),
            ref_fasta_index=ref("ref_fasta_index"),
            ref_dict=ref("ref_dict"),
            self_nuc_interval_list=lambda w: p(w)["nuc_interval_list_self"],
            self_fasta=lambda w: p(w)["mt_andNuc_self"],
            self_fasta_index=lambda w: p(w)["mt_andNuc_self_index"],
            self_dict=lambda w: p(w)["mt_andNuc_self_dict"],
            self_nuc_interval_list_shifted=lambda w: p(w)["nuc_interval_list_shifted_self"],
            self_shifted_fasta=lambda w: p(w)["mt_andNuc_shifted_self"],
            self_shifted_fasta_index=lambda w: p(w)["mt_andNuc_shifted_self_index"],
            self_shifted_dict=lambda w: p(w)["mt_andNuc_shifted_self_dict"],
        output:
            table_old_ref=outp("numt_table_old_ref"),
            table_new_self=outp("numt_table_new_self"),
            table_new_self_shifted=outp("numt_table_new_self_shifted"),
        log:
            log_path("{sample}", "nuc_coverage_at_every_base.log")
        container:
            cont("genomes_cloud")
        wrapper:
            wrap("genomes_in_the_cloud/nuc_coverage_at_every_base/2.4.2")

    rule liftover_and_join_coverage:
        """
        合并 NUMT 重比对前后的逐碱基覆盖度
        """
        input:
            ref_table=lambda w: p(w)["numt_table_old_ref"],
            self_table=lambda w: p(w)["numt_table_new_self"],
            self_table_shifted=lambda w: p(w)["numt_table_new_self_shifted"],
            chain=lambda w: p(w)["nuc_self_to_ref_chain"],
        output:
            reference_coverage=outp("numt_joined_coverage"),
        log:
            log_path("{sample}", "liftover_and_join_coverage.log")
        params:
            use_fast_join=True,
        container:
            cont("ucsc")
        wrapper:
            wrap("ucsc/liftover_and_join_coverage/3.0")
