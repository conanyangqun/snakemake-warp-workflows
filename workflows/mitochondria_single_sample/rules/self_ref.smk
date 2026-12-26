"""Step3：根据 Round 1 检出结果构建个性化自参考 FASTA、链文件与区间列表。"""

from typing import Any


def p(wildcards: Any):
    """返回当前样本的各阶段文件路径映射。"""
    return stage_paths(wildcards.sample)


rule produce_self_reference:
    """
    构建个性化自参考序列、偏移自参考、链文件、区间列表与 force-call VCF
    """
    input:
        mt_vcf=lambda w: p(w)["r1_split_vcf"],
        nuc_vcf=lambda w: p(w)["r1_nuc_split_vcf"],
        ref_fasta=ref("ref_fasta"),
        ref_fasta_index=ref("ref_fasta_index"),
        nuc_interval_list=ref("nuc_interval_list"),
        mt_ref_fasta=ref("mt_fasta"),
        mt_ref_fasta_index=ref("mt_fasta_index"),
        mt_interval_list=ref("mt_interval_list"),
        non_control_region_interval_list=ref("non_control_region_interval_list"),
        fa_renaming_script=script("fa_renaming_script"),
        variant_bounds_script=script("check_variant_bounds_script"),
        check_hom_overlap_script=script("check_hom_overlap_script"),
    output:
        directory(self_ref_out("{sample}")),
        outp_many(
            "mt_self", "mt_self_index", "mt_self_dict",
            "mt_shifted_self", "mt_shifted_self_index", "mt_shifted_self_dict",
            "mt_andNuc_self", "mt_andNuc_self_index", "mt_andNuc_self_dict",
            "mt_andNuc_shifted_self", "mt_andNuc_shifted_self_index", "mt_andNuc_shifted_self_dict",
            "ref_to_self_chain", "ref_to_self_nuc_chain",
            "shift_back_chain", "shift_fwd_chain",
            "ref_homoplasmies_vcf",
            "force_call_vcf", "force_call_vcf_idx",
            "force_call_filters_vcf", "force_call_filters_vcf_idx",
            "force_call_vcf_shifted", "force_call_vcf_shifted_idx",
            "mt_interval_list_self", "non_control_interval_self", "control_shifted_self",
        ),
        nuc_variants_dropped=outp("nuc_variants_dropped"),
        mtdna_consensus_overlaps=outp("mtdna_consensus_overlaps"),
        nuc_consensus_overlaps=outp("nuc_consensus_overlaps"),
    log:
        log_path("{sample}", "produce_self_reference.log")
    params:
        sample_name=lambda w: SAMPLES[w.sample]["sample_name"],
        suffix=".self.ref",
        n_shift=int(opt("n_shift", 8000)),
        intertext="",
        qc_dir=lambda w: sample_path(w.sample, "qc"),
    container:
        cont("genomes_cloud")
    wrapper:
        wrap("genomes_in_the_cloud/produce_self_reference/2.4.2")


rule chain_swap_liftover_bed:
    """
    交换参考到自参考的 chain，并将 blacklisted BED 回提到自参考坐标
    """
    input:
        source_chain=lambda w: p(w)["ref_to_self_chain"],
        input_bed=ref("blacklisted_sites"),
        input_bed_index=ref("blacklisted_sites_index"),
    output:
        chain=outp("self_to_ref_chain"),
        transformed_bed=outp("blacklisted_sites_self"),
        transformed_bed_index=outp("blacklisted_sites_index_self"),
        rejected=outp("chain_swap_rejected"),
    log:
        log_path("{sample}", "chain_swap_liftover_bed.log")
    params:
        input_target_name=lambda w: SAMPLES[w.sample]["sample_name"],
        input_source_name="reference",
    container:
        cont("ucsc")
    wrapper:
        wrap("ucsc/chain_swap_liftover_bed/3.0")


if flag("compute_numt_coverage", False):

    rule create_span_nuc_intervals:
        """
        为 NUMT 自参考生成覆盖整个区间的 interval_list
        """
        input:
            input_intervals=ref("nuc_interval_list"),
            target_dict=lambda w: p(w)["mt_andNuc_self_dict"],
        output:
            lifted_intervals=outp("nuc_interval_list_self"),
        log:
            log_path("{sample}", "create_span_nuc_intervals.log")
        params:
            intertext=".nuc",
        container:
            cont("genomes_cloud")
        wrapper:
            wrap("genomes_in_the_cloud/create_span_intervals_with_dict/2.4.2")

    rule create_span_nuc_intervals_shifted:
        """
        为偏移 NUMT 自参考生成覆盖整个区间的 interval_list
        """
        input:
            input_intervals=ref("nuc_interval_list"),
            target_dict=lambda w: p(w)["mt_andNuc_shifted_self_dict"],
        output:
            lifted_intervals=outp("nuc_interval_list_shifted_self"),
        log:
            log_path("{sample}", "create_span_nuc_intervals_shifted.log")
        params:
            intertext=".nuc.shifted",
        container:
            cont("genomes_cloud")
        wrapper:
            wrap("genomes_in_the_cloud/create_span_intervals_with_dict/2.4.2")

    rule chain_swap_nuc:
        """
        交换核 DNA 自参考 chain 方向
        """
        input:
            source_chain=lambda w: p(w)["ref_to_self_nuc_chain"],
        output:
            chain=outp("nuc_to_ref_chain"),
        log:
            log_path("{sample}", "chain_swap_nuc.log")
        params:
            input_target_name=lambda w: SAMPLES[w.sample]["sample_name"] + "_nuc",
            input_source_name="reference",
        container:
            cont("ucsc")
        wrapper:
            wrap("ucsc/chain_swap/3.0")

    rule move_chain_to_zero:
        """
        将核 DNA chain 文件块平移到 0 起点
        """
        input:
            source_chain=lambda w: p(w)["nuc_to_ref_chain"],
            ref_intervals=ref("nuc_interval_list"),
        output:
            chain=outp("nuc_self_to_ref_chain"),
        log:
            log_path("{sample}", "move_chain_to_zero.log")
        container:
            cont("genomes_cloud")
        wrapper:
            wrap("genomes_in_the_cloud/move_chain_to_zero/2.4.2")
