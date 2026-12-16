if opt("output_cram", True):
    rule bam_to_cram:
        """
        将 BAM 转换为 CRAM文件
        """
        input:
            bam=final_bam("{sample}"),
            ref_fasta=ref("ref_fasta"),
            ref_fasta_index=ref("ref_fasta_index"),
        output:
            cram=cram_path("{sample}"),
            crai=cram_path("{sample}") + ".crai",
            md5=cram_path("{sample}") + ".md5",
        params:
            cram_version="3.0", # picard 2.26.10不支持cram v3.1
        log:
            sample_path("{sample}", "logs", "bam_to_cram.log")
        container:
            cont("samtools")
        wrapper:
            wrap("samtools/bam_to_cram/1.11")


if opt("output_cram", True) and opt("validate_cram", True):
    rule validate_cram:
        """
        验证CRAM文件
        """
        input:
            bam=cram_path("{sample}"),
            ref_fasta=ref("ref_fasta"),
            duplication_metrics_file=sample_path("{sample}", "qc", "{sample}.duplicate_metrics.txt"),
            chimerism_metrics_file=sample_path("{sample}", "qc", "{sample}.aggregation.alignment_summary_metrics"),
        output:
            report=sample_path("{sample}", "qc", "{sample}.validate_cram_report.txt"),
        log:
            sample_path("{sample}", "logs", "validate_cram.log")
        params:
            max_duplication_rate=0.30,
            max_chimerism_rate=0.15,
            max_output =1000000000,
            ignore = ["MISSING_TAG_NM"],
        container:
            cont("picard")
        wrapper:
            wrap("picard/validate_sam_file/2.26.10")
