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
        container:
            cont("samtools")
        wrapper:
            wrap("samtools/bam_to_cram/1.11")


if opt("output_cram", True) and opt("validate_cram", False):
    rule validate_cram:
        """
        验证CRAM文件
        """
        input:
            bam=cram_path("{sample}"),
            ref_fasta=ref("ref_fasta"),
            previous_metrics=os.path.join(OUT, "qc", "{sample}", "{sample}.duplicate_metrics.txt"),
        output:
            report=os.path.join(OUT, "qc", "{sample}", "{sample}.validate_cram_report.txt"),
        container:
            cont("picard")
        wrapper:
            wrap("picard/validate_sam_file/2.26.10")
