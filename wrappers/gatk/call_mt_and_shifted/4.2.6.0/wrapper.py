"""对应 WARP MongoCallMtAndShifted：Round 2 在非控制区与偏移控制区分别执行 Mutect2。"""

import os
import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """Execute a shell command with stdout/stderr redirected to the rule's log."""
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


q = shlex.quote
inp = snakemake.input
out = snakemake.output
p = snakemake.params

java = 'gatk --java-options "-Xmx${M2_MEM}m"'
max_reads = str(int(p.get("max_reads_per_alignment_start", 75)))


def mutect2(ref, bam, interval, force_vcf, extra, output_vcf, bamout):
    """构建单条 Mutect2 命令。"""
    return " ".join([
        java, "Mutect2",
        "-R", q(ref),
        "-I", q(bam),
        "-L", q(interval),
        "-O", q(output_vcf),
        "--genotype-filtered-alleles",
        "--alleles", q(force_vcf),
        "--annotation", "StrandBiasBySample",
        "--mitochondria-mode",
        "--read-filter", "MateOnSameContigOrNoMappedMateReadFilter",
        "--read-filter", "MateUnmappedAndUnmappedReadFilter",
        "--max-reads-per-alignment-start", max_reads,
        "--max-mnp-distance", "0",
    ] + ([str(extra)] if extra else []) + (["--bam-output", q(bamout)] if p.get("make_bamout", False) else []))


work = os.path.dirname(os.path.abspath(out.raw_vcf))
bamout = os.path.join(work, "bamout.bam")
shifted_bamout = os.path.join(work, "shifted.bamout.bam")

cmd = "\n".join([
    "set -e",
    "MEAN_COV=$(cat " + q(inp.mean_coverage_file) + ")",
    'if [ "$MEAN_COV" -gt 25000 ]; then M2_MEM=14000; else M2_MEM=7000; fi',
    "gatk IndexFeatureFile -I " + q(inp.force_call_vcf),
    mutect2(inp.mt_self, inp.input_bam, inp.mt_interval_list,
            inp.force_call_vcf, p.get("m2_extra_args", ""), out.raw_vcf, bamout),
    "gatk IndexFeatureFile -I " + q(inp.shifted_force_call_vcf),
    mutect2(inp.shifted_mt_self, inp.shifted_input_bam, inp.shifted_mt_interval_list,
            inp.shifted_force_call_vcf, p.get("shifted_m2_extra_args", ""),
            out.shifted_raw_vcf, shifted_bamout),
    "touch " + q(out.raw_vcf_idx) + " " + q(out.shifted_raw_vcf_idx) +
    " " + q(out.bamout) + " " + q(out.shifted_bamout),
])

run_shell(cmd)
