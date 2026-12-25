"""对应 WARP MongoHC：核 DNA HaplotypeCaller 检出、硬过滤与拆分多等位位点。"""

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

mem = int(p.get("mem", 4)) * 1000 - 500
java = 'gatk --java-options "-Xmx{}m"'.format(mem)
work = os.path.dirname(os.path.abspath(out.pass_vcf))

hc_args = [
    java, "HaplotypeCaller",
    "-R", q(inp.ref_fasta),
    "-I", q(inp.bam),
    "-L", q(inp.nuc_interval_list),
    "-O", q(os.path.join(work, "raw.vcf")),
    "-contamination", str(p.get("contamination", 0)),
    "--max-reads-per-alignment-start", str(int(p.get("max_reads_per_alignment_start", 75))),
    "--max-mnp-distance", "0",
    "--annotation", "StrandBiasBySample",
    "-G", "StandardAnnotation",
    "-G", "StandardHCAnnotation",
]
for qb in (10, 20, 30, 40, 50, 60, 70, 80, 90):
    hc_args += ["-GQB", str(qb)]
if p.get("hc_extra_args"):
    hc_args.append(str(p.hc_extra_args))
if p.get("make_bamout", False):
    hc_args += ["--bam-output", q(os.path.join(work, "bamout.bam"))]

dp = int(p.get("hc_dp_lower_bound", 10))
snp_filter = [
    java, "VariantFiltration",
    "-V", q(os.path.join(work, "snps.vcf")),
    "-R", q(inp.ref_fasta),
    "-O", q(os.path.join(work, "snps_filtered.vcf")),
    "-filter", '"QD < 2.0"', "--filter-name", "QD2",
    "-filter", '"QUAL < 30.0"', "--filter-name", "QUAL30",
    "-filter", '"SOR > 3.0"', "--filter-name", "SOR3",
    "-filter", '"FS > 60.0"', "--filter-name", "FS60",
    "-filter", '"MQ < 40.0"', "--filter-name", "MQ40",
    "-filter", '"MQRankSum < -12.5"', "--filter-name", "MQRankSum-12.5",
    "-filter", '"ReadPosRankSum < -8.0"', "--filter-name", "ReadPosRankSum-8",
    "--genotype-filter-expression", '"isHet == 1"', "--genotype-filter-name", "isHetFilt",
    "--genotype-filter-expression", '"isHomRef == 1"', "--genotype-filter-name", "isHomRefFilt",
    "--genotype-filter-expression", '"DP < {}"'.format(dp),
    "--genotype-filter-name", "genoDP{}".format(dp),
]
indel_filter = [
    java, "VariantFiltration",
    "-V", q(os.path.join(work, "indels.vcf")),
    "-R", q(inp.ref_fasta),
    "-O", q(os.path.join(work, "indels_filtered.vcf")),
    "-filter", '"QD < 2.0"', "--filter-name", "QD2",
    "-filter", '"QUAL < 30.0"', "--filter-name", "QUAL30",
    "-filter", '"FS > 200.0"', "--filter-name", "FS200",
    "-filter", '"SOR > 10.0"', "--filter-name", "SOR10",
    "-filter", '"ReadPosRankSum < -20.0"', "--filter-name", "ReadPosRankSum-20",
    "--genotype-filter-expression", '"isHet == 1"', "--genotype-filter-name", "isHetFilt",
    "--genotype-filter-expression", '"isHomRef == 1"', "--genotype-filter-name", "isHomRefFilt",
    "--genotype-filter-expression", '"DP < {}"'.format(dp),
    "--genotype-filter-name", "genoDP{}".format(dp),
]

cmd = "\n".join([
    "set -e",
    "mkdir -p " + q(work),
    " ".join(hc_args),
    " ".join([java, "SelectVariants", "-V", q(os.path.join(work, "raw.vcf")),
              "-select-type", "SNP", "-O", q(os.path.join(work, "snps.vcf"))]),
    " ".join(snp_filter),
    " ".join([java, "SelectVariants", "-V", q(os.path.join(work, "raw.vcf")),
              "-select-type", "INDEL", "-O", q(os.path.join(work, "indels.vcf"))]),
    " ".join(indel_filter),
    " ".join([java, "MergeVcfs",
              "-I", q(os.path.join(work, "snps_filtered.vcf")),
              "-I", q(os.path.join(work, "indels_filtered.vcf")),
              "-O", q(os.path.join(work, "filtered.vcf"))]),
    " ".join([java, "SelectVariants", "-V", q(os.path.join(work, "filtered.vcf")),
              "--exclude-filtered", "--set-filtered-gt-to-nocall", "--exclude-non-variants",
              "-O", q(out.pass_vcf)]),
    " ".join(["gatk", "CountVariants", "-V", q(out.pass_vcf),
              "| tail -n1 | tr -d ' ' >", q(out.post_filt_vars)]),
    " ".join([java, "LeftAlignAndTrimVariants",
              "-R", q(inp.ref_fasta), "-V", q(out.pass_vcf), "-O", q(out.split_vcf),
              "--split-multi-allelics", "--dont-trim-alleles", "--keep-original-ac",
              "--create-output-variant-index"]),
    "touch " + q(out.pass_vcf_index),
])

run_shell(cmd)
