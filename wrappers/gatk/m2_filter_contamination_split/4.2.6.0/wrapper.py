"""对应 WARP MongoM2FilterContaminationSplit：结合污染估计过滤 Mutect2 结果并拆分多等位位点。"""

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

has_contam = open(inp.has_contamination).read().strip()
major = float(open(inp.mean_het_major).read().strip())
minor = float(open(inp.mean_het_minor).read().strip())
if has_contam == "YES":
    hc_contam = minor if major == 0.0 else 1.0 - major
else:
    hc_contam = 0.0
verify_bam = float(p.get("verifyBamID", 0.0) or 0.0)
max_contam = max(verify_bam, hc_contam)

java = 'gatk --java-options "-Xmx2500m"'
work = os.path.dirname(os.path.abspath(out.filtered_vcf))
prefilter_vcf = os.path.join(work, "prefilter.vcf")
filt_args = [
    java, "FilterMutectCalls",
    "-V", q(inp.raw_vcf),
    "-R", q(inp.ref_fasta),
    "-O", q(prefilter_vcf),
    "--stats", q(inp.raw_vcf_stats),
    "--max-alt-allele-count", str(int(p.get("max_alt_allele_count", 4))),
    "--mitochondria-mode",
    "--min-allele-fraction", str(p.get("vaf_filter_threshold", 0.0)),
    "--contamination-estimate", str(max_contam),
]
if p.get("f_score_beta") is not None:
    filt_args += ["--f-score-beta", str(p.f_score_beta)]
if p.get("m2_filter_extra_args"):
    filt_args.append(str(p.m2_filter_extra_args))

cmd = "\n".join([
    "set -e",
    "echo " + q(str(hc_contam)) + " > " + q(out.contamination),
    " ".join(filt_args),
    "gatk IndexFeatureFile -I " + q(inp.blacklisted_sites),
    " ".join([java, "VariantFiltration", "-V", q(prefilter_vcf),
              "-O", q(out.filtered_vcf), "--apply-allele-specific-filters",
              "--mask-name", "blacklisted_site", "--mask", q(inp.blacklisted_sites)]),
    " ".join([java, "LeftAlignAndTrimVariants",
              "-R", q(inp.ref_fasta), "-V", q(out.filtered_vcf), "-O", q(out.split_vcf),
              "--split-multi-allelics", "--dont-trim-alleles", "--keep-original-ac",
              "--create-output-variant-index"]),
    "touch " + q(out.filtered_vcf_idx),
])

run_shell(cmd)
