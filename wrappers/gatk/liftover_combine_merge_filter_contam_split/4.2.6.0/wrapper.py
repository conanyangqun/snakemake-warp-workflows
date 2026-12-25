"""对应 WARP MongoLiftoverCombineMergeFilterContamSplit：偏移控制区回提、合并、过滤与拆分。"""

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

java = 'gatk --java-options "-Xmx1000m"'
work = os.path.dirname(os.path.abspath(out.filtered_vcf))
shifted_back_vcf = os.path.join(work, "shifted_back.vcf")
rejected_vcf = os.path.join(work, "liftback.rejected.vcf")
chr_m_vcf = os.path.join(work, "chrMFiltVCF.vcf")
merged_vcf = os.path.join(work, "merged.vcf")
combined_stats = os.path.join(work, "combined.stats")
prefilter_vcf = os.path.join(work, "prefilter.vcf")

filt_args = [
    java, "FilterMutectCalls",
    "-V", q(merged_vcf),
    "-R", q(inp.mt_self),
    "-O", q(prefilter_vcf),
    "--stats", q(combined_stats),
    "--max-alt-allele-count", str(int(p.get("max_alt_allele_count", 4))),
    "--mitochondria-mode",
    "--min-allele-fraction", str(p.get("vaf_filter_threshold", 0.0)),
    "--contamination-estimate", str(max_contam),
]
if p.get("f_score_beta") is not None:
    filt_args += ["--f-score-beta", str(p.f_score_beta)]
if p.get("m2_extra_filtering_args"):
    filt_args.append(str(p.m2_extra_filtering_args))

cmd = "\n".join([
    "set -e",
    "echo " + q(str(hc_contam)) + " > " + q(out.contamination),
    "gatk LiftoverVcf",
    "  -I", q(inp.shifted_vcf),
    "  -O", q(shifted_back_vcf),
    "  -R", q(inp.mt_self),
    "  -CHAIN", q(inp.shift_back_chain),
    "  -REJECT", q(rejected_vcf),
    "grep '^chrM' " + q(rejected_vcf) + " | wc -l | tr -d ' ' > " + q(out.number_failed),
    "perl -ne 'print unless /^##contig=<ID=(?!chrM)/' " + q(inp.non_shifted_vcf) + " > " + q(chr_m_vcf),
    "gatk MergeVcfs -I", q(shifted_back_vcf), "-I", q(chr_m_vcf), "-O", q(merged_vcf),
    "gatk MergeMutectStats --stats", q(inp.shifted_stats),
    "--stats", q(inp.non_shifted_stats), "-O", q(combined_stats),
    " ".join(filt_args),
    "gatk IndexFeatureFile -I " + q(inp.blacklisted_sites),
    " ".join([java, "VariantFiltration", "-V", q(prefilter_vcf), "-O", q(out.filtered_vcf),
              "--apply-allele-specific-filters", "--mask-name", "blacklisted_site",
              "--mask", q(inp.blacklisted_sites)]),
    " ".join([java, "LeftAlignAndTrimVariants",
              "-R", q(inp.mt_self), "-V", q(out.filtered_vcf), "-O", q(out.split_vcf),
              "--split-multi-allelics", "--dont-trim-alleles", "--keep-original-ac",
              "--create-output-variant-index"]),
    "touch " + q(out.filtered_vcf_idx) + " " + q(out.split_vcf_index),
])

run_shell(cmd)
