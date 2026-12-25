"""对应 WARP MongoRunM2InitialFilterSplit：Round 1 线粒体 Mutect2 检出与初步过滤。"""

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
verify = p.get("verifyBamID", 0.0) or 0.0

m2_args = [
    java, "Mutect2",
    "-R", q(inp.ref_fasta),
    "-I", q(inp.bam),
    "-L", q(inp.mt_interval_list),
    "-O", q(out.raw_vcf),
    "--annotation", "StrandBiasBySample",
    "--read-filter", "MateOnSameContigOrNoMappedMateReadFilter",
    "--read-filter", "MateUnmappedAndUnmappedReadFilter",
    "--mitochondria-mode",
    "--max-reads-per-alignment-start", str(int(p.get("max_reads_per_alignment_start", 75))),
    "--max-mnp-distance", "0",
]
if p.get("m2_extra_args"):
    m2_args.append(str(p.m2_extra_args))

filt_args = [
    java, "FilterMutectCalls",
    "-V", q(out.raw_vcf),
    "-R", q(inp.ref_fasta),
    "-O", q(out.filtered_vcf),
    "--stats", q(out.raw_vcf_stats),
    "--max-alt-allele-count", str(int(p.get("max_alt_allele_count", 4))),
    "--mitochondria-mode",
    "--min-allele-fraction", str(p.get("vaf_filter_threshold", 0)),
    "--contamination-estimate", str(verify),
]
if p.get("f_score_beta") is not None:
    filt_args += ["--f-score-beta", str(p.f_score_beta)]
if p.get("m2_filter_extra_args"):
    filt_args.append(str(p.m2_filter_extra_args))

cmd = "\n".join([
    "set -e",
    "MEAN_COV=$(cat " + q(inp.mean_coverage_file) + ")",
    'if [ "$MEAN_COV" -gt 25000 ]; then M2_MEM=14000; else M2_MEM=7000; fi',
    " ".join(m2_args),
    " ".join(filt_args),
    "gatk IndexFeatureFile -I " + q(inp.blacklisted_sites),
    " ".join([java, "VariantFiltration", "-V", q(out.filtered_vcf),
              "-O", q(out.vcf), "--apply-allele-specific-filters",
              "--mask-name", "blacklisted_site", "--mask", q(inp.blacklisted_sites)]),
    " ".join([java, "LeftAlignAndTrimVariants",
              "-R", q(inp.ref_fasta), "-V", q(out.vcf), "-O", q(out.split_vcf),
              "--split-multi-allelics", "--dont-trim-alleles", "--keep-original-ac"]),
    " ".join([java, "SelectVariants", "-V", q(out.split_vcf),
              "-O", q(out.vcf_for_haplochecker), "--exclude-filtered"]),
    "touch " + q(out.raw_vcf_idx) + " " + q(out.filtered_vcf_idx) + " " + q(out.bamout),
])

run_shell(cmd)
