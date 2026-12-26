"""对应 WARP MongoNucM2：核 DNA Mutect2 检出、过滤与拆分多等位位点。"""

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

java = 'gatk --java-options "-Xmx{}m"'.format(int(p.get("mem", 4)) * 1000 - 500)

m2_args = [
    java, "Mutect2",
    "-R", q(inp.ref_fasta),
    "-I", q(inp.bam),
    "-L", q(inp.nuc_interval_list),
    "-O", q(out.raw_vcf),
    "--annotation", "StrandBiasBySample",
    "--max-reads-per-alignment-start", str(int(p.get("max_reads_per_alignment_start", 75))),
    "--max-mnp-distance", "0",
    "--contamination-estimate", str(p.get("verifyBamID", 0.0) or 0.0),
]
if p.get("vaf_filter_threshold") is not None:
    m2_args += ["--minimum-allele-fraction", str(p.vaf_filter_threshold)]
if p.get("m2_extra_args"):
    m2_args.append(str(p.m2_extra_args))
if p.get("make_bamout", False):
    m2_args += ["--bam-output", q(out.bamout)]

filt_args = [
    java, "FilterMutectCalls",
    "-V", q(out.raw_vcf),
    "-R", q(inp.ref_fasta),
    "-O", q(out.filtered_vcf),
    "--stats", q(out.raw_vcf_stats),
    "--max-alt-allele-count", str(int(p.get("max_alt_allele_count", 4))),
]
if p.get("m2_extra_filtering_args"):
    filt_args.append(str(p.m2_extra_filtering_args))
if p.get("vaf_filter_threshold") is not None:
    filt_args += ["--min-allele-fraction", str(p.vaf_filter_threshold)]
if p.get("f_score_beta") is not None:
    filt_args += ["--f-score-beta", str(p.f_score_beta)]

var_filt_args = [
    java, "VariantFiltration",
    "-V", q(out.filtered_vcf),
    "-O", q(out.vcf),
    "--apply-allele-specific-filters",
    "--mask-name", "blacklisted_site",
    "--mask", q(inp.blacklisted_sites),
]

cmd = "\n".join([
    "set -e",
    " ".join(m2_args),
    " ".join(filt_args),
    "gatk IndexFeatureFile -I " + q(inp.blacklisted_sites),
    " ".join(var_filt_args),
    " ".join([java, "SelectVariants", "-V", q(out.vcf), "--exclude-filtered",
              "-O", q(out.pass_vcf)]),
    "gatk CountVariants -V " + q(out.pass_vcf) +
    " | tail -n1 | tr -d ' ' > " + q(out.post_filt_vars),
    " ".join([java, "LeftAlignAndTrimVariants",
              "-R", q(inp.ref_fasta), "-V", q(out.pass_vcf), "-O", q(out.split_vcf),
              "--split-multi-allelics", "--dont-trim-alleles", "--keep-original-ac",
              "--create-output-variant-index"]),
    "touch " + q(out.raw_vcf_idx) + " " + q(out.filtered_vcf_idx) +
    " " + q(out.pass_vcf_index) + " " + q(out.bamout),
])

run_shell(cmd)
