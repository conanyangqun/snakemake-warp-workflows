import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """Execute a shell command with stdout/stderr redirected to the rule's log."""
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


q = shlex.quote
args = [
    "java",
    "-Xms2000m", "-Xmx2500m", "-jar", "/biosoft/bin/picard.jar",
    "CollectVariantCallingMetrics",
    "INPUT=" + q(snakemake.input.vcf),
    "OUTPUT=" + q(snakemake.params.output_prefix),
    "DBSNP=" + q(snakemake.input.dbsnp),
    "SEQUENCE_DICTIONARY=" + q(snakemake.input.ref_dict),
    "TARGET_INTERVALS=" + q(snakemake.input.evaluation_intervals),
]

# GVCF
if snakemake.params.is_gvcf:
    args.append("GVCF_INPUT=true")

run_shell(" ".join(args))
