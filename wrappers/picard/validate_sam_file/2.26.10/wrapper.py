import shlex

from snakemake.shell import shell

q = shlex.quote
args = [
    "java", "-Xms2000m", "-Xmx3000m", "-jar", "/usr/picard/picard.jar",
    "ValidateSamFile",
    "INPUT=" + q(snakemake.input.bam),
    "OUTPUT=" + q(snakemake.output[0]),
    "MODE=VERBOSE",
    "IGNORE=MISSING_TAG_NM",
]
if snakemake.input.get("ref_fasta"):
    args.append("REFERENCE_SEQUENCE=" + q(snakemake.input.ref_fasta))
if snakemake.input.get("previous_metrics"):
    args.append("METRICS_FILE=" + q(snakemake.input.previous_metrics))
shell(" ".join(args))
