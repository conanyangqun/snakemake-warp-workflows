import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """
    Execute a shell command with stdout/stderr redirected to the rule's log.
    """
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


q = shlex.quote
p = snakemake.params
args = [
    "java",
    "-Xms2000m",
    "-Xmx2500m",
    "-jar",
    "/biosoft/bin/picard.jar",
    "CollectHsMetrics",
    "INPUT=" + q(snakemake.input.bam),
    "VALIDATION_STRINGENCY=SILENT",
    "REFERENCE_SEQUENCE=" + q(snakemake.input.ref_fasta),
    "BAIT_INTERVALS=" + q(snakemake.input.bait_intervals),
    "TARGET_INTERVALS=" + q(snakemake.input.target_intervals),
    "METRIC_ACCUMULATION_LEVEL=null",
    "METRIC_ACCUMULATION_LEVEL=SAMPLE",
    "METRIC_ACCUMULATION_LEVEL=LIBRARY",
    "OUTPUT=" + q(snakemake.output[0]),
]

# run
run_shell(" ".join(args))
