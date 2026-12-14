import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """Execute a shell command with stdout/stderr redirected to the rule's log."""
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


q = shlex.quote
run_shell(" ".join([
    "java",
    "-Xms2000m",
    "-Xmx3000m",
    "-jar",
    "/biosoft/bin/picard.jar",
    "CalculateReadGroupChecksum",
    "INPUT=" + q(snakemake.input.bam),
    "OUTPUT=" + q(snakemake.output[0]),
]))
