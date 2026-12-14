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
    "-Dsamjdk.compression_level=" + str(snakemake.params.compression_level),
    "-jar",
    "/biosoft/bin/picard.jar",
    "SortSam",
    "INPUT=" + q(snakemake.input.bam),
    "OUTPUT=" + q(snakemake.output.bam),
    'SORT_ORDER="coordinate"',
    "CREATE_INDEX=true",
    "CREATE_MD5_FILE=true",
    "MAX_RECORDS_IN_RAM=300000",
]))
