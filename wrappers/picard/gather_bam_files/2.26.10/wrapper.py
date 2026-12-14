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
    "-Dsamjdk.compression_level=" + str(snakemake.params.compression_level),
    "-Xms2000m",
    "-Xmx2500m",
    "-jar",
    "/biosoft/bin/picard.jar",
    "GatherBamFiles",
]
args += ["INPUT=" + q(bam) for bam in snakemake.input.bams]
args += [
    "OUTPUT=" + q(snakemake.output.bam),
    "CREATE_INDEX=true",
    "CREATE_MD5_FILE=true",
]

# run.
run_shell(" ".join(args))
