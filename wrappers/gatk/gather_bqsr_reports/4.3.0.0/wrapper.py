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
    "gatk",
    '--java-options "-Xms3000m -Xmx3000m"',
    "GatherBQSRReports"
]
for report in snakemake.input.reports:
    args += ["-I " + q(report)]
args += ["-O " + q(snakemake.output[0])]

# run.
run_shell(" ".join(args))
