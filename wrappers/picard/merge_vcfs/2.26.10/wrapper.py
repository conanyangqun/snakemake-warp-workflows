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
    "-Xms2000m",
    "-Xmx2500m",
    "-jar", "/biosoft/bin/picard.jar",
    "MergeVcfs",
]
args += ["INPUT=" + q(vcf) for vcf in snakemake.input.vcfs]
args.append("OUTPUT=" + q(snakemake.output.vcf))
run_shell(" ".join(args))
