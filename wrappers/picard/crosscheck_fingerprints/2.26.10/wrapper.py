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
    "-Dsamjdk.buffer_size=131072",
    "-XX:GCTimeLimit=50 -XX:GCHeapFreeLimit=10 -Xms3000m -Xmx3000m",
    "-jar /biosoft/bin/picard.jar",
    "CrosscheckFingerprints",
]

args += ["INPUT=" + q(bam) for bam in snakemake.input.bams]
args += [
    "OUTPUT=" + q(snakemake.output[0]),
    "HAPLOTYPE_MAP=" + q(snakemake.input.haplotype_database),
    "EXPECT_ALL_GROUPS_TO_MATCH=true",
    "CROSSCHECK_BY=" + q(snakemake.params.cross_check_fingerprins_by),
    "LOD_THRESHOLD=" + str(snakemake.params.lod_threshold),
]
run_shell(" ".join(args))
