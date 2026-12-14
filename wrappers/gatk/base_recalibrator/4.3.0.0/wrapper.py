import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """Execute a shell command with stdout/stderr redirected to the rule's log."""
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


q = shlex.quote

'''
java_options = [
    "-XX:GCTimeLimit=50",
    "-XX:GCHeapFreeLimit=10",
    "-XX:+PrintFlagsFinal",
    "-XX:+PrintGCTimeStamps",
    "-XX:+PrintGCDateStamps",
    "-XX:+PrintGCDetails",
    "-Xloggc:gc_log.log",
    "-Xms5000m -Xmx5500m",
]
'''
java_options = [
    "-Xms5000m -Xmx5500m",
]

args = [
    "gatk",
    '--java-options "{}"'.format(' '.join(java_options)),
    'BaseRecalibrator',
    "-R", q(snakemake.input.ref_fasta),
    "-I", q(snakemake.input.bam),
    "--use-original-qualities",
    "-O", q(snakemake.output[0]),
]
for vcf in snakemake.input.known_sites:
    args += ["--known-sites " + q(vcf)]

# intervals.
intervals = snakemake.params.intervals
if not isinstance(intervals, (list, tuple)):
    intervals = [intervals]
for interval in intervals:
    args += ["-L " + q(str(interval))]

# run.
run_shell(" ".join(args))
