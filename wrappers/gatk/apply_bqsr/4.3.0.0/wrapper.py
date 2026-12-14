import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """Execute a shell command with stdout/stderr redirected to the rule's log."""
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


q = shlex.quote
bin_base_qualities = snakemake.params.get('bin_base_qualities', True)

'''
java_options = [
    "-XX:GCTimeLimit=50",
    "-XX:GCHeapFreeLimit=10",
    "-XX:+PrintFlagsFinal",
    "-XX:+PrintGCTimeStamps",
    "-XX:+PrintGCDateStamps",
    "-XX:+PrintGCDetails",
    "-Xloggc:gc_log.log",
    "-Xms3000m -Xmx3000m",
    "-Dsamjdk.compression_level=2",
]
'''
java_options = [
    "-XX:GCTimeLimit=50",
    "-XX:GCHeapFreeLimit=10",
    "-Xms3000m -Xmx3000m",
    "-Dsamjdk.compression_level=2",
]

bin_base_qualities_args = [
    "--static-quantized-quals 10",
    "--static-quantized-quals 20",
    "--static-quantized-quals 30",
    "--static-quantized-quals 40",
    "--static-quantized-quals 50",
]

args = [
    "gatk",
    '--java-options "{}"'.format(' '.join(java_options)),
    "ApplyBQSR",
    "--create-output-bam-md5",
    "--add-output-sam-program-record",
    "-R", q(snakemake.input.ref_fasta),
    "-I", q(snakemake.input.bam),
    "--use-original-qualities",
    "-O", q(snakemake.output.bam),
    "-bqsr", q(snakemake.input.recal_table),
    " ".join(bin_base_qualities_args) if bin_base_qualities else "",
]

# intervals.
intervals = snakemake.params.intervals
if not isinstance(intervals, (list, tuple)):
    intervals = [intervals]
for interval in intervals:
    args += ["-L " + q(str(interval))]

# run.
run_shell(" ".join(args))
