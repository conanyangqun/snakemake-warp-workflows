import shlex

from snakemake.shell import shell

q = shlex.quote
args = [
    "gatk", "--java-options", "-Xms3000m -Xmx3000m", "ApplyBQSR",
    "--create-output-bam-md5",
    "--add-output-sam-program-record",
    "-R", q(snakemake.input.ref_fasta),
    "-I", q(snakemake.input.bam),
    "--use-original-qualities",
    "-O", q(snakemake.output.bam),
    "-bqsr", q(snakemake.input.recal_table),
]
for quals in (10, 20, 30):
    args += ["--static-quantized-quals", str(quals)]
intervals = snakemake.params.intervals
if not isinstance(intervals, (list, tuple)):
    intervals = [intervals]
for interval in intervals:
    args += ["-L", q(str(interval))]
shell(" ".join(args))
