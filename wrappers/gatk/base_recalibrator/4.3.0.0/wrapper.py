import shlex

from snakemake.shell import shell

q = shlex.quote
args = [
    "gatk", "--java-options", "-Xms5000m -Xmx5500m", "BaseRecalibrator",
    "-R", q(snakemake.input.ref_fasta),
    "-I", q(snakemake.input.bam),
    "--use-original-qualities",
    "-O", q(snakemake.output[0]),
]
for vcf in snakemake.input.known_sites:
    args += ["--known-sites", q(vcf)]
intervals = snakemake.params.intervals
if not isinstance(intervals, (list, tuple)):
    intervals = [intervals]
for interval in intervals:
    args += ["-L", q(str(interval))]
shell(" ".join(args))
