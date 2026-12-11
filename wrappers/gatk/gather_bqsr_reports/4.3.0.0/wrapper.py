import shlex

from snakemake.shell import shell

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
shell(" ".join(args))
