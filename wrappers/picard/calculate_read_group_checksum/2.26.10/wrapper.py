import shlex

from snakemake.shell import shell

q = shlex.quote
shell(" ".join([
    "java",
    "-Xms2000m",
    "-Xmx3000m",
    "-jar",
    "/biosoft/bin/picard.jar",
    "CalculateReadGroupChecksum",
    "INPUT=" + q(snakemake.input.bam),
    "OUTPUT=" + q(snakemake.output[0]),
]))
