import shlex

from snakemake.shell import shell

q = shlex.quote
shell(" ".join([
    "java", "-Xms2000m", "-Xmx3000m", "-jar", "/usr/picard/picard.jar",
    "CollectQualityYieldMetrics",
    "INPUT=" + q(snakemake.input.bam),
    "OQ=true",
    "OUTPUT=" + q(snakemake.output[0]),
]))
