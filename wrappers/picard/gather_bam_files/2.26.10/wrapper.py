import shlex

from snakemake.shell import shell

q = shlex.quote

args = [
    "java",
    "-Dsamjdk.compression_level=" + str(snakemake.params.compression_level),
    "-Xms2000m",
    "-Xmx2500m",
    "-jar",
    "/biosoft/bin/picard.jar",
    "GatherBamFiles",
]
args += ["INPUT=" + q(bam) for bam in snakemake.input.bams]
args += [
    "OUTPUT=" + q(snakemake.output.bam),
    "CREATE_INDEX=true",
    "CREATE_MD5_FILE=true",
]

# run.
shell(" ".join(args))
