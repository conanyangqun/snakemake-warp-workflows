import shlex

from snakemake.shell import shell

q = shlex.quote
p = snakemake.params
args = [
    "java",
    "-Xms2000m",
    "-Xmx2500m",
    "-jar",
    "/biosoft/bin/picard.jar",
    p.command,
    "INPUT=" + q(snakemake.input.bam),
    "VALIDATION_STRINGENCY=SILENT",
    "REFERENCE_SEQUENCE=" + q(snakemake.input.ref_fasta),
    "INCLUDE_BQ_HISTOGRAM=true",
    "INTERVALS=" + q(snakemake.input.intervals),
    "OUTPUT=" + q(snakemake.output[0]),
    "USE_FAST_ALGORITHM=true",
    "READ_LENGTH=" + str(p.read_length),
]

# run
shell(" ".join(args))
