import shlex

from snakemake.shell import shell

q = shlex.quote
args = [
    "java", "-Dsamjdk.compression_level=" + str(snakemake.params.compression_level),
    "-Xms6g", "-jar", "/usr/picard/picard.jar", "MarkDuplicates",
]
args += ["INPUT=" + q(bam) for bam in snakemake.input.bams]
args += [
    "OUTPUT=" + q(snakemake.output.bam),
    "METRICS_FILE=" + q(snakemake.output.metrics),
    "VALIDATION_STRINGENCY=SILENT",
    "OPTICAL_DUPLICATE_PIXEL_DISTANCE=2500",
    "ASSUME_SORT_ORDER=queryname",
    "CLEAR_DT=false",
    "ADD_PG_TAG_TO_READS=false",
]
shell(" ".join(args))
