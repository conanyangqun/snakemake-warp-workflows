import shlex

from snakemake.shell import shell

q = shlex.quote
shell(" ".join([
    "java", "-Dsamjdk.compression_level=" + str(snakemake.params.compression_level),
    "-Xms4000m", "-Xmx4500m", "-jar", "/usr/picard/picard.jar", "SortSam",
    "INPUT=" + q(snakemake.input.bam),
    "OUTPUT=" + q(snakemake.output.bam),
    "SORT_ORDER=coordinate",
    "CREATE_INDEX=true",
    "CREATE_MD5_FILE=true",
    "MAX_RECORDS_IN_RAM=300000",
]))
