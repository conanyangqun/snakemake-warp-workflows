import shlex

from snakemake.shell import shell

q = shlex.quote
args = [
    "java",
    "-Dsamjdk.buffer_size=131072",
    "-XX:GCTimeLimit=50 -XX:GCHeapFreeLimit=10 -Xms3000m -Xmx3000m",
    "-jar /biosoft/bin/picard.jar",
    "CrosscheckFingerprints",
]

args += ["INPUT=" + q(bam) for bam in snakemake.input.bams]
args += [
    "OUTPUT=" + q(snakemake.output[0]),
    "HAPLOTYPE_DATABASE=" + q(snakemake.input.haplotype_database),
    "EXPECT_ALL_GROUPS_TO_MATCH=true",
    "CROSSCHECK_BY=" + q(snakemake.params.cross_check_fingerprins_by),
    "LOD_THRESHOLD=" + str(snakemake.params.lod_threshold),
]
shell(" ".join(args))
