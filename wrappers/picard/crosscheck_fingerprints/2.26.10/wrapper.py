import shlex

from snakemake.shell import shell

q = shlex.quote
args = [
    "java", "-Xms2000m", "-Xmx3000m", "-jar", "/usr/picard/picard.jar",
    "CrosscheckFingerprints",
]
args += ["INPUT=" + q(bam) for bam in snakemake.input.bams]
args += [
    "HAPLOTYPE_DATABASE=" + q(snakemake.input.haplotype_database),
    "OUTPUT=" + q(snakemake.output[0]),
    "CROSSCHECK_BY=READ_GROUP",
    "EXPECT_ALL_GROUPS_TO_MATCH=true",
    "LOD_THRESHOLD=" + str(snakemake.params.lod_threshold),
]
shell(" ".join(args))
