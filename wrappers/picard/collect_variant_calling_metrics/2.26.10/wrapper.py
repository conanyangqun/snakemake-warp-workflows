import shlex

from snakemake.shell import shell

q = shlex.quote
args = [
    "java",
    "-Xms2000m", "-Xmx2500m", "-jar", "/biosoft/bin/picard.jar",
    "CollectVariantCallingMetrics",
    "INPUT=" + q(snakemake.input.vcf),
    "OUTPUT=" + q(snakemake.params.output_prefix),
    "DBSNP=" + q(snakemake.input.dbsnp),
    "SEQUENCE_DICTIONARY=" + q(snakemake.input.ref_dict),
    "TARGET_INTERVALS=" + q(snakemake.input.evaluation_intervals),
]

# GVCF
if snakemake.params.is_gvcf:
    args.append("GVCF_INPUT=true")

shell(" ".join(args))
