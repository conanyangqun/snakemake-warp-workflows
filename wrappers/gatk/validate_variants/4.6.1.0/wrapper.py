import shlex

from snakemake.shell import shell

q = shlex.quote
args = [
    "gatk", "--java-options", "-Xms5000m -Xmx5000m", "ValidateVariants",
    "-V", q(snakemake.input.vcf),
    "-R", q(snakemake.input.ref_fasta),
    "-L", q(snakemake.input.calling_intervals),
    "--validation-type-to-exclude", "ALLELES",
    "--dbsnp", q(snakemake.input.dbsnp),
]
if getattr(snakemake.params, "is_gvcf", True):
    args.append("-gvcf")
if snakemake.params.extra_args:
    args.append(snakemake.params.extra_args)
cmd = " ".join(args) + "\ntouch " + q(snakemake.output[0])
shell(cmd)
