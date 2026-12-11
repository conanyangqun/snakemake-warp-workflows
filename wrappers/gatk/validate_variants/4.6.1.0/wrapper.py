import shlex

from snakemake.shell import shell

q = shlex.quote
args = [
    "gatk",
    "--java-options", '"-Xms5000m -Xmx5000m"',
    "ValidateVariants",
    "-V", q(snakemake.input.vcf),
    "-R", q(snakemake.input.ref_fasta),
    "-L", q(snakemake.input.calling_intervals),
    "--validation-type-to-exclude", "ALLELES",
    "--dbsnp", q(snakemake.input.dbsnp),
]

# GVCF
if getattr(snakemake.params, "is_gvcf", True):
    args.append("-gvcf")

# extra args
if snakemake.params.extra_args:
    args.append(snakemake.params.extra_args)

# 生成标志文件
cmd = " ".join(args) + "\ntouch " + q(snakemake.output[0])

# 运行
shell(cmd)
