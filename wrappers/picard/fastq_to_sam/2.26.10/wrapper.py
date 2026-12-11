import shlex

from snakemake.shell import shell

q = shlex.quote
p = snakemake.params
# 优化
# 不要在wrapper中写死picard的路径
args = [
    "java", "-Xmx4g", "-jar", "/biosoft/bin/picard.jar", "FastqToSam",
    "F1=" + q(snakemake.input.fq1),
]
if snakemake.input.get("fq2"):
    args.append("F2=" + q(snakemake.input.fq2))
args.extend([
    "O=" + q(snakemake.output[0]),
    "SM=" + q(p.sample),
    "LB=" + q(p.library),
    "PU=" + q(p.platform_unit),
    "PL=" + q(p.platform),
    "RG=" + q(p.rg_id),
    "SORT_ORDER=unsorted",
])
shell(" ".join(args))
