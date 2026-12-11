import shlex

from snakemake.shell import shell

q = shlex.quote
args = [
    "java",
    "-Xms2000m",
    "-Xmx2500m",
    "-jar", "/biosoft/bin/picard.jar",
    "MergeVcfs",
]
args += ["INPUT=" + q(vcf) for vcf in snakemake.input.vcfs]
args.append("OUTPUT=" + q(snakemake.output.vcf))
shell(" ".join(args))
