import shlex

from snakemake.shell import shell

q = shlex.quote
args = [
    "gatk", "--java-options", "-Xms6000m -Xmx8000m -XX:GCTimeLimit=50 -XX:GCHeapFreeLimit=10",
    "HaplotypeCaller",
    "-R", q(snakemake.input.ref_fasta),
    "-I", q(snakemake.input.bam),
    "-L", q(snakemake.input.intervals),
    "-O", q(snakemake.output.vcf),
    "-contamination", str(snakemake.params.contamination),
    "-G", "StandardAnnotation",
    "-G", "StandardHCAnnotation",
    "-G", "AS_StandardAnnotation",
]
for qb in (10, 20, 30, 40, 50, 60, 70, 80, 90):
    args += ["-GQB", str(qb)]
args += ["-ERC", "GVCF"]
shell(" ".join(args))
