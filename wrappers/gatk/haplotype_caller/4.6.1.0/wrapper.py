import shlex

from snakemake.shell import shell

q = shlex.quote
make_gvcf = snakemake.params.make_gvcf
make_bamout = snakemake.params.make_bamout

args = [
    "gatk",
    "--java-options",
    '"-Xms6000m -Xmx8000m -XX:GCTimeLimit=50 -XX:GCHeapFreeLimit=10"',
    "HaplotypeCaller",
    "-R", q(snakemake.input.ref_fasta),
    "-I", q(snakemake.input.bam),
    "-L", q(snakemake.input.intervals),
    "-O", q(snakemake.output.vcf),
    "-contamination", str(snakemake.params.contamination),
    "-G", "StandardAnnotation",
    "-G", "StandardHCAnnotation",
]
if make_gvcf:
    args += ["-G", "AS_StandardAnnotation"]

# GQB
for qb in (10, 20, 30, 40, 50, 60, 70, 80, 90):
    args += ["-GQB", str(qb)]
if make_gvcf:
    args += ["-ERC", "GVCF"]
if make_bamout:
    args += ["-bamout", q(snakemake.output.bamout)]
cmd = " ".join(args) + "\ntouch " + q(snakemake.output.bamout)

# run
shell(cmd)
