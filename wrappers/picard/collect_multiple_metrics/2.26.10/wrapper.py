import shlex

from snakemake.shell import shell

q = shlex.quote
p = snakemake.params
args = [
    "java", "-Xms5000m", "-Xmx6500m", "-jar", "/usr/picard/picard.jar",
    "CollectMultipleMetrics",
    "INPUT=" + q(snakemake.input.bam),
    "OUTPUT=" + q(p.output_prefix),
    "ASSUME_SORTED=" + str(p.assume_sorted).lower(),
    "PROGRAM=null",
]
args += ["PROGRAM=" + q(prog) for prog in p.programs]
args.append("METRIC_ACCUMULATION_LEVEL=null")
args += ["METRIC_ACCUMULATION_LEVEL=" + q(level) for level in p.levels]
if snakemake.input.get("ref_fasta"):
    args.append("REFERENCE_SEQUENCE=" + q(snakemake.input.ref_fasta))
if getattr(p, "collect_gc_bias_metrics", False):
    args.append('PROGRAM="CollectGcBiasMetrics"')

touch = "touch " + " ".join(q(out) for out in snakemake.output)
shell(touch + "\n" + " ".join(args))
