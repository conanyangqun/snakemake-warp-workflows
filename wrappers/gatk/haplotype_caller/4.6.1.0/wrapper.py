import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """Execute a shell command with stdout/stderr redirected to the rule's log."""
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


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
run_shell(cmd)
