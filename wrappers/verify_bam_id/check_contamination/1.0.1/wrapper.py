import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """Execute a shell command with stdout/stderr redirected to the rule's log."""
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


q = shlex.quote
p = snakemake.params
disable = "--DisableSanityCheck" if p.disable_sanity_check else ""

cmd = f"""
set -e
/usr/gitc/VerifyBamID \\
  --Verbose \\
  --NumPC 4 \\
  --Output {q(p.output_prefix)} \\
  --BamFile {q(snakemake.input.bam)} \\
  --Reference {q(snakemake.input.ref_fasta)} \\
  --UDPath {q(snakemake.input.ud)} \\
  --MeanPath {q(snakemake.input.mu)} \\
  --BedPath {q(snakemake.input.bed)} \\
  {disable} \\
  1>/dev/null

python3 - {q(p.output_prefix + ".selfSM")} {q(snakemake.output.contamination)} {p.contamination_underestimation_factor} <<'PY'
import csv
import sys

selfsm, out, factor = sys.argv[1], sys.argv[2], float(sys.argv[3])
with open(selfsm) as handle:
    rows = list(csv.DictReader(handle, delimiter="\\t"))
if len(rows) != 1:
    sys.exit("Expected exactly one row in selfSM")
row = rows[0]
if float(row["FREELK0"]) == 0 and float(row["FREELK1"]) == 0:
    sys.exit("Zero likelihoods: bam is too shallow or aligned to the wrong reference")
with open(out, "w") as handle:
    handle.write(str(float(row["FREEMIX"]) / factor) + "\\n")
PY
"""
run_shell(cmd)
