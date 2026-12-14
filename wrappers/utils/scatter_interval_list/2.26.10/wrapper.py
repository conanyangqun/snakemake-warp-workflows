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

cmd = f"""
set -e

# 临时目录
picard_out=$(mktemp -d picard_out.XXXXXXXX)
trap 'rm -rf "$picard_out"' EXIT

java -Xms1000m -Xmx1500m -jar /biosoft/bin/picard.jar \\
  IntervalListTools \\
  SCATTER_COUNT={p.scatter_count} \\
  SUBDIVISION_MODE=BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW \\
  UNIQUE=true \\
  SORT=true \\
  BREAK_BANDS_AT_MULTIPLES_OF={p.break_bands_at_multiples_of} \\
  INPUT={q(snakemake.input.intervals)} \\
  OUTPUT="$picard_out"


python3 - {q(snakemake.output[0])} "$picard_out" <<'PY'
import glob
import os
import shutil
import sys

outdir = sys.argv[1]
picard_out = sys.argv[2]
os.makedirs(outdir, exist_ok=True)
intervals = sorted(glob.glob(os.path.join(picard_out, "*", "*.interval_list")))
if not intervals:
    sys.exit("IntervalListTools produced no interval lists")
for i, src in enumerate(intervals):
    dst = os.path.join(outdir, "interval_{{}}.interval_list".format(i + 1))
    shutil.copy(src, dst)
print("scattered into {{}} interval lists".format(len(intervals)))
PY
"""

# run
run_shell(cmd)
