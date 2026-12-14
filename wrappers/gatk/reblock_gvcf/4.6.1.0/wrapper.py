import os
import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """Execute a shell command with stdout/stderr redirected to the rule's log."""
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


q = shlex.quote
vcf = snakemake.input.vcf
index = snakemake.input.index
# 不能像docker一样直接在工作目录建立新文件
# 否则容易导致工作目录充满文件
# vcf_name = os.path.basename(vcf)
# index_name = os.path.basename(index)

cmd = f"""
set -e
# ln -sf {q(vcf)} {q(vcf_name)}
# ln -sf {q(index)} {q(index_name)}

gatk --java-options "-Xms3000m -Xmx3000m" \\
  ReblockGVCF \\
  -R {q(snakemake.input.ref_fasta)} \\
  -V {q(vcf)} \\
  -do-qual-approx \\
  --floor-blocks -GQB 20 -GQB 30 -GQB 40 \\
  -O {q(snakemake.output[0])}
"""

# run
run_shell(cmd)
