import os
import shlex

from snakemake.shell import shell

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
shell(cmd)
