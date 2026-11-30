import shlex

from snakemake.shell import shell

q = shlex.quote
cmd = f"""
set -euo pipefail
samtools view -C -T {q(snakemake.input.ref_fasta)} {q(snakemake.input.bam)} \\
  | tee {q(snakemake.output.cram)} \\
  | md5sum | awk '{{print $1}}' > {q(snakemake.output.md5)}
seq_cache_populate.pl -root ./ref/cache {q(snakemake.input.ref_fasta)}
export REF_PATH=:
export REF_CACHE=./ref/cache/%2s/%2s/%s
samtools index {q(snakemake.output.cram)}
"""
shell(cmd)
