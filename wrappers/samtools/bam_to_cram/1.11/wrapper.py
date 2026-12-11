import shlex

from snakemake.shell import shell

# 后续考虑多样本共享ref缓存

q = shlex.quote
cmd = f"""
set -e
set -o pipefail

samtools view -C -T {q(snakemake.input.ref_fasta)} {q(snakemake.input.bam)} \\
  | tee {q(snakemake.output.cram)} \\
  | md5sum | awk '{{{{print $1}}}}' > {q(snakemake.output.md5)}

ref_cache=$(mktemp -d ref_cache.XXXXXXXX)
trap 'rm -rf "$ref_cache"' EXIT
seq_cache_populate.pl -root "$ref_cache" {q(snakemake.input.ref_fasta)}
export REF_PATH=:
export REF_CACHE="$ref_cache/%2s/%2s/%s"
samtools index {q(snakemake.output.cram)}
"""

# run
shell(cmd)
