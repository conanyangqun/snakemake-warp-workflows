import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """Execute a shell command with stdout/stderr redirected to the rule's log."""
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


# 后续考虑多样本共享ref缓存

q = shlex.quote
cram_version = snakemake.params.get("cram_version", '3.1')
cmd = f"""
set -e
set -o pipefail

samtools view  \
  -O cram,version={cram_version} \
  -T {q(snakemake.input.ref_fasta)} {q(snakemake.input.bam)} \\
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
run_shell(cmd)
