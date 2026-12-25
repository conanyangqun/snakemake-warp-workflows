"""对应 WARP NucCoverageAtEveryBase：使用 Picard CollectHsMetrics 计算重比对前后的 NUMT 逐碱基覆盖度。"""

import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """Execute a shell command with stdout/stderr redirected to the rule's log."""
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


q = shlex.quote
inp = snakemake.input
out = snakemake.output
picard = "java -jar /usr/gitc/picard.jar"

cmd = "\n".join([
    "set -e",
    " ".join([picard, "CollectHsMetrics",
              "I=" + q(inp.input_bam_regular_ref), "R=" + q(inp.ref_fasta),
              "PER_BASE_COVERAGE=" + q(out.table_old_ref),
              "O=" + q(out.table_old_ref.replace(".tsv", ".metrics")),
              "TI=" + q(inp.nuc_interval_list), "BI=" + q(inp.nuc_interval_list),
              "COVMAX=20000", "SAMPLE_SIZE=1"]),
    " ".join([picard, "CollectHsMetrics",
              "I=" + q(inp.input_bam_self_ref), "R=" + q(inp.self_fasta),
              "PER_BASE_COVERAGE=" + q(out.table_new_self),
              "O=" + q(out.table_new_self.replace(".tsv", ".metrics")),
              "TI=" + q(inp.self_nuc_interval_list),
              "BI=" + q(inp.self_nuc_interval_list),
              "COVMAX=20000", "SAMPLE_SIZE=1"]),
    " ".join([picard, "CollectHsMetrics",
              "I=" + q(inp.input_bam_self_ref_shifted), "R=" + q(inp.self_shifted_fasta),
              "PER_BASE_COVERAGE=" + q(out.table_new_self_shifted),
              "O=" + q(out.table_new_self_shifted.replace(".tsv", ".metrics")),
              "TI=" + q(inp.self_nuc_interval_list_shifted),
              "BI=" + q(inp.self_nuc_interval_list_shifted),
              "COVMAX=20000", "SAMPLE_SIZE=1"]),
])

run_shell(cmd)
