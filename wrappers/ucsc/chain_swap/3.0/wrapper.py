"""对应 WARP ChainSwap：交换 chain 文件的参考与目标。"""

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
p = snakemake.params

cmd = "set -e\nchainSwap " + q(inp.source_chain) + " " + q(out.chain)
run_shell(cmd)
