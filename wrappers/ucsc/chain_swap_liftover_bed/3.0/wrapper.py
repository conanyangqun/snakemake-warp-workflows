"""对应 WARP MongoChainSwapLiftoverBed：交换 chain、回提 blacklist BED 并建立索引。"""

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

cmd = "\n".join([
    "set -e",
    "chainSwap " + q(inp.source_chain) + " " + q(out.chain),
    "liftOver " + q(inp.input_bed) + " " + q(inp.source_chain) +
    " " + q(out.transformed_bed) + " " + q(out.rejected),
    "igvtools index " + q(out.transformed_bed),
])

run_shell(cmd)
