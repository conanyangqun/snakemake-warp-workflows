import os
import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """
    Execute a shell command with stdout/stderr redirected to the rule's log.
    """
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


q = shlex.quote
i = snakemake.input
o = snakemake.output

# 根据输出创建临时目录
tmp = os.path.join(os.path.dirname(str(o.bed)), "contamination_subset.tmp")
os.makedirs(tmp, exist_ok=True)

# 具体执行的命令
# TODO: 核对命令是否与warp一致
run_shell(
    "bedtools intersect -a {ud} -b {target} -wa -header > {ud_out}\n"
    "bedtools intersect -a {bed} -b {target} -wa -header > {bed_out}\n"
    "cp {mu} {mu_out}".format(
        ud=q(i.ud),
        bed=q(i.bed),
        target=q(i.target_intervals),
        mu=q(i.mu),
        ud_out=q(o.ud),
        bed_out=q(o.bed),
        mu_out=q(o.mu),
    )
)
