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

# 与 WARP 的 GenerateSubsettedContaminationResources 保持一致：
# 1. 把 Picard interval list 转成 BED（去掉 @ 头行，起始坐标 -1）；
# 2. 用 bedtools intersect -c 统计每个污染位点与 target 的重叠数；
# 3. 用同一份重叠计数同步过滤 UD/bed/mu，只保留重叠数非 0 的位点；
# 4. 过滤后删除临时的计数列，恢复原始资源行。
cmd = f"""
set -e -o pipefail

tmpdir=$(mktemp -d)
trap 'rm -rf "$tmpdir"' EXIT

grep -vE '^@' {q(i.target_intervals)} |
    awk -v OFS='\\t' '$2=$2-1' > "$tmpdir/target.bed"

# contamination.bed 是 5 列，intersect -c 追加的重叠计数位于第 6 列
bedtools intersect -c -a {q(i.bed)} -b "$tmpdir/target.bed" |
    cut -f6 > "$tmpdir/overlap_counts.txt"

restrict_to_overlaps() {{{{
    WGS_FILE=$1
    EXOME_FILE=$2
    paste "$tmpdir/overlap_counts.txt" "$WGS_FILE" |
        grep -Ev '^0' |
        cut -f 2- > "$EXOME_FILE"
    echo "Generated $EXOME_FILE"
}}}}

restrict_to_overlaps {q(i.ud)} {q(o.ud)}
restrict_to_overlaps {q(i.bed)} {q(o.bed)}
restrict_to_overlaps {q(i.mu)} {q(o.mu)}
"""
run_shell(cmd)
