import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """Execute a shell command with stdout/stderr redirected to the rule's log."""
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


q = shlex.quote

cmd = f"""
python3 - {q(snakemake.input.ref_dict)} {q(snakemake.output.grouping)} {q(snakemake.output.grouping_with_unmapped)} <<'PY'
import sys

ref_dict, grouping_out, unmapped_out = sys.argv[1:4]
sequences = []
with open(ref_dict) as handle:
    for line in handle:
        if line.startswith("@SQ"):
            fields = line.rstrip("\\n").split("\\t")
            # (Sequence_name, Sequence_Length)
            sequences.append((fields[1].split("SN:", 1)[1], int(fields[2].split("LN:", 1)[1])))
longest = max(length for _, length in sequences)
hg38_protection_tag = ":1+"
rows = []
row = [sequences[0][0] + hg38_protection_tag] # 每一行有多个chr
size = sequences[0][1]
for name, length in sequences[1:]:
    if size + length <= longest:
        size += length
        row.append(name + hg38_protection_tag)
    else:
        rows.append(row)
        row = [name + hg38_protection_tag] # 新一行
        size = length
rows.append(row) # 确保最后一行
with open(grouping_out, "w") as handle:
    handle.write("\\n".join("\\t".join(r) for r in rows) + "\\n")
with open(unmapped_out, "w") as handle:
    handle.write("\\n".join("\\t".join(r) for r in rows + [["unmapped"]]) + "\\n")
PY
"""
run_shell(cmd)
