import shlex

from snakemake.shell import shell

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
            sequences.append((fields[1].split("SN:", 1)[1], int(fields[2].split("LN:", 1)[1])))
longest = max(length for _, length in sequences)
protection = ":1+"
rows = []
row = [sequences[0][0] + protection]
size = sequences[0][1]
for name, length in sequences[1:]:
    if size + length <= longest:
        size += length
        row.append(name + protection)
    else:
        rows.append(row)
        row = [name + protection]
        size = length
rows.append(row)
with open(grouping_out, "w") as handle:
    handle.write("\\n".join("\\t".join(r) for r in rows) + "\\n")
with open(unmapped_out, "w") as handle:
    handle.write("\\n".join("\\t".join(r) for r in rows + [["unmapped"]]) + "\\n")
PY
"""
shell(cmd)
