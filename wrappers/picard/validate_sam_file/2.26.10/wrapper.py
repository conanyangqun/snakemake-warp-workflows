import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """Execute a shell command with stdout/stderr redirected to the rule's log."""
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


q = shlex.quote
ignore = snakemake.params.get("ignore", None)
ignore_cmd = ""
if not ignore:
    ignore_cmd = "IGNORE=null"
else:
    if isinstance(ignore, str):
        ignore = [ignore]
    ignore_cmd = "IGNORE=" + ' IGNORE='.join(ignore)

def read_metric(path, column, skip_text=None):
    with open(path) as handle:
        lines = [
            line.rstrip("\n")
            for line in handle
            if line.strip() and not line.startswith("#")
        ]

    for index, line in enumerate(lines):
        header = line.split("\t")
        if column not in header:
            continue
        column_index = header.index(column) # 找到目标列
        for row_line in lines[index + 1:]:
            if skip_text and skip_text in row_line:
                continue
            row = row_line.split("\t")
            if column_index >= len(row):
                continue
            return float(row[column_index])

    raise ValueError("{} not found in {}".format(column, path))


duplication_rate = read_metric(
    snakemake.input.duplication_metrics_file, "PERCENT_DUPLICATION"
)
chimerism_rate = read_metric(
    snakemake.input.chimerism_metrics_file, "PCT_CHIMERAS", skip_text="OF_PAIR"
)
is_outlier_data = (
    duplication_rate > snakemake.params.max_duplication_rate
    or chimerism_rate > snakemake.params.max_chimerism_rate
)

args = [
    "java",
    "-Xms2000m",
    "-Xmx3000m",
    "-jar",
    "/biosoft/bin/picard.jar",
    "ValidateSamFile",
    "INPUT=" + q(snakemake.input.bam),
    "OUTPUT=" + q(snakemake.output[0]),
    "MAX_OUTPUT={}".format(snakemake.params.get('max_output')) if snakemake.params.get('max_output') else "",
    ignore_cmd,
    "MODE=VERBOSE",
    "SKIP_MATE_VALIDATION=" + ("true" if is_outlier_data else "false"),
    "IS_BISULFITE_SEQUENCED=false",
]

# reference.
if snakemake.input.get("ref_fasta"):
    args.append("REFERENCE_SEQUENCE=" + q(snakemake.input.ref_fasta))

run_shell(" ".join(args))
