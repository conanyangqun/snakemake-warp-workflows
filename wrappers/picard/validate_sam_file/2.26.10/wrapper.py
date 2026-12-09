import shlex

from snakemake.shell import shell

q = shlex.quote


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
        column_index = header.index(column)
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
    "java", "-Xms2000m", "-Xmx3000m", "-jar", "/usr/picard/picard.jar",
    "ValidateSamFile",
    "INPUT=" + q(snakemake.input.bam),
    "OUTPUT=" + q(snakemake.output[0]),
    "MODE=VERBOSE",
    "IGNORE=MISSING_TAG_NM",
    "SKIP_MATE_VALIDATION=" + ("true" if is_outlier_data else "false"),
    "IS_BISULFITE_SEQUENCED=false",
]
if snakemake.input.get("ref_fasta"):
    args.append("REFERENCE_SEQUENCE=" + q(snakemake.input.ref_fasta))
if snakemake.input.get("previous_metrics"):
    args.append("METRICS_FILE=" + q(snakemake.input.previous_metrics))
shell(" ".join(args))
