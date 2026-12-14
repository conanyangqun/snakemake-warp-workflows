import shlex

from snakemake.shell import shell


def run_shell(cmd: str) -> None:
    """Execute a shell command with stdout/stderr redirected to the rule's log."""
    logs = list(getattr(snakemake, "log", []))
    if logs:
        cmd = "exec > {} 2>&1\n{}".format(shlex.quote(str(logs[0])), cmd)
    shell(cmd)


q = shlex.quote
args = [
    "java",
    "-Dsamjdk.compression_level=" + str(snakemake.params.compression_level),
    "-jar",
    "/biosoft/bin/picard.jar",
    "MarkDuplicates",
]
args += ["INPUT=" + q(bam) for bam in snakemake.input.bams]
args += [
    "OUTPUT=" + q(snakemake.output.bam),
    "METRICS_FILE=" + q(snakemake.output.metrics),
    "VALIDATION_STRINGENCY=SILENT",
    "OPTICAL_DUPLICATE_PIXEL_DISTANCE=2500",
    'ASSUME_SORT_ORDER="queryname"',
    "CLEAR_DT=false",
    "ADD_PG_TAG_TO_READS=false",
]
run_shell(" ".join(args))

# warp中额外带以下参数，可选传入
"""
READ_NAME_REGEX=xxx
SORTING_COLLECTION_SIZE_RATIO=xxx
"""
