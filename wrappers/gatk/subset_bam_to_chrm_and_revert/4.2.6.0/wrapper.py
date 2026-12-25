"""对应 WARP MongoSubsetBamToChrMAndRevert：子集化 WGS BAM/CRAM 并还原为 uBAM。"""

import os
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

mem = int(p.get("mem", 4))
command_mem = mem * 1000 - 500
java = 'gatk --java-options "-Xmx{}m"'.format(command_mem)
work = os.path.dirname(os.path.abspath(out.bam))
sample_prefix = os.path.join(work, p.sample_name)
subset_bam = sample_prefix + ".bam"
rescued_bam = os.path.join(work, "rescued.bam")
read_list = os.path.join(work, "read_list.txt")
validation = os.path.join(work, "validation.txt")

args = [
    java, "PrintReads",
    "-R", q(inp.ref_fasta),
    "-L", q(inp.mt_interval_list),
    "-L", q(inp.nuc_interval_list),
    "--read-filter", "MateOnSameContigOrNoMappedMateReadFilter",
    "--read-filter", "MateUnmappedAndUnmappedReadFilter",
    "-I", q(inp.bam),
    "--read-index", q(inp.bai),
    "-O", q(subset_bam),
]
if p.get("printreads_extra_args"):
    args.append(str(p.printreads_extra_args))

revert_args = [
    java, "RevertSam",
    "-INPUT", q(rescued_bam),
    "-OUTPUT_BY_READGROUP", "false",
    "-OUTPUT", q(out.unmapped_bam),
    "-VALIDATION_STRINGENCY", "LENIENT",
    "-ATTRIBUTE_TO_CLEAR", "FT",
    "-ATTRIBUTE_TO_CLEAR", "CO",
    "-SORT_ORDER", "queryname",
    "-RESTORE_ORIGINAL_QUALITIES", "false",
]
if p.get("skip_restore_hardclips", False):
    revert_args.append("--RESTORE_HARDCLIPS false")

wgs_args = [
    java, "CollectWgsMetrics",
    "INPUT=" + q(subset_bam),
    "INTERVALS=" + q(inp.mt_interval_list),
    "VALIDATION_STRINGENCY=SILENT",
    "REFERENCE_SEQUENCE=" + q(inp.ref_fasta),
    "OUTPUT=" + q(out.wgs_metrics),
    "USE_FAST_ALGORITHM=true",
    "READ_LENGTH=" + str(int(p.get("read_length", 151))),
    "INCLUDE_BQ_HISTOGRAM=true",
    "THEORETICAL_SENSITIVITY_OUTPUT=" + q(out.theoretical_sensitivity),
]
if p.get("coverage_cap"):
    wgs_args.append("COVERAGE_CAP=" + str(int(p.coverage_cap)))

mark_args = [
    java, "MarkDuplicates",
    "INPUT=" + q(subset_bam),
    "OUTPUT=" + q(os.path.join(work, "md.bam")),
    "METRICS_FILE=" + q(out.duplicate_metrics),
    "VALIDATION_STRINGENCY=SILENT",
    "OPTICAL_DUPLICATE_PIXEL_DISTANCE=2500",
    "ASSUME_SORT_ORDER=queryname",
    "CLEAR_DT=false",
    "ADD_PG_TAG_TO_READS=false",
]
if p.get("read_name_regex"):
    mark_args.append("READ_NAME_REGEX=" + q(str(p.read_name_regex)))

r_code = (
    "df <- read.table({wgs}, skip=6, header=TRUE, stringsAsFactors=FALSE, sep='\t', nrows=1); "
    "write.table(floor(df[,'MEAN_COVERAGE']), {mean}, quote=F, col.names=F, row.names=F); "
    "write.table(df[,'MEDIAN_COVERAGE'], {median}, quote=F, col.names=F, row.names=F)"
).format(wgs=q(out.wgs_metrics), mean=q(out.mean_coverage), median=q(out.median_coverage))

cmd = "\n".join([
    "set -e",
    "mkdir -p " + q(work),
    " ".join(args),
    "set +e",
    " ".join([java, "ValidateSamFile", "-INPUT", q(subset_bam), "-O", q(validation),
              "-M", "VERBOSE", "-IGNORE_WARNINGS", "true", "-MAX_OUTPUT", "9999999"]),
    "grep 'ERROR.*Mate not found for paired read' " + q(validation) +
    " | sed -e 's/ERROR::MATE_NOT_FOUND:Read name //g' "
    "| sed -e 's/, Mate not found for paired read//g' > " + q(read_list),
    "wc -l < " + q(read_list) + " | tr -d ' ' > " + q(out.reads_dropped),
    "if [ ! -s " + q(read_list) + " ]; then cp " + q(subset_bam) + " " + q(rescued_bam) +
    "; else " + " ".join([java, "FilterSamReads", "-I", q(subset_bam), "-O", q(rescued_bam),
                          "-READ_LIST_FILE", q(read_list), "-FILTER", "excludeReadList"]) + "; fi",
    " ".join(revert_args),
    "set -e",
    " ".join(wgs_args),
    "R --vanilla -e " + q(r_code),
    " ".join(mark_args),
    " ".join([java, "SortSam", "INPUT=" + q(os.path.join(work, "md.bam")),
              "OUTPUT=" + q(out.bam), "SORT_ORDER=coordinate", "CREATE_INDEX=true",
              "MAX_RECORDS_IN_RAM=300000"]),
])

run_shell(cmd)
