"""对应 WARP MongoAlignToMtRegShiftedAndMetrics：Round 2 比对到自参考及偏移自参考并统计覆盖度。

输出目录命名约定（suffix 默认 .self.ref）：
  <sample><suffix>.remap.bam / .bai                  # 重比对到自参考 chrM
  <sample><suffix>.remap_pre_mt_filt.bam / .bai      # 重比对到 mt+NUMT 自参考（用于 NUMT QC）
  <sample><suffix>.remap.shifted.bam / .bai          # 重比对到偏移自参考 chrM
  <sample><suffix>.remap.shifted_pre_mt_filt.bam / .bai
  <sample><suffix>.remap.metrics / .shifted.metrics  # 重复率指标
  <sample><suffix>_r2_wgs_metrics.txt / _r2_wgs_theoretical_sensitivity.txt
  <sample><suffix>_r2_mean_coverage.txt / _r2_median_coverage.txt
"""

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
p = snakemake.params
out_dir = str(snakemake.output[0])
sample = str(p.sample_base_name)
suffix = str(p.get("suffix", ".self.ref"))
n_cpu = int(p.get("n_cpu", 2))
threads = int(snakemake.threads)

picard = "java -Xms5000m -jar /usr/gitc/picard.jar"
bwa_cmd = "bwa mem -K 100000000 -p -v 3 -Y -t {}".format(threads)
base = os.path.join(out_dir, sample + suffix + ".remap")
qc_dir = str(p.get("qc_dir", out_dir))
wgs_metrics = os.path.join(qc_dir, sample + ".r2.wgs_metrics.txt")
theoretical = os.path.join(qc_dir, sample + ".r2.theoretical_sensitivity.txt")
mean_cov = os.path.join(qc_dir, sample + ".r2.mean_coverage.txt")
median_cov = os.path.join(qc_dir, sample + ".r2.median_coverage.txt")
read_length = int(p.get("read_length", 151))


def align_one(ref_cat, ref_mt, output_bam, pre_mt_filt_bam, metrics, bwa_log, mba_out):
    """对单一参考执行一次 SamToFastq -> BWA -> MergeBamAlignment -> MarkDuplicates -> SortSam -> ReorderSam。"""
    read_name = "READ_NAME_REGEX=" + q(str(p.read_name_regex)) if p.get("read_name_regex") else ""
    return "\n".join([
        "/usr/gitc/bwa index " + q(ref_cat),
        " ".join([picard, "SamToFastq", "INPUT=" + q(inp.input_bam),
                  "FASTQ=/dev/stdout", "INTERLEAVE=true", "NON_PF=true"]) +
        " | " + "/usr/gitc/" + bwa_cmd + " /dev/stdin - 2> " + q(bwa_log) + " | " +
        " ".join([
            picard, "MergeBamAlignment",
            "VALIDATION_STRINGENCY=SILENT", "EXPECTED_ORIENTATIONS=FR",
            "ATTRIBUTES_TO_RETAIN=X0", "ATTRIBUTES_TO_REMOVE=NM", "ATTRIBUTES_TO_REMOVE=MD",
            "ALIGNED_BAM=/dev/stdin", "UNMAPPED_BAM=" + q(inp.input_bam),
            "OUTPUT=" + q(mba_out), "REFERENCE_SEQUENCE=" + q(ref_cat),
            "PAIRED_RUN=true", "SORT_ORDER=unsorted", "IS_BISULFITE_SEQUENCE=false",
            "ALIGNED_READS_ONLY=false", "CLIP_ADAPTERS=false", "MAX_RECORDS_IN_RAM=2000000",
            "ADD_MATE_CIGAR=true", "MAX_INSERTIONS_OR_DELETIONS=-1",
            "PRIMARY_ALIGNMENT_STRATEGY=MostDistant", "PROGRAM_RECORD_ID=bwamem",
            "PROGRAM_GROUP_NAME=bwamem", "UNMAPPED_READ_STRATEGY=COPY_TO_TAG",
            "ALIGNER_PROPER_PAIR_FLAGS=true", "UNMAP_CONTAMINANT_READS=true",
            "ADD_PG_TAG_TO_READS=false",
        ]),
        " ".join([picard, "MarkDuplicates", "INPUT=" + q(mba_out),
                  "OUTPUT=" + q(os.path.join(out_dir, "md_tmp.bam")),
                  "METRICS_FILE=" + q(metrics), "VALIDATION_STRINGENCY=SILENT",
                  "OPTICAL_DUPLICATE_PIXEL_DISTANCE=2500",
                  "ASSUME_SORT_ORDER=queryname", "CLEAR_DT=false",
                  "ADD_PG_TAG_TO_READS=false"] + ([read_name] if read_name else [])),
        " ".join([picard, "SortSam", "INPUT=" + q(os.path.join(out_dir, "md_tmp.bam")),
                  "OUTPUT=" + q(pre_mt_filt_bam), "SORT_ORDER=coordinate",
                  "CREATE_INDEX=true", "MAX_RECORDS_IN_RAM=300000"]),
        " ".join([picard, "ReorderSam", "I=" + q(pre_mt_filt_bam), "O=" + q(output_bam),
                  "REFERENCE=" + q(ref_mt), "ALLOW_INCOMPLETE_DICT_CONCORDANCE=true",
                  "CREATE_INDEX=true"]),
    ])


wgs_args = [
    picard, "CollectWgsMetrics",
    "INPUT=" + q(base + ".bam"),
    "INTERVALS=" + q(inp.mt_interval_list),
    "VALIDATION_STRINGENCY=SILENT",
    "REFERENCE_SEQUENCE=" + q(inp.mt),
    "OUTPUT=" + q(wgs_metrics),
    "USE_FAST_ALGORITHM=true",
    "READ_LENGTH=" + str(read_length),
    "INCLUDE_BQ_HISTOGRAM=true",
    "THEORETICAL_SENSITIVITY_OUTPUT=" + q(theoretical),
]
if p.get("coverage_cap"):
    wgs_args.append("COVERAGE_CAP=" + str(int(p.coverage_cap)))

r_code = (
    "df <- read.table({wgs}, skip=6, header=TRUE, stringsAsFactors=FALSE, sep='\t', nrows=1); "
    "write.table(floor(df[,'MEAN_COVERAGE']), {mean}, quote=F, col.names=F, row.names=F); "
    "write.table(df[,'MEDIAN_COVERAGE'], {median}, quote=F, col.names=F, row.names=F)"
).format(wgs=q(wgs_metrics), mean=q(mean_cov), median=q(median_cov))

cmd = "\n".join([
    "set -o pipefail",
    "set -e",
    "mkdir -p " + q(out_dir),
    "mkdir -p " + q(qc_dir),
    align_one(inp.mt_cat, inp.mt, base + ".bam", base + "_pre_mt_filt.bam",
              os.path.join(qc_dir, sample + ".r2.duplicate_metrics.txt"),
              base + ".bwa.stderr.log", os.path.join(out_dir, "mba.bam")),
    align_one(inp.mt_shifted_cat, inp.mt_shifted, base + ".shifted.bam",
              base + ".shifted_pre_mt_filt.bam",
              os.path.join(qc_dir, sample + ".r2.shifted.duplicate_metrics.txt"),
              base + ".shifted.bwa.stderr.log", os.path.join(out_dir, "mba.shifted.bam")),
    " ".join(wgs_args),
    "R --vanilla -e " + q(r_code),
])

run_shell(cmd)
