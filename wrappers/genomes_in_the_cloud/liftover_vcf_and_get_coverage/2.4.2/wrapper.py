"""对应 WARP MongoLiftoverVCFAndGetCoverage：Round 2 VCF 回提至 hg38 并生成自参考逐碱基覆盖度。

输出目录命名约定（self_suffix 默认 .self.ref）：
  <sample><self_suffix>.split.selfToRef.final.vcf        # 最终 VCF（hg38 坐标）
  <sample><self_suffix>.split.selfToRef.rejected.vcf     # 初次 liftover 拒绝的 VCF
  <sample><self_suffix>.split_fix_liftover.log           # Hail 修复日志
  <sample><self_suffix>.split.per_base_coverage.tsv      # 自参考逐碱基覆盖度
  <sample><self_suffix>.split.round2liftover.deletions_coverage.tsv
  <sample><self_suffix>.split.round2liftover.all_int_outputs.final.txt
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


def render(template: str, mapping: dict) -> str:
    """用 shlex.quote 后的路径替换模板中的 __KEY__ 占位符。"""
    result = template
    for key, value in mapping.items():
        result = result.replace("__" + key + "__", shlex.quote(str(value)))
    return result


q = shlex.quote
inp = snakemake.input
p = snakemake.params
out_dir = str(snakemake.output[0])
sample = str(p.sample_name)
self_suffix = str(p.get("self_suffix", ".self.ref"))
n_shift = int(p.get("n_shift", 8000))
picard = "java -jar /usr/gitc/picard.jar"

base = os.path.join(out_dir, sample + self_suffix + ".split")
logging = base + "_fix_liftover.log"
pre_vcf = base + ".selfToRef.pre.vcf"
rejected_pre = base + ".selfToRef.rejected.pre.vcf"
rejected_vcf = base + ".selfToRef.rejected.vcf"
final_vcf = base + ".selfToRef.final.vcf"
per_base_coverage = base + ".per_base_coverage.tsv"
all_int_final = base + ".round2liftover.all_int_outputs.final.txt"
n_ref_pass_thru = os.path.join(out_dir, sample + "_n_ref_pass_thru.txt")
n_pass = os.path.join(out_dir, sample + "_n_pass.txt")
n_final_pass = os.path.join(out_dir, sample + "_n_final_pass.txt")

r_code = """R --vanilla <<CODE
  full_fasta <- readLines("__MT_SELF__")
  nlen <- nchar(paste0(full_fasta[2:length(full_fasta)],collapse=''))
  nshift <- __N_SHIFT__
  shift_back <- function(x) {
    if (x < (nlen-nshift+1)) return(x + nshift) else return(x - (nlen-nshift))
  }
  control_region_shifted <- read.table("control_region_shifted.tsv", header=T)
  shifted_back <- sapply(control_region_shifted[,"pos"], shift_back)
  control_region_shifted[,"pos"] <- shifted_back
  beginning <- subset(control_region_shifted, control_region_shifted[,'pos'] < 8000)
  end <- subset(control_region_shifted, control_region_shifted[,'pos'] > 8000)
  non_control_region <- read.table("non_control_region.tsv", header=T)
  combined_table <- rbind(beginning, non_control_region, end)
  write.table(combined_table, "__PER_BASE_COVERAGE__", row.names=F, col.names=T, quote=F, sep="\\t")
CODE"""

mapping = {
    "NEW_SELF_REF_VCF": inp.new_self_ref_vcf,
    "REV_HOM_REF_VCF": inp.reversed_hom_ref_vcf,
    "REF_FILTERED_VCF": inp.original_filtered_vcf,
    "SELF_TO_REF_CHAIN": inp.chain_self_to_ref,
    "REF_TO_SELF_CHAIN": inp.chain_ref_to_self,
    "MT_SELF": inp.mt_self,
    "MT_SELF_FAI": inp.mt_self_index,
    "MT_SELF_SHIFTED": inp.mt_self_shifted,
    "REF_FASTA": inp.ref_fasta,
    "REF_FASTA_INDEX": inp.ref_fasta_index,
    "SELF_CONTROL": inp.self_control_region_shifted_reference_interval_list,
    "SELF_NON_CONTROL": inp.self_non_control_region_interval_list,
    "SELF_BAM": inp.input_bam_regular_ref,
    "SELF_SHIFTED_BAM": inp.input_bam_shifted_ref,
    "HAIL_LIFTOVER": inp.HailLiftover,
    "BASE": base,
    "LOGGING": logging,
    "PRE_VCF": pre_vcf,
    "REJECTED_PRE": rejected_pre,
    "REJECTED_VCF": rejected_vcf,
    "FINAL_VCF": final_vcf,
    "PER_BASE_COVERAGE": per_base_coverage,
    "N_REF_PASS_THRU": n_ref_pass_thru,
    "N_PASS": n_pass,
    "N_FINAL_PASS": n_final_pass,
    "ALL_INT_FINAL": all_int_final,
    "SAMPLE_NAME": sample,
    "N_SHIFT": n_shift,
    "PICARD": picard,
}

cmd = "\n".join([
    "set -e",
    "mkdir -p " + q(out_dir),
    "bgzip -c " + q(inp.new_self_ref_vcf) + " > " + q(inp.new_self_ref_vcf) + ".bgz && tabix " +
    q(inp.new_self_ref_vcf) + ".bgz",
    "tabix " + q(inp.reversed_hom_ref_vcf),
    "bcftools isec -p intersected_vcfs -Ov " + q(inp.new_self_ref_vcf) + ".bgz " +
    q(inp.reversed_hom_ref_vcf),
    "export private_to_rev_hom_ref=$(cat ./intersected_vcfs/0001.vcf | grep -c '^chrM' || true)",
    'if [ "$private_to_rev_hom_ref" -ne 0 ]; then echo "ERROR: variants private to reversed hom ref VCF"; exit 1; fi',
    " ".join([picard, "LiftoverVcf", "I=./intersected_vcfs/0000.vcf",
              "O=" + q(pre_vcf), "R=" + q(inp.ref_fasta),
              "CHAIN=" + q(inp.chain_self_to_ref), "REJECT=" + q(rejected_pre)]),
    " ".join([picard, "MergeVcfs", "I=" + q(rejected_pre),
              "I=./intersected_vcfs/0002.vcf", "O=" + q(rejected_vcf)]),
    "sed -e 's/^chr//' " + q(inp.original_filtered_vcf) +
    " | awk '{OFS=\"\\t\"; if (!/^#/){print $1,$2-(length($4)>1 ? 0 : 1),$2-1+length($4),$4\"/\"$5,\"+\",length($4),length($5)}}' > filtered.bed",
    "sed -e 's/^chr//' " + q(pre_vcf) +
    " | awk '{OFS=\"\\t\"; if (!/^#/){print $1,$2-(length($4)>1 ? 0 : 1),$2-1+length($4),$4\"/\"$5,\"+\",length($4),length($5)}}' > success.bed",
    "export n_ref_pass_thru=$(bedtools intersect -a filtered.bed -b success.bed | awk '{OFS=\"\\t\"; if (($7 == 1)) {print}}' | wc -l | tr -d ' ')",
    "echo $n_ref_pass_thru > " + q(n_ref_pass_thru),
    'if [ "$n_ref_pass_thru" -ne 0 ]; then echo "ERROR: unexpected pass-through variants"; exit 1; fi',
    "export n_filtered=$(grep -c '^chrM' " + q(inp.original_filtered_vcf) + " || true)",
    "export n_original=$(grep -c '^chrM' " + q(inp.new_self_ref_vcf) + " || true)",
    "export n_pass=$(grep -c '^chrM' " + q(pre_vcf) + " || true)",
    "export n_rejected=$(grep -c '^chrM' " + q(rejected_vcf) + " || true)",
    "export n_pass_rejected=$((n_pass + n_rejected))",
    "echo $n_pass > " + q(n_pass),
    'if [ "$n_filtered" -gt "$n_rejected" ]; then echo "ERROR: too few rejected variants"; exit 1; fi',
    'if [ "$n_pass_rejected" -ne "$n_original" ]; then echo "ERROR: records lost"; exit 1; fi',
    "python3.7 " + q(inp.HailLiftover),
    "  --vcf-file " + q(rejected_vcf),
    "  --success-vcf-file " + q(pre_vcf),
    "  --self-homoplasmies " + q(inp.reversed_hom_ref_vcf),
    "  --individual-name " + q(sample),
    "  --self-to-ref-chain " + q(inp.chain_self_to_ref),
    "  --ref-to-self-chain " + q(inp.chain_ref_to_self),
    "  --self-fasta " + q(inp.mt_self),
    "  --self-fai " + q(inp.mt_self_index),
    "  --reference-fasta " + q(inp.ref_fasta),
    "  --reference-fai " + q(inp.ref_fasta_index),
    "  --output-prefix " + q(base + ".round2liftover"),
    "  --export-homoplasmic-deletions-coverage",
    "  --output-txt-for-wdl",
    "  --logging " + q(logging),
    "bgzip -cd " + q(base + ".round2liftover.rejected.vcf.bgz") + " > " + q(base + ".round2liftover.rejected.vcf"),
    "bgzip -cd " + q(base + ".round2liftover.fixed.vcf.bgz") + " > " + q(base + ".round2liftover.fixed.vcf"),
    "bgzip -cd " + q(base + ".round2liftover.updated_success.vcf.bgz") + " > " + q(base + ".round2liftover.updated_success.vcf"),
    " ".join([picard, "MergeVcfs",
              "I=" + q(base + ".round2liftover.updated_success.vcf"),
              "I=" + q(base + ".round2liftover.fixed.vcf"),
              "O=" + q(final_vcf)]),
    "export n_final_pass=$(grep -c '^chrM' " + q(final_vcf) + " || true)",
    "echo $n_final_pass > " + q(n_final_pass),
    " ".join([picard, "CollectHsMetrics", "I=" + q(inp.input_bam_regular_ref),
              "R=" + q(inp.mt_self), "PER_BASE_COVERAGE=non_control_region.tsv",
              "O=non_control_region.metrics", "TI=" + q(inp.self_non_control_region_interval_list),
              "BI=" + q(inp.self_non_control_region_interval_list),
              "COVMAX=20000", "SAMPLE_SIZE=1"]),
    " ".join([picard, "CollectHsMetrics", "I=" + q(inp.input_bam_shifted_ref),
              "R=" + q(inp.mt_self_shifted), "PER_BASE_COVERAGE=control_region_shifted.tsv",
              "O=control_region_shifted.metrics", "TI=" + q(inp.self_control_region_shifted_reference_interval_list),
              "BI=" + q(inp.self_control_region_shifted_reference_interval_list),
              "COVMAX=20000", "SAMPLE_SIZE=1"]),
    render(r_code, mapping),
    "paste -d \"\\t\" " + q(base + ".round2liftover.all_int_outputs.txt") +
    " <(printf 'n_liftover_changed_selfref_and_passed\\n$(cat " + q(n_ref_pass_thru) + ")\\n')" +
    " <(printf 'n_liftover_r1_pass\\n$(cat " + q(n_pass) + ")\\n')" +
    " <(printf 'n_liftover_r2_pass\\n$(cat " + q(n_final_pass) + ")\\n') > " + q(all_int_final),
])

run_shell(cmd)
