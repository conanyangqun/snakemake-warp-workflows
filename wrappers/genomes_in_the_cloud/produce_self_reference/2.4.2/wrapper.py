"""对应 WARP MongoProduceSelfReference：构建个性化自参考 FASTA、链文件与区间列表。

输出目录命名约定（suffix 默认 .self.ref，n_shift 默认 8000）：
  <sample><suffix>.fasta / .fasta.fai / .dict
  <sample>andNuc<suffix>.fasta / .fasta.fai / .dict
  <sample>NucOnly<suffix>.fasta / .fasta.fai / .dict
  <sample><suffix>.shifted_by_<n_shift>_bases.fasta / .fai / .dict
  <sample><suffix>.shifted_by_<n_shift>_bases.cat.fasta / .fai / .cat.dict
  reference_to_<sample>.chain / reference_to_<sample>NucOnly.chain
  <sample><suffix>.shifted_by_<n_shift>_bases.shift_back_<n_shift>_bases.chain
  <sample>.mtref.homoplasmies.vcf
  <sample><suffix>.reversed.selfRef.homoplasmies.vcf.bgz (+ .tbi)
  <sample><suffix>.reversed.withfilters.selfRef.homoplasmies.vcf.bgz (+ .tbi)
  <sample><suffix>.reversed.selfRef.shifted.homoplasmies.vcf.bgz (+ .tbi)
  <mt_intervals_basename>.<sample>.SelfRefLiftover.interval_list
  <noncontrol_basename>.<sample>.SelfRefLiftover.interval_list
  control_region_shifted.chrM.<sample>.SelfRefLiftover.interval_list
  <sample>.nuc.removed.txt / <sample>.mtdna_consensus_overlaps.txt / <sample>.nucdna_consensus_overlaps.txt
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
suffix = str(p.get("suffix", ".self.ref"))
n_shift = int(p.get("n_shift", 8000))
intertext = str(p.get("intertext", ""))
picard = "java -Xmx1000m -jar /usr/gitc/picard.jar"

mt_intervals_basename = os.path.basename(str(inp.mt_interval_list)).replace(".interval_list", "")
noncontrol_basename = os.path.basename(str(inp.non_control_region_interval_list)).replace(
    ".interval_list", ""
)
selfref_suffix = ".SelfRefLiftover.interval_list"

out = os.path.join(out_dir, sample)
basename = out + suffix
basename_both = out + "andNuc" + suffix
basename_nuc = out + "NucOnly" + suffix
shifted_basename = basename + ".shifted_by_{}_bases".format(n_shift)
shifted_basename_append = shifted_basename + ".cat"
mt_chain = os.path.join(out_dir, "reference_to_" + sample + ".chain")
nuc_chain = os.path.join(out_dir, "reference_to_" + sample + "NucOnly.chain")
filt_vcf = out + ".mtref.homoplasmies.vcf"
mt_fasta = basename + ".fasta"
nuc_mt_fasta = basename_both + ".fasta"
nuc_only_fasta = basename_nuc + ".fasta"
fasta_shifted = shifted_basename + ".fasta"
fasta_cat_shifted = shifted_basename_append + ".fasta"
chain_shifted = shifted_basename + ".shift_back_{}_bases.chain".format(n_shift)
chain_fwd_shifted = shifted_basename + ".shift_fwd_{}_bases.chain".format(n_shift)
mt_intervals = os.path.join(out_dir, mt_intervals_basename + "." + sample + selfref_suffix)
nonctrl_interval = os.path.join(out_dir, noncontrol_basename + "." + sample + selfref_suffix)
ctrl_interval = os.path.join(out_dir, "control_region_shifted.chrM." + sample + selfref_suffix)
vcf_bgz = basename + ".reversed.selfRef.homoplasmies.vcf.bgz"
vcf_filters_bgz = basename + ".reversed.withfilters.selfRef.homoplasmies.vcf.bgz"
vcf_shifted_bgz = basename + ".reversed.selfRef.shifted.homoplasmies.vcf.bgz"

mapping = {
    "MT_INTERVAL_LIST": inp.mt_interval_list,
    "NUC_INTERVAL_LIST": inp.nuc_interval_list,
    "MT_REF_FASTA": inp.mt_ref_fasta,
    "REF_FASTA": inp.ref_fasta,
    "FA_RENAMING": inp.fa_renaming_script,
    "CHECK_HOM_OVERLAP": inp.check_hom_overlap_script,
    "CHECK_VARIANT_BOUNDS": inp.variant_bounds_script,
    "INPUT_MT_VCF": inp.mt_vcf,
    "INPUT_NUC_VCF": inp.nuc_vcf,
    "MT_REF_FASTA_INDEX": inp.mt_ref_fasta_index,
    "SAMPLE": sample,
    "MT_CHAIN": mt_chain,
    "NUC_CHAIN": nuc_chain,
    "FILT_VCF": filt_vcf,
    "MT_FASTA": mt_fasta,
    "NUC_ONLY_FASTA": nuc_only_fasta,
    "NUC_MT_FASTA": nuc_mt_fasta,
    "FASTA_SHIFTED": fasta_shifted,
    "FASTA_CAT_SHIFTED": fasta_cat_shifted,
    "CHAIN_SHIFTED": chain_shifted,
    "CHAIN_FWD_SHIFTED": chain_fwd_shifted,
    "MT_INTERVALS": mt_intervals,
    "NONCTRL_INTERVAL": nonctrl_interval,
    "CTRL_INTERVAL": ctrl_interval,
    "VCF_BGZ": vcf_bgz,
    "VCF_FILTERS_BGZ": vcf_filters_bgz,
    "VCF_SHIFTED_BGZ": vcf_shifted_bgz,
    "N_SHIFT": n_shift,
    "BASENAME": basename,
    "BASENAME_BOTH": basename_both,
    "BASENAME_NUC": basename_nuc,
    "SHIFTED_BASENAME": shifted_basename,
    "SHIFTED_BASENAME_APPEND": shifted_basename_append,
    "PICARD": picard,
}

shift_r = """R --vanilla <<CODE
  full_fasta <- readLines("__MT_FASTA__")
  topline <- full_fasta[1]
  linelen <- nchar(full_fasta[2])
  n_shift <- __N_SHIFT__
  other_lines <- paste0(full_fasta[2:length(full_fasta)],collapse='')
  other_lines_shifted <- paste0(substr(other_lines, n_shift+1, nchar(other_lines)), substr(other_lines, 1, n_shift))
  len_chr <- nchar(other_lines_shifted)
  shifted_split <- substring(other_lines_shifted, seq(1, len_chr, linelen), unique(c(seq(linelen, len_chr, linelen), len_chr)))
  writeLines(c(topline, shifted_split), "__FASTA_SHIFTED__")

  total_len <- nchar(other_lines)
  sec1 <- paste(c('chain',9999,'chrM',total_len,'+', 0,total_len-n_shift, 'chrM', total_len, '+', n_shift, total_len, 1),collapse=' ')
  sec2 <- paste(c('chain',9999,'chrM',total_len,'+', total_len-n_shift,total_len, 'chrM', total_len, '+', 0, n_shift, 2),collapse=' ')
  writeLines(c(sec1, total_len-n_shift, '', sec2, n_shift, ''), "__CHAIN_SHIFTED__")

  sec1_f <- paste(c('chain',9999,'chrM',total_len,'+', n_shift,total_len, 'chrM', total_len, '+', 0, total_len-n_shift, 1),collapse=' ')
  sec2_f <- paste(c('chain',9999,'chrM',total_len,'+', 0, n_shift, 'chrM', total_len, '+', total_len-n_shift, total_len, 2),collapse=' ')
  writeLines(c(sec1_f, total_len-n_shift, '', sec2_f, n_shift, ''), "__CHAIN_FWD_SHIFTED__")
CODE"""

intervals_r = """R --vanilla <<CODE
  intervals <- readLines("__MT_INTERVAL_LIST__")
  intervals <- intervals[grep('^@', intervals, invert=T)]
  interval_names <- sapply(strsplit(intervals, '\\t'),function(x)x[5])
  new_header <- readLines("__BASENAME__.dict")
  lens <- sapply(interval_names, function(x)as.numeric(gsub('LN:','',strsplit(new_header[grep(paste0('^@SQ\\tSN:',x), new_header)[1]], '\\t')[[1]][3])))
  if(any(is.na(lens))) stop('ERROR: Some NUMT intervals were not found in the mt_andNuc sequence dictionary.')
  new_intervals <- c(new_header, paste(interval_names, 1, lens, '+', interval_names, sep='\\t'))
  writeLines(new_intervals, "__MT_INTERVALS__")
CODE"""

control_r = """R --vanilla <<CODE
  full_intervals <- readLines("__NONCTRL_INTERVAL__")
  correct_dict <- readLines("__SHIFTED_BASENAME__.dict")
  n_shift <- __N_SHIFT__
  if (length(full_intervals) > 3) stop('ERROR: there should be only 3 lines in interval list.')
  if ((length(grep('^@', full_intervals)) != 2) | (length(grep('^chrM', full_intervals)) != 1)) {
    stop('ERROR: there should be 2 comment lines and one interval line on chrM')
  }
  out_intervals <- c(full_intervals[1], correct_dict[2])
  split_line2 <- strsplit(out_intervals[2],'\\t')[[1]]
  this_len <- as.numeric(gsub('^LN:','',split_line2[grep('^LN', split_line2)[1]]))
  interval <- strsplit(full_intervals[3],'\\t')[[1]]
  new_end <- as.numeric(interval[2]) - 1 + this_len - n_shift
  new_start <- as.numeric(interval[3]) + 1 - n_shift
  interval[2:3] <- c(as.character(new_start), as.character(new_end))
  out_intervals <- c(out_intervals, paste0(interval, collapse='\\t'))
  writeLines(out_intervals, "__CTRL_INTERVAL__")
CODE"""

hail_py = """python3.7 <<CODE
import hail as hl

def fai_to_len(fai):
    with open(fai) as f:
        line = f.readline()
    return int(line.split('\\t')[1])

def check_vcf_integrity(mt):
    if sorted(list(mt.row_key)) != ['alleles', 'locus']:
        raise ValueError('VCFs must always be keyed by locus, alleles.')
    if mt.aggregate_rows(~hl.agg.all(hl.len(mt.alleles) == 2)):
        raise ValueError('This function only supports biallelic sites (run SplitMultiAllelics!)')
    if mt.aggregate_rows(~hl.agg.all(hl.is_defined(mt.locus))):
        raise ValueError('ERROR: locus must always be defined.')
    if mt.aggregate_rows(~hl.agg.all(hl.all(hl.map(hl.is_defined, mt.alleles)))):
        raise ValueError('ERROR: alleles should always be defined.')

def apply_conversion(mt, liftover_target, skip_flip=False):
    mt_lifted = mt.annotate_rows(new_locus = hl.liftover(mt.locus, liftover_target))
    if skip_flip:
        mt_lifted = mt_lifted.annotate_rows(allele_flip = mt_lifted.alleles)
    else:
        mt_lifted = mt_lifted.annotate_rows(allele_flip = hl.reversed(mt_lifted.alleles))
    mt_lifted = mt_lifted.key_rows_by().rename({'locus':'locus_orig', 'alleles':'alleles_orig'}).rename({'new_locus':'locus', 'allele_flip': 'alleles'}).key_rows_by('locus','alleles')
    mt_lifted = mt_lifted.drop('locus_orig', 'alleles_orig')
    return mt_lifted

target = hl.ReferenceGenome("target_self", ['chrM'], {'chrM':fai_to_len("__MT_FASTA__.fai")}, mt_contigs=['chrM'])
source = hl.ReferenceGenome('mtGRCh38', ['chrM'], {'chrM':fai_to_len("__MT_REF_FASTA_INDEX__")}, mt_contigs=['chrM'])
target.add_sequence("__MT_FASTA__", "__MT_FASTA__.fai")
source.add_sequence("__MT_REF_FASTA__", "__MT_REF_FASTA_INDEX__")
source.add_liftover("__MT_CHAIN__", "target_self")
shifted_target = hl.ReferenceGenome("target_self_shifted", ['chrM'], {'chrM':fai_to_len("__FASTA_SHIFTED__.fai")}, mt_contigs=['chrM'])
shifted_target.add_sequence("__FASTA_SHIFTED__", "__FASTA_SHIFTED__.fai")
target.add_liftover("__CHAIN_FWD_SHIFTED__", shifted_target)

mt_new = hl.import_vcf("__FILT_VCF__", reference_genome='mtGRCh38').select_entries()
check_vcf_integrity(mt_new)

mt_new_1 = mt_new.select_rows()
mt_lifted_target = apply_conversion(mt_new_1, "target_self")
check_vcf_integrity(mt_lifted_target)
hl.export_vcf(mt_lifted_target, "__VCF_BGZ__", tabix=True)

mt_new_2 = mt_new.select_rows('filters')
this_metadata = hl.get_vcf_metadata("__FILT_VCF__")
this_metadata = {'filter': this_metadata['filter']}
mt_lifted_target_withfilter = apply_conversion(mt_new_2, "target_self")
check_vcf_integrity(mt_lifted_target_withfilter)
hl.export_vcf(mt_lifted_target_withfilter, "__VCF_FILTERS_BGZ__", tabix=True, metadata=this_metadata)

mt_lifted_shifted_target = apply_conversion(mt_lifted_target, "target_self_shifted", skip_flip=True)
check_vcf_integrity(mt_lifted_shifted_target)
hl.export_vcf(mt_lifted_shifted_target, "__VCF_SHIFTED_BGZ__", tabix=True)
CODE"""

cmd = "\n".join([
    "set -e",
    "mkdir -p " + q(out_dir),
    " ".join([picard, "IntervalListTools", "SORT=true",
              "I=" + q(inp.mt_interval_list), "O=internal_mt.interval_list"]),
    " ".join([picard, "IntervalListTools", "SORT=true",
              "I=" + q(inp.nuc_interval_list), "O=internal_nuc.interval_list"]),
    " ".join([picard, "ExtractSequences",
              "INTERVAL_LIST=internal_mt.interval_list", "R=" + q(inp.mt_ref_fasta),
              "O=mt_fasta.fasta"]),
    "Rscript --vanilla " + q(inp.fa_renaming_script) +
    " mt_fasta.fasta internal_mt.interval_list FALSE mt_fasta_renamed.fasta TRUE",
    "samtools faidx mt_fasta_renamed.fasta",
    "bgzip -c " + q(inp.mt_vcf) + " > input_mt_vcf.gz && tabix input_mt_vcf.gz",
    "bcftools view -Oz -i 'FORMAT/AF>0.95' input_mt_vcf.gz > " + q(filt_vcf) + ".gz",
    "tabix " + q(filt_vcf) + ".gz",
    "bgzip -cd " + q(filt_vcf) + ".gz > " + q(filt_vcf),
    "Rscript --vanilla " + q(inp.check_hom_overlap_script) + " " + q(out) + " " +
    q(filt_vcf) + " " + q(inp.nuc_vcf) + " FALSE",
    "bgzip -c overlapping_variants_to_remove.vcf > mt_overlaps_rm.vcf.gz && tabix mt_overlaps_rm.vcf.gz",
    "bcftools isec " + q(filt_vcf) + ".gz mt_overlaps_rm.vcf.gz -p output_isec",
    "export private_to_rem=$(cat ./output_isec/0001.vcf | grep -c '^chr' || true)",
    'if [ "$private_to_rem" -ne 0 ]; then echo "ERROR: variants private to removal VCF"; exit 1; fi',
    "export shared_by_both=$(cat ./output_isec/0002.vcf | grep -c '^chr' || true)",
    "export for_removal=$(grep -c '^chr' overlapping_variants_to_remove.vcf || true)",
    'if [ "$shared_by_both" -ne "$for_removal" ]; then echo "ERROR: overlapping variant count mismatch"; exit 1; fi',
    "export only_undupe=$(cat ./output_isec/0000.vcf | grep -c '^chr' || true)",
    "export original_nrow=$(grep -c '^chr' " + q(filt_vcf) + " || true)",
    'if [ "$((original_nrow-for_removal))" -ne "$only_undupe" ]; then echo "ERROR: removed count mismatch"; exit 1; fi',
    "Rscript --vanilla " + q(inp.check_hom_overlap_script) +
    " temp output_isec/0000.vcf " + q(inp.nuc_vcf) + " TRUE",
    "rm -f " + q(filt_vcf) + ".gz " + q(filt_vcf) + " " + q(filt_vcf) + ".gz.tbi"
    " mt_overlaps_rm.vcf.gz mt_overlaps_rm.vcf.gz.tbi overlapping_variants_to_remove.vcf",
    "cp output_isec/0000.vcf " + q(filt_vcf),
    "bgzip -c " + q(filt_vcf) + " > " + q(filt_vcf) + ".gz && tabix " + q(filt_vcf) + ".gz",
    "rm -rf output_isec",
    "bcftools consensus -f mt_fasta_renamed.fasta -o mt_fasta_lifted.fasta -c " +
    q(mt_chain) + " " + q(filt_vcf) + ".gz",
    "Rscript --vanilla " + q(inp.fa_renaming_script) +
    " mt_fasta_lifted.fasta internal_mt.interval_list TRUE " + q(mt_fasta) + " TRUE",
    picard + " CreateSequenceDictionary REFERENCE=" + q(mt_fasta) +
    " OUTPUT=" + q(basename + ".dict"),
    "samtools faidx " + q(mt_fasta),
    "Rscript --vanilla " + q(inp.variant_bounds_script) + " " + q(inp.nuc_vcf) +
    " internal_nuc.interval_list rejected_nuc.vcf",
    "bgzip -c " + q(inp.nuc_vcf) + " > input_nuc_vcf.gz && tabix input_nuc_vcf.gz",
    "bgzip -c rejected_nuc.vcf > rejected_nuc.vcf.gz && tabix rejected_nuc.vcf.gz",
    "bcftools isec -p intersected_vcfs -Ov input_nuc_vcf.gz rejected_nuc.vcf.gz",
    "export private_to_rej=$(cat ./intersected_vcfs/0001.vcf | grep -c '^chr' || true)",
    'if [ "$private_to_rej" -ne 0 ]; then echo "ERROR: variants private to rejected VCF"; exit 1; fi',
    "cat ./intersected_vcfs/0002.vcf | grep -c '^chr' | tr -d ' ' > " + q(out + ".nuc.removed.txt"),
    picard + " ExtractSequences INTERVAL_LIST=internal_nuc.interval_list R=" +
    q(inp.ref_fasta) + " O=nuc_fasta.fasta",
    "Rscript --vanilla " + q(inp.fa_renaming_script) +
    " nuc_fasta.fasta internal_nuc.interval_list FALSE nuc_fasta_renamed.fasta FALSE",
    "samtools faidx nuc_fasta_renamed.fasta",
    "bgzip -c ./intersected_vcfs/0000.vcf > filtered_nuc_vcf.gz && tabix filtered_nuc_vcf.gz",
    "bcftools consensus -f nuc_fasta_renamed.fasta -o nuc_fasta_lifted.fasta -c " +
    q(nuc_chain) + " filtered_nuc_vcf.gz",
    "Rscript --vanilla " + q(inp.fa_renaming_script) +
    " nuc_fasta_lifted.fasta internal_nuc.interval_list TRUE " + q(nuc_only_fasta) + " FALSE",
    "cat " + q(nuc_only_fasta) + " " + q(mt_fasta) + " > " + q(nuc_mt_fasta),
    picard + " CreateSequenceDictionary REFERENCE=" + q(nuc_mt_fasta) +
    " OUTPUT=" + q(basename_both + ".dict"),
    "samtools faidx " + q(nuc_mt_fasta),
    picard + " CreateSequenceDictionary REFERENCE=" + q(nuc_only_fasta) +
    " OUTPUT=" + q(basename_nuc + ".dict"),
    "samtools faidx " + q(nuc_only_fasta),
    render(shift_r, mapping),
    "cat " + q(fasta_shifted) + " " + q(nuc_only_fasta) + " > " + q(fasta_cat_shifted),
    picard + " CreateSequenceDictionary REFERENCE=" + q(fasta_cat_shifted) +
    " OUTPUT=" + q(shifted_basename_append + ".dict"),
    "samtools faidx " + q(fasta_cat_shifted),
    picard + " CreateSequenceDictionary REFERENCE=" + q(fasta_shifted) +
    " OUTPUT=" + q(shifted_basename + ".dict"),
    "samtools faidx " + q(fasta_shifted),
    render(intervals_r, mapping),
    picard + " LiftOverIntervalList I=" + q(inp.non_control_region_interval_list) +
    " O=" + q(nonctrl_interval) + " SD=" + q(basename + ".dict") + " CHAIN=" + q(mt_chain),
    render(control_r, mapping),
    render(hail_py, mapping),
    "mkdir -p " + q(p.qc_dir),
    "cp " + q(out + ".nuc.removed.txt") + " " +
    q(os.path.join(p.qc_dir, sample + ".nuc.variants_dropped.txt")),
    "cp " + q(out + ".mtdna_consensus_overlaps.txt") + " " +
    q(os.path.join(p.qc_dir, sample + ".mtdna_consensus_overlaps.txt")),
    "cp " + q(out + ".nucdna_consensus_overlaps.txt") + " " +
    q(os.path.join(p.qc_dir, sample + ".nucdna_consensus_overlaps.txt")),
])

run_shell(cmd)
