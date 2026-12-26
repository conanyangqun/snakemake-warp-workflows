"""对应 WARP LiftOverAndJoinCoverage：合并重比对前后及偏移自参考的 NUMT 逐碱基覆盖度。"""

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
out = snakemake.output
p = snakemake.params

work = os.path.dirname(os.path.abspath(out.reference_coverage))
output_bed = os.path.join(work, "self.nuc.liftedOver.bed")
output_bed_shifted = os.path.join(work, "self.shifted.nuc.liftedOver.bed")
rejects = os.path.join(work, "self.nuc.liftedOver.unmapped")
rejects_shifted = os.path.join(work, "self.shifted.nuc.liftedOver.unmapped")
use_fast_join = str(p.get("use_fast_join", True)).lower()

r_code = """R --vanilla <<CODE
  use_fast_join <- "__USE_FAST_JOIN__" == "true"
  ref_pre_bed <- read.csv("per_base_coverage_pre.bed", header=F, sep='\\t', col.names=c('chr','start','end','cov_ref','target'), comment.char='#', stringsAsFactors=F)
  self_lifted_bed <- read.csv("__OUTPUT_BED__", header=F, sep='\\t', col.names=c('chr','start','end','cov_self_ref','target'), comment.char='#', stringsAsFactors=F)
  self_lifted_shifted_bed <- read.csv("__OUTPUT_BED_SHIFTED__", header=F, sep='\\t', col.names=c('chr','start','end','cov_self_ref_shifted','target'), comment.char='#', stringsAsFactors=F)
  original_cov <- read.csv('__REF_TABLE__', sep='\\t', stringsAsFactors=F)

  edit_self_bed <- function(self_lifted_bed) {
    chr_to_convert <- unique(self_lifted_bed[['chr']])
    mapped_chrs <- lapply(chr_to_convert, function(x) unique(original_cov[['chrom']][original_cov[['target']] == x]))
    if(!all(sapply(mapped_chrs,length) == 1)) stop('ERROR: some intervals did not map to chromosomes uniquely.')
    chr_mapper <- sapply(mapped_chrs,function(x)x[[1]])
    names(chr_mapper) <- chr_to_convert
    self_lifted_bed[['chr']] <- chr_mapper[self_lifted_bed[['chr']]]
    split_by_targ <- split(self_lifted_bed, self_lifted_bed[['target']])
    split_by_targ_updated <- lapply(names(split_by_targ), function(x) {
      this_tab <- split_by_targ[[x]]
      filtered_ref_start <- ref_pre_bed[ref_pre_bed[['target']] == x,][['start']]
      this_tab[['start']] <- this_tab[['start']] + filtered_ref_start[1]
      this_tab[['end']] <- this_tab[['end']] + filtered_ref_start[1]
      return(this_tab)
    })
    do.call("rbind", split_by_targ_updated)
  }

  ensure_unique <- function(tab, keep_cols=F) {
    tf_redundant <- all(tab[['end']] - tab[['start']]) == 1
    if (tf_redundant) {
      tab[['joiner']] <- paste0(tab[['chr']], ':', tab[['start']], ':', tab[['target']])
      vals <- c('chr', 'start', 'target')
    } else {
      stop('ERROR: end is not the same as start+1 -- this is not handled.')
    }
    if (!keep_cols) tab <- tab[,-1*which(names(tab) %in% vals)]
    if (any(duplicated(tab[['joiner']]))) stop('ERROR: duplicate loci in per-base coverage results.')
    return(list('vals' = vals, 'tab' = tab))
  }

  fast_join <- function(tab1, tab2, by, target) {
    all_keys <- unique(c(tab1[[by]], tab2[[by]]))
    new_keys <- all_keys[!all_keys %in% tab1[[by]]]
    if (length(new_keys) > 0) {
      new_df <- data.frame(ff = new_keys)
      names(new_df) <- by
      new_df[setdiff(names(tab1), names(new_df))] <- NA
      tab1 <- rbind(tab1, new_df)
    }
    tab1[[target]] <- tab2[[target]][match(tab1[[by]], tab2[[by]])]
    return(tab1)
  }

  self_lifted_bed <- edit_self_bed(self_lifted_bed)
  self_lifted_shifted_bed <- edit_self_bed(self_lifted_shifted_bed)

  if (use_fast_join) {
    ref_pre_bed <- ensure_unique(ref_pre_bed, T)
    self_lifted_bed <- ensure_unique(self_lifted_bed)
    self_lifted_shifted_bed <- ensure_unique(self_lifted_shifted_bed)
    joint_bed <- fast_join(ref_pre_bed[['tab']], self_lifted_bed[['tab']], by='joiner', target='cov_self_ref')
    joint_bed <- fast_join(joint_bed, self_lifted_shifted_bed[['tab']], by='joiner', target='cov_self_ref_shifted')
    names(joint_bed) <- c('chrom', 'to_rm', 'pos', 'coverage_original', 'target', 'to_rm2', 'coverage_remapped_self', 'coverage_remapped_self_shifted')
  } else {
    joint_bed <- merge(ref_pre_bed, self_lifted_bed, by=c('chr', 'start', 'end', 'target'), all=TRUE)
    joint_bed <- merge(joint_bed, self_lifted_shifted_bed, by=c('chr', 'start', 'end', 'target'), all=TRUE)
    names(joint_bed) <- c('chrom', 'to_rm', 'pos', 'target', 'coverage_original', 'coverage_remapped_self', 'coverage_remapped_self_shifted')
  }
  write.table(joint_bed[,c('chrom','pos','target','coverage_original','coverage_remapped_self','coverage_remapped_self_shifted')], "cov.tsv", row.names=F, sep='\\t', quote=F)
CODE"""

mapping = {
    "REF_TABLE": inp.ref_table,
    "SELF_TABLE": inp.self_table,
    "SELF_TABLE_SHIFTED": inp.self_table_shifted,
    "CHAIN": inp.chain,
    "OUTPUT_BED": output_bed,
    "OUTPUT_BED_SHIFTED": output_bed_shifted,
    "REJECTS": rejects,
    "REJECTS_SHIFTED": rejects_shifted,
    "USE_FAST_JOIN": use_fast_join,
}

cmd = "\n".join([
    "set -e",
    "mkdir -p " + q(work),
    "tail -n +2 " + q(inp.self_table) +
    " | awk '{OFS=\"\\t\"} {print $1\"\\t\"$2-1\"\\t\"$2\"\\t\"$4\"\\t\"$3}' > per_base_coverage.bed",
    "tail -n +2 " + q(inp.self_table_shifted) +
    " | awk '{OFS=\"\\t\"} {print $1\"\\t\"$2-1\"\\t\"$2\"\\t\"$4\"\\t\"$3}' > per_base_coverage_shifted.bed",
    "tail -n +2 " + q(inp.ref_table) +
    " | awk '{OFS=\"\\t\"} {print $1\"\\t\"$2-1\"\\t\"$2\"\\t\"$4\"\\t\"$3}' > per_base_coverage_pre.bed",
    "liftOver per_base_coverage.bed " + q(inp.chain) + " " + q(output_bed) + " " + q(rejects),
    "liftOver per_base_coverage_shifted.bed " + q(inp.chain) + " " +
    q(output_bed_shifted) + " " + q(rejects_shifted),
    render(r_code, mapping),
    "bgzip -c cov.tsv > " + q(out.reference_coverage),
])

run_shell(cmd)
