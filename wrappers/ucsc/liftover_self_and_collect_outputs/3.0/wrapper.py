"""对应 WARP MongoLiftoverSelfAndCollectOutputs：将自参考覆盖度回提至 hg38 并汇总诊断统计表。"""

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
sample = str(p.sample_name)
lifted_bed = os.path.join(work, sample + ".liftedOver.bed")
rejected = os.path.join(work, sample + ".liftedOver.unmapped")

stats = {}
for key, path in p.stats_files.items():
    stats[key] = open(path).read().strip()

coverage_r = """R --vanilla <<CODE
  init_chain <- readLines("__CHAIN__")
  if (length(grep('^chain', init_chain)) != 1) stop('ERROR: only single block chain files are currently supported.')
  loc_init_chain <- grep('^chain', init_chain)
  chain_splits = strsplit(init_chain[loc_init_chain],'\\\\s+')
  if (!all(sapply(chain_splits, function(x)as.numeric(c(x[6], x[11]))) == 0)) stop('ERROR: chain file must start at 0 for both source and target.')
  if (!(1 %in% loc_init_chain)) stop('ERROR: first line of chain file must be header.')
  len_tab <- length(strsplit(init_chain[2],'\\t')[[1]])
  len_spc <- length(strsplit(init_chain[2],' ')[[1]])
  sep <- if (len_tab > len_spc) '\\t' else ' '

  chain <- read.csv("__CHAIN__", skip=1, header=F, col.names=c('bases_in_block', 'ns', 'nt'), sep=sep, stringsAsFactors=F, fill=T)
  chain[nrow(chain),2:3] <- 0
  if (nrow(chain) == 1) {
    chain[['coord_s']] = chain[['bases_in_block']]
    chain[['coord_t']] = chain[['bases_in_block']]
  } else {
    chain[['coord_s']] = cumsum(chain[['bases_in_block']]) + cumsum(c(0,chain[['ns']][2:nrow(chain)-1]))
    chain[['coord_t']] = cumsum(chain[['bases_in_block']]) + cumsum(c(0,chain[['nt']][2:nrow(chain)-1]))
  }
  if (any(is.na(chain))) stop('ERROR: there should be no missing fields in chain.')
  if (sum((chain[['ns']] > 0) & (chain[['nt']] > 0)) != 0) stop('ERROR: Chain files should not have breaks.')

  start_end_to_bed <- function(start, end_inclusive) {
    new_start = start+1
    ends = end_inclusive
    if (length(new_start) != length(ends)) stop('ERROR: starts and ends must have the same length.')
    if (length(new_start) == 0) {
      empty_df <- data.frame('chr'='chrM', 'start'=1, 'end'=1)
      return(empty_df[empty_df[['start']] > 1,])
    }
    bp = unlist(lapply(1:length(start), function(idx) new_start[idx]:ends[idx]))
    df = data.frame('chr' = 'chrM', 'start' = bp-1, 'end' = bp)
    return(df[order(df[['start']]),])
  }

  bed_entries_missing_in_db <- function(query, db) {
    if ((nrow(query) > 0) & (nrow(db) > 0)) {
      return(query[!paste0(query[['start']],':',query[['end']]) %in% paste0(db[['start']],':',db[['end']]),])
    } else {
      return(query)
    }
  }
  n_rows_different_keys_bed <- function(df1, df2) {
    return(nrow(bed_entries_missing_in_db(df1, df2)) + nrow(bed_entries_missing_in_db(df2, df1)))
  }

  insertions <- chain[chain[['ns']] > 0,]
  expected_failed_liftover <- start_end_to_bed(insertions[['coord_s']], insertions[['coord_s']]+insertions[['ns']])
  failure_bed <- read.csv("__REJECTED__", header=F, sep='\\t', col.names=c('chr','start','end','cov'), comment.char='#')
  if (n_rows_different_keys_bed(expected_failed_liftover, failure_bed) > 0) stop('ERROR: Rejected bed file is not identical to expectation.')

  target_len <- as.numeric(strsplit(init_chain[1], '\\\\s+')[[1]][9])
  deletions <- chain[chain[['nt']] > 0,]
  expected_liftover_gaps <- start_end_to_bed(deletions[['coord_t']], deletions[['coord_t']]+deletions[['nt']])
  success_bed <- read.csv("__LIFTED_BED__", header=F, sep='\\t', col.names=c('chr','start','end','cov'), comment.char='#')
  full_bed <- data.frame('chr'='chrM', 'start'=0:(target_len-1), 'end'=1:target_len)
  not_in_success_bed <- bed_entries_missing_in_db(full_bed, success_bed)
  if (n_rows_different_keys_bed(expected_liftover_gaps, not_in_success_bed) > 0) stop('ERROR: Success bed file has different gaps than expected based on chain.')
  if (nrow(expected_liftover_gaps) == 0) {
    appended_bed <- success_bed[order(success_bed[['start']]),]
  } else {
    fill_in_coverage <- read.csv("__DELE_SUPPL__", sep='\\t', stringsAsFactors=F)
    bed_homoplas_dele <- data.frame('chr'='chrM', 'start'=fill_in_coverage[['reference_position']]-1,
                                    'end'=fill_in_coverage[['reference_position']], 'cov'=fill_in_coverage[['ref_allele_depth']])
    if (n_rows_different_keys_bed(expected_liftover_gaps, bed_homoplas_dele) > 0) stop('ERROR: Records in homoplasmic_deletions_coverage are different from expected.')
    appended_bed <- rbind(success_bed, merge(not_in_success_bed, bed_homoplas_dele, by=c('chr','start','end')))
    appended_bed <- appended_bed[order(appended_bed[['start']]),]
    row.names(appended_bed) <- NULL
    if ((nrow(bed_entries_missing_in_db(full_bed, appended_bed)) > 0) | (!all(appended_bed[['end']] == 1:target_len))) {
      stop('ERROR: the final lifted over bed file should have one row per position on the mtDNA.')
    }
  }
  final_tsv <- appended_bed
  names(final_tsv) <- c('chrom', 'to_rm', 'pos', 'coverage')
  final_tsv[['target']] <- '.'
  write.table(final_tsv[,c('chrom','pos','target','coverage')], "__OUTPUT_COVERAGE__", row.names=F, sep='\\t', quote=F)
CODE"""

stats_r = """R --vanilla <<CODE
  dfLiftover = read.csv("__LIFTOVER_TABLE__", sep='\\t', stringsAsFactors=F)
  df = data.frame(mean_coverage = "__MEAN_COVERAGE__",
                  median_coverage = "__MEDIAN_COVERAGE__",
                  major_haplogroup = "__MAJOR_HAPLOGROUP__",
                  contamination = "__CONTAMINATION__",
                  nuc_variants_pass = "__NUC_VARIANTS_PASS__",
                  n_reads_unpaired_dropped = "__N_READS_UNPAIRED_DROPPED__",
                  nuc_variants_dropped = "__NUC_VARIANTS_DROPPED__",
                  mtdna_consensus_overlaps = "__MTDNA_CONSENSUS_OVERLAPS__",
                  nuc_consensus_overlaps = "__NUC_CONSENSUS_OVERLAPS__")
  write.table(cbind(dfLiftover, df), "__OUTPUT_TABLE__", row.names=F, sep='\\t', quote=F)
CODE"""

mapping = {
    "CHAIN": inp.chain,
    "REJECTED": rejected,
    "LIFTED_BED": lifted_bed,
    "DELE_SUPPL": inp.homoplasmic_deletions_coverage,
    "OUTPUT_COVERAGE": out.reference_coverage,
    "LIFTOVER_TABLE": inp.liftover_table,
    "OUTPUT_TABLE": out.table,
    "MEAN_COVERAGE": stats["mean_coverage"],
    "MEDIAN_COVERAGE": stats["median_coverage"],
    "MAJOR_HAPLOGROUP": stats["major_haplogroup"],
    "CONTAMINATION": stats["contamination"],
    "NUC_VARIANTS_PASS": stats["nuc_variants_pass"],
    "N_READS_UNPAIRED_DROPPED": stats["n_reads_unpaired_dropped"],
    "NUC_VARIANTS_DROPPED": stats["nuc_variants_dropped"],
    "MTDNA_CONSENSUS_OVERLAPS": stats["mtdna_consensus_overlaps"],
    "NUC_CONSENSUS_OVERLAPS": stats["nuc_consensus_overlaps"],
}

cmd = "\n".join([
    "set -e",
    "mkdir -p " + q(work),
    "tail -n +2 " + q(inp.self_ref_table) +
    " | awk '{OFS=\"\\t\"} {print $1\"\\t\"$2-1\"\\t\"$2\"\\t\"$4}' > " + q(os.path.join(work, "per_base_coverage.bed")),
    "liftOver " + q(os.path.join(work, "per_base_coverage.bed")) + " " + q(inp.chain) +
    " " + q(lifted_bed) + " " + q(rejected),
    render(coverage_r, mapping),
    render(stats_r, mapping),
])

run_shell(cmd)
