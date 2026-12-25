"""对应 WARP MoveChainToZero：将核 DNA chain 文件块重命名并平移到 0 起点。"""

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

code = """R --vanilla <<CODE
  chain <- readLines('__SOURCE_CHAIN__')
  intervals <- readLines('__REF_INTERVALS__')
  intervals <- intervals[grep('^@', intervals, invert=T)]
  intervals_split <- strsplit(intervals, '\\t')
  target_names <- sapply(intervals_split, function(x)x[5])
  names(target_names) <- sapply(intervals_split, function(x)paste0(x[1], ':', as.numeric(x[2])-1, '-', x[3]))
  to_edit <- grep('^chain', chain)
  this_sep <- ' '
  new_headers <- sapply(chain[to_edit], function(x) {
    this_header <- strsplit(x, this_sep)[[1]]
    this_search <- paste0(this_header[8], ':', this_header[11], '-', this_header[12])
    if (!this_search %in% names(target_names)) stop('ERROR: chain file has a segment not in intervals list.')
    this_name <- target_names[this_search]
    this_header[c(3, 8)] <- this_name
    this_header[c(4, 6, 7)] <- as.numeric(this_header[c(4, 6, 7)]) - as.numeric(this_header[6])
    this_header[c(9, 11, 12)] <- as.numeric(this_header[c(9, 11, 12)]) - as.numeric(this_header[11])
    return(paste0(this_header, collapse=this_sep))
  })
  new_chain <- chain
  new_chain[to_edit] <- new_headers
  writeLines(new_chain, '__OUTPUT__')
CODE"""
for key, value in {
    "SOURCE_CHAIN": inp.source_chain,
    "REF_INTERVALS": inp.ref_intervals,
    "OUTPUT": out.chain,
}.items():
    code = code.replace("__" + key + "__", q(str(value)))

run_shell("set -e\n" + code)
