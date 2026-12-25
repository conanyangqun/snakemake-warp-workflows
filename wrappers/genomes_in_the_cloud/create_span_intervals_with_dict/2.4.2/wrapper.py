"""对应 WARP CreateSpanIntervalsWithDict：根据自参考字典生成覆盖整个区间的 interval_list。"""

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
  intervals <- readLines('__INPUT_INTERVALS__')
  intervals <- intervals[grep('^@', intervals, invert=T)]
  interval_names <- sapply(strsplit(intervals, '\\t'),function(x)x[5])
  new_header <- readLines('__TARGET_DICT__')
  lens <- sapply(interval_names, function(x)as.numeric(gsub('LN:','',strsplit(new_header[grep(paste0('^@SQ\\tSN:',x), new_header)[1]], '\\t')[[1]][3])))
  if(any(is.na(lens))) stop('ERROR: Some NUMT intervals were not found in the mt_andNuc sequence dictionary.')
  new_intervals <- c(new_header, paste(interval_names, 1, lens, '+', interval_names, sep='\\t'))
  writeLines(new_intervals, '__OUTPUT__')
CODE"""
for key, value in {
    "INPUT_INTERVALS": inp.input_intervals,
    "TARGET_DICT": inp.target_dict,
    "OUTPUT": out.lifted_intervals,
}.items():
    code = code.replace("__" + key + "__", q(str(value)))

run_shell("set -e\n" + code)
