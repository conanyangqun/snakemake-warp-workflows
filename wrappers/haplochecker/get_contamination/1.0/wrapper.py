"""对应 WARP GetContamination：使用 haplocheckCLI 估计线粒体污染与单倍群。"""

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

work = os.path.dirname(os.path.abspath(out.contamination_file))
haplo_dir = os.path.join(work, "haplochecker_input")
vcf_copy = os.path.join(haplo_dir, os.path.basename(inp.vcf))
output_noquotes = os.path.join(work, "output-noquotes")

cmd = "\n".join([
    "set -e",
    "mkdir -p " + q(haplo_dir),
    "cp " + q(inp.vcf) + " " + q(vcf_copy),
    "MEAN_COV=$(cat " + q(inp.mean_coverage_file) + ")",
    "N_VAR=$(grep -c '^chrM' " + q(inp.vcf) + " || true)",
    'echo "' + str(p.sample_name) + ' has VCF with ${N_VAR} variants for contamination."',
    "java -jar /usr/mtdnaserver/haplocheckCLI.jar " + q(haplo_dir),
    "sed 's/\"//g' output > " + q(output_noquotes),
    "cp " + q(output_noquotes) + " " + q(out.contamination_file),
    "grep SampleID " + q(output_noquotes) + " > " + q(os.path.join(work, "headers")),
    'if [ "$(awk \'{print $2}\' ' + q(os.path.join(work, "headers")) + ')" != "Contamination" ]; then '
    'echo "Bad contamination file format"; exit 1; fi',
    'if [ "$(awk \'{print $6}\' ' + q(os.path.join(work, "headers")) + ')" != "HgMajor" ]; then '
    'echo "Bad contamination file format"; exit 1; fi',
    'if [ "$(awk \'{print $8}\' ' + q(os.path.join(work, "headers")) + ')" != "HgMinor" ]; then '
    'echo "Bad contamination file format"; exit 1; fi',
    'if [ "$(awk \'{print $14}\' ' + q(os.path.join(work, "headers")) + ')" != "MeanHetLevelMajor" ]; then '
    'echo "Bad contamination file format"; exit 1; fi',
    'if [ "$(awk \'{print $15}\' ' + q(os.path.join(work, "headers")) + ')" != "MeanHetLevelMinor" ]; then '
    'echo "Bad contamination file format"; exit 1; fi',
    'if [ "$MEAN_COV" -gt 0 ] && [ "$N_VAR" -gt 0 ]; then',
    '  grep -v SampleID ' + q(output_noquotes) + ' > ' + q(os.path.join(work, "output-data")),
    '  awk -F "\\t" \'{print $2}\' ' + q(os.path.join(work, "output-data")) + ' > ' + q(out.has_contamination),
    '  awk -F "\\t" \'{print $6}\' ' + q(os.path.join(work, "output-data")) + ' > ' + q(out.major_hg),
    '  awk -F "\\t" \'{print $8}\' ' + q(os.path.join(work, "output-data")) + ' > ' + q(out.minor_hg),
    '  awk -F "\\t" \'{print $14}\' ' + q(os.path.join(work, "output-data")) + ' > ' + q(out.mean_het_major),
    '  awk -F "\\t" \'{print $15}\' ' + q(os.path.join(work, "output-data")) + ' > ' + q(out.mean_het_minor),
    'else',
    '  echo "NO" > ' + q(out.has_contamination),
    '  echo "NONE" > ' + q(out.major_hg),
    '  echo "NONE" > ' + q(out.minor_hg),
    '  echo "0.000" > ' + q(out.mean_het_major),
    '  echo "0.000" > ' + q(out.mean_het_minor),
    'fi',
])

run_shell(cmd)
