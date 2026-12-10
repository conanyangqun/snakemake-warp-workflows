import shlex

from snakemake.shell import shell

q = shlex.quote
p = snakemake.params
ref = q(snakemake.input.ref_fasta)
alt = q(snakemake.input.ref_alt)
allow_empty = str(p.allow_empty_ref_alt).lower()

cmd = f"""
set -euo pipefail
if [ ! -s {alt} ] && [ "{allow_empty}" != "true" ]; then
  echo "REF_ALT is empty or missing; set options.allow_empty_ref_alt=true to override" >&2
  exit 1
fi
java -Xms1000m -Xmx1000m -jar /usr/picard/picard.jar SamToFastq \
  INPUT={q(snakemake.input.ubam)} FASTQ=/dev/stdout INTERLEAVE=true NON_PF=true \
| bwa mem -K 100000000 -p -v 3 -t {snakemake.threads} -Y {ref} /dev/stdin \
  2> >(tee {q(snakemake.output.log)} >&2) \
| java -Dsamjdk.compression_level={p.compression_level} -Xms1000m -Xmx1000m \
  -jar /usr/picard/picard.jar MergeBamAlignment \
  VALIDATION_STRINGENCY=SILENT EXPECTED_ORIENTATIONS=FR \
  ATTRIBUTES_TO_RETAIN=X0 ATTRIBUTES_TO_REMOVE=NM ATTRIBUTES_TO_REMOVE=MD \
  ALIGNED_BAM=/dev/stdin UNMAPPED_BAM={q(snakemake.input.ubam)} \
  OUTPUT={q(snakemake.output.bam)} REFERENCE_SEQUENCE={ref} \
  SORT_ORDER=unsorted IS_BISULFITE_SEQUENCE=false ALIGNED_READS_ONLY=false \
  CLIP_ADAPTERS=false MAX_RECORDS_IN_RAM=2000000 ADD_MATE_CIGAR=true \
  MAX_INSERTIONS_OR_DELETIONS=-1 PRIMARY_ALIGNMENT_STRATEGY=MostDistant \
  PROGRAM_RECORD_ID=bwamem PROGRAM_GROUP_NAME=bwamem PROGRAM_GROUP_VERSION="0.7.19" \
  PROGRAM_GROUP_COMMAND_LINE="bwa mem -K 100000000 -p -v 3 -t {snakemake.threads} -Y {ref}" \
  UNMAPPED_READ_STRATEGY=COPY_TO_TAG ALIGNER_PROPER_PAIR_FLAGS=true \
  UNMAP_CONTAMINANT_READS={str(p.unmap_contaminant_reads).lower()} \
  ADD_PG_TAG_TO_READS=false
"""
shell(cmd)
