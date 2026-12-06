# S. pombe back-half fixture

This fixture holds the checkpoint immediately before the merge stage. It
contains five tissue assemblies, their merged GTF and junction counts, the
deduplicated proteins, and their genome alignments. Each gzip member is one
input or upstream success marker. The manifest checks the uncompressed
files.

`external_cds.gff3.gz` adds the external CDS fixture used in the `-c`
comparison. Both back-half runs use the genome and proteins from
[`spom-small`](../spom-small/README.md).
