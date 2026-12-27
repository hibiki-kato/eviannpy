# Differences from EviAnn f39cb9b

## S. pombe back half

Without `-c`, the final GFF is byte-identical to upstream. Annotation
content also matched in all 20 intermediate GFF/GTF comparisons.

With `-c`, the two changes below account for the final GFF differences.
Coordinates are 1-based and inclusive. The comparison uses RefSeq
`GCF_000002945.2`.

| Stage and cause | Size | RefSeq judgment | Example |
| --- | --- | --- | --- |
| Merge, candidate selection for #6 | Six ineligible external matches were reassigned. Four fell back to a protein and two had no remaining coding match. One fallback replaced a protein-only model with an RNA-supported transcript in the final GFF. | **Neutral.** Neither transcript/CDS chain matches RefSeq exactly. The RNA-supported model has a different splice pattern. | At `NC_003423.3:4285921–4288772(-)`, `MSTRG_00002471:1:29.464241` uses the protein `XP_013018430.1` after the class-`j` external match is rejected. The CDS gains the interval `4288419–4288433` relative to the upstream protein-only model. |
| Merge, support tracking for #7 | Removed 14 protein-only models whose supporting protein was already represented by a transcript emitted with an external CDS. | **Neutral by the exact-match rule.** The 14 removals have no exact RefSeq transcript or CDS chain. Precision increased and the number of exact matches stayed the same. | On `NC_003421.2:731472–733221(-)`, the protein-only isoform of `XP_013019275.1` is removed while the RNA-supported model `MSTRG_00000370:5:199.154221` remains. |

Counts below use canonical exon and CDS chains and the evidence attributes.
A locus can appear on both sides when its transcript membership changes.
All earlier shared GFF/GTF intermediates matched, including the original
gffcompare assignments and the ORF-repair input. The selected assignments
retain the candidate decisions above for inspection.

| Intermediate or output | Upstream-only / eviannpy-only genes | Transcripts | CDS |
| --- | --- | --- | --- |
| Selected match GTF versus upstream best-match GTF | 0 / 0 | 6 / 6 | 0 / 0 |
| Selected class-filtered GFF versus upstream class-filtered GFF | 0 / 1 | 5 / 6 | 0 / 0 |
| Merge coding GFF | 15 / 15 | 15 / 1 | 15 / 1 |
| Standardized coding GFF | 15 / 1 | 15 / 1 | 15 / 1 |
| Reassigned loci GFF | 15 / 14 | 15 / 1 | 15 / 1 |
| Final pseudogene-labeled GFF | 15 / 14 | 15 / 1 | 15 / 1 |

Upstream scoring reports 3,036 exact transcript matches and 3,640 exact
CDS matches in both `-c` runs. Transcript precision rose from 67.7 to 67.9,
CDS precision from 88.7 to 89.1, and CDS F1 from 78.9 to 79.0. Transcript F1
and all three Gene metrics were equal. The user approved keeping both
neutral changes. [Upstream findings](upstream_findings.md)

## S. pombe full workflow

At Perl seed and perturbation `0/0`, the full-read and subsampled Python
runs match upstream on final GFF, protein FASTA, and transcript FASTA
bytes. All 28 annotation-content comparisons match in each run. At the
time, eviannpy kept StringTie's own IDs. Intermediate comparisons use feature
content after resolving parent relationships.

| Stage and cause | Size | RefSeq judgment | Example |
| --- | --- | --- | --- |
| Transcript assembly and merge, upstream StringTie ordering | StringTie varied its `STRG` IDs on equivalent assemblies. The merged GTF had 1,017 changed `oId` aliases on full reads and 54 on the subsample, with the same merged IDs and transcript chains. Two upstream runs on the subsample also differed at 52 aliases. | **Neutral.** The aliases changed intermediate labels. Final RefSeq matches and every metric are the same between seed-zero upstream and eviannpy. | On `NC_003421.2:20701–24414`, both full-read runs produced `MSTRG_00000003:2:4832.918544`. Its `oId` was `STRG.2719.1` upstream and `STRG.2718.1` in the Python run. |
| SNAP and downstream locus grouping, upstream seed variation | The second upstream subsample run at seed and perturbation `1/2` differed by 33/37 SNAP transcript records before evidence filtering and 9/8 after. Final upstream-only records by seed were 12/13 loci, 46/46 transcripts, and 46/46 CDS with key evidence attributes. | **Upstream nondeterminism.** Both upstream seeds retain 901 exact transcript matches and 1,370 exact CDS matches. Gene precision changes from 92.8 to 92.5 across the two upstream runs. The Python comparison uses the `0/0` baseline. | The `0/0` run includes `NC_003421.2-snap.21f.33` at `NC_003421.2:917311–918326` before evidence filtering. |

## Alignment independent of the thread count

Since 2026-12-26 eviannpy departs from upstream in two places so that the
result does not depend on the threads. HISAT2 runs with
`--no-temp-splicesite`, and StringTie loci are numbered by position.

By default HISAT2 lets a read use the splice sites found in earlier reads.
Reads with only a few bases across an intron are then spliced instead of
clipped, but which reads benefit depends on the threads. Running HISAT2 twice
and passing the sites of the first run to the second is also independent of
the threads. It adds reads to known introns and finds almost no new ones, so
it is not worth the extra run.

The table uses the five full S. pombe libraries, with seven HISAT2 threads.
The alignment column compares DRR099430 at four and seven threads.

| HISAT2 | Same alignments at 4 and 7 threads | RefSeq introns found (of 5,328) | Transcript F1 | CDS F1 | Gene F1 | Coding gene F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Upstream options | No | 5,081 | 64.5 | 79.6 | 83.2 | 79.8 |
| `--no-temp-splicesite` (used) | Yes | 5,079 | 64.3 | 79.4 | 83.1 | 79.8 |
| Two runs | Yes | 5,081 | 64.6 | 79.7 | 83.2 | 79.8 |

The cost is read support: over the five libraries, 830,893 instead of
1,028,810 alignments span a RefSeq intron (-19%). Libraries with few reads may
lose more than the table shows.

No second genome has been measured. The sections before and after this one
describe comparisons made before the change.

## Models split off readthrough transcripts

When the UTR of a first-pass transcript contains a model that matches another
protein exactly, EviAnn splits it off as a transcript of its own (RTX). Its
GFF source stays `EviAnn`. Multi-exon ones become `StringTie` when their ends
are averaged, but single-exon ones keep `EviAnn`, and the final pass writes
only `StringTie`, `EviAnnP` and `EviAnnE` models. Since 2026-12-26 eviannpy
marks all of them `StringTie`.

S. pombe checkpoint, scored against RefSeq. All 44 single-exon models are then
written with a CDS. For 25 of them upstream writes no CDS at the locus, and 22
of those 25 equal a RefSeq CDS exactly.

| Run | Split-off models | Transcript F1 | CDS F1 | Gene F1 | Coding gene F1 |
| --- | --- | ---: | ---: | ---: | ---: |
| Base | Dropped (upstream) | 64.5 | 79.6 | 83.2 | 79.7 |
| Base | Written | 64.8 | 79.8 | 83.5 | 79.8 |
| External CDS | Dropped (upstream) | 63.3 | 79.0 | 82.6 | 79.3 |
| External CDS | Written | 63.6 | 79.2 | 83.0 | 79.4 |

The same change made in upstream `fd33f15` itself gives the same gain on
S. pombe. On D. melanogaster it is nearly neutral: 37 models return, but the
protein alignment already gave 30 of them the same CDS. Two more transcripts
and two more CDSs are correct, and no F1 falls.

## S. pombe input branches

| Stage and cause | Size | RefSeq judgment | Example |
| --- | --- | --- | --- |
| RNA input branches, StringTie ID allocation | Two comparisons differed at 18 and 23 final CDS or mRNA records respectively for related transcripts and a single sample. A mixed-input repeat and an external-CDS-only repeat each differed at two records. | **Neutral.** The historical comparison resolved evidence IDs from assembled and trimmed transcripts to strand, exon coordinates, library count, and TPM. The differences do not affect RefSeq scores. | The related-transcript model at `NC_003421.2:506415–506875(-)` links to either `MREFSTRG.63.1:1:13107.395576` or `MREFSTRG.64.1:1:13107.395576` with the same transcript exons. |

The separate Iso-Seq, mixed-library, external-CDS-only, and functional cases
match the corresponding upstream snapshots. The missing-evidence run gives
upstream's exit status and diagnostic when its Swiss-Prot fallback is unavailable.

**Better.** When the simulated Iso-Seq library runs by itself, both
runs assemble 159 multiexon transcripts and zero single-exon
transcripts. In upstream's strand cleanup, `grep 'exonCount=1;'` exits 1
and the `&&` chain stops before writing the cleaned GTF. Upstream produces
no final annotation. eviannpy continues with an empty single-exon set and
outputs 1,301 loci and 1,302 transcripts. The S. pombe RefSeq comparison
finds 1,184 exact CDS matches (CDS F1 36.9). For example, the transcript
on `NC_003424.3:126951–129294(-)` becomes a three-exon coding model. The
simulated library probes this input path. A pytest also runs strand
cleanup on the existing checkpoint with single-exon records removed.
[Upstream findings](upstream_findings.md)

## Python splice scoring and masking

| Stage and cause | Size | RefSeq judgment | Example |
| --- | --- | --- | --- |
| Negative splice model, independent validation of donor and acceptor windows | On the D. melanogaster checkpoint, the Python model counts 172,266 windows. The seed-zero upstream model counts 172,263. The three additional donors change 65 rounded weights by 0.001. The cutoff stays at −2.13424 and the same 43,830 transcripts pass. | **Neutral at splice filtering.** The input windows are evaluated independently of hash order. | `NT_033779.5:6846873(+)` contributes the donor window `ATGGTAATACAAATAC` in Python. |
| SNAP, masked FASTA contig order | In the S. pombe base checkpoint, literal SNAP identifiers changed at 653 final CDS or mRNA records. The prediction and final model structures match. | **Neutral.** The comparison resolves SNAP protein evidence to strand and CDS coordinates. | On `NC_003421.2:1182796–1185168(+)`, `NC_003421.2-snap.171f.329` and `NC_003421.2-snap.171f.3376` name the same CDS chain. |

## D. melanogaster checkpoint validation

With external CDSs, the completed Python integration at `4f83774` raises
transcript F1 from 53.2 to 54.1, CDS F1 from 70.1 to 71.4, and gene F1
from 83.7 to 83.9 against RefSeq GCF_000001215.4. **Better.** The D. melanogaster
audit finds zero #6 drops where the pinned run had 549. It finds 21 #7
protein-only models, six exact against RefSeq, where the pin had 654.
Both arms were run from the same checkpoint with eight threads.

## D. melanogaster base

This comparison uses the same checkpoint and RefSeq release, with protein
evidence and no external CDSs. It compares transcript exon chains, CDS
chains, locus membership, and evidence attributes. SNAP evidence IDs in
the final annotation resolve to their strand and CDS coordinates. Counts
of differing records are upstream-only / eviannpy-only.

| Stage and cause | Size | RefSeq judgment | Example |
| --- | --- | --- | --- |
| Splice filtering through final match selection. Independent window validation changes the negative splice model. | The cutoff stays at −2.13424. Both runs retain the same 43,830 splice-filtered and 24,735 abundance-filtered transcripts, and the final class-filtered matches agree. | **Neutral.** The filtering retains the same transcript chains. | The additional donor window at `NT_033779.5:6846873(+)` contributes to the background weights. |
| ORF repair and final combine before SNAP. The Python codon and coordinate checks place three upstream broken transcripts in the good set. TransDecoder also receives the remaining sequences in transcript order instead of Perl hash order. | Good/broken sequences change from 31,366/6,203 to 31,369/6,200. The fixed-CDS table differs at 97/121 rows. The pre-SNAP coding annotation differs at 32/35 CDS records, with 8/8 exact RefSeq. | **Unclear.** Individual endpoints change with the same number of exact RefSeq CDS records among the differences. | The upstream repair for `MSTRG_00025926:1:8.316253` uses transcript offsets 216–2052. In the Python run it has no such repair entry, and the final CDS includes an additional exon at `NT_033778.4:22223325–22223464(-)`, matching RefSeq. |
| SNAP training, filtering, and recombine. The pre-SNAP coding changes alter the training features. The 21,461 transcripts offered to SNAP have the same annotation content. | Training differs at 64/59 feature records. SNAP predictions differ at 1,902/2,143 transcript chains before filtering and 222/305 CDS records after. The recombined coding GFF differs at 68/128 CDS records. | **Better at the SNAP boundary.** Exact RefSeq CDS counts among filtered differences rise from 34 to 114, and from 35 to 84 after recombine. | A newly retained SNAP match to `MSTRG_00006102:1:0.849294` gives the exact RefSeq CDS chain `2345534–2348877, 2348945–2349247, 2349342–2349399` on `NC_004354.4(-)`. |
| Final locus grouping and pseudogene-labeled output reflect the altered coding models. Both runs remove the same 68 CDS chains during pseudogene labeling. | 125/128 locus, 70/130 transcript, and 70/130 CDS records differ. Overall totals shift from 12,781 to 12,784 loci, 27,142 to 27,202 transcripts, and 26,763 to 26,823 CDS records. | **Mixed.** Among the differing records, exact RefSeq matches are 1/0 loci, 1/0 transcript exon chains, and 37/86 CDS chains. Transcript and CDS F1 stay at 53.7 and 70.5, gene F1 rises from 82.9 to 83.0, and coding-gene F1 stays at 85.7. | The minus-strand CDS on `NC_004354.4` expands from `8161657–8162532` to the exact RefSeq span `8161657–8162628`. |

## Native coding integration

The native repair partition produces the same 4,198 good and 911 broken
CDS transcript sequences as upstream when given the S. pombe base
checkpoint's final match file. TransDecoder receives those sequences in
transcript order. Upstream feeds them in Perl hash order. The different
training order can change repaired endpoints and the pool of transcripts
offered to SNAP. The table counts final CDS records on each side and the
subset whose CDS chain exactly matches RefSeq. Each corresponding stage
delta has a record-level fingerprint in the pinned allowance file.
[Pinned allowances](../tests/golden/f39cb9b46e1065c0746a944686d78152de884f5e/accepted.json)

| S. pombe scenario | CDS records only upstream / eviannpy | Exact RefSeq only upstream / eviannpy | Judgment and example |
| --- | ---: | ---: | --- |
| Base checkpoint | 5 / 6 | 0 / 4 | **Better.** CDS F1 rises 79.5 → 79.6. The repair for XP_013020814.1 on `NC_003421.2(+)` changes the CDS start from 85441 to 85363. |
| External CDS checkpoint | 19 / 6 | 1 / 2 | **Better.** CDS F1 rises 78.9 → 79.1. The approved fallback at `NC_003423.3:4285921–4288772(-)` and all 14 protein-only suppressions are kept. This also includes differences in repaired endpoints. |
| Subsampled paired reads | 13 / 14 | 4 / 4 | **Unclear.** CDS and gene F1 agree. Gene precision 92.6 falls between the two upstream seeds at 92.5 and 92.8. XP_013020414.1 on `NC_003421.2(+)` moves from CDS start 1784062 to 1784191. |
| One paired library | 6 / 6 | 5 / 2 | **Unclear.** CDS precision is 90.2 and the upstream seeds reach 89.8 and 90.5. Both native and pinned seed-zero results give CDS F1 35.9. XP_013020414.1 moves from CDS start 1784191 to 1784062 in this fixture. |
| Simulated Iso-Seq plus paired reads | 9 / 9 | 7 / 3 | **Unclear.** CDS F1 falls 41.4 → 41.3 on this test fixture. The alternative upstream seed lowers coding gene F1 to 41.0, matching the native run. XP_013016764.1 on `NC_003421.2(+)` moves from CDS start 2072967 to 2073165. |
| Simulated mixed library | 7 / 7 | 4 / 3 | **Unclear.** CDS F1 stays 39.7. Gene F1 falls 19.9 → 19.7, matching the alternative upstream seed. For XP_013016764.1, the native CDS starts at 2073183. |
| Functional options | 13 / 13 | 2 / 4 | **Better.** CDS and gene F1 agree and gene precision rises 91.0 → 91.2. One start change is the same XP_013020414.1 repair as on subsampled paired reads. |

The related-transcript, external-CDS-only, and missing-evidence outputs
match their references. The simulated RNA fixtures cover assembly paths
with small annotations. Their RefSeq metrics are sensitive to individual
models.

## Extra feature import

The importer excludes a same-strand extra gene if its span overlaps an
existing gene. Upstream's chromosome index can admit both records. In
the probe on `NC_003421.2:56927–58435(-)`, the native importer leaves one
record for the existing gene and keeps the extra feature on the opposite
strand. **Better.** The duplicate same-strand span contributes no
additional RefSeq locus match. The non-overlapping extra-feature fixture
gives byte-identical output when the functional notes use the same input.
[Upstream findings](upstream_findings.md)

## Resume and packaging

Stages work in private temporary directories and publish outputs before
the checksum marker. FASTA export gets a `build.success` marker.
Checkpoint input checksums are verified before merge. These differences
affect resume and provenance. RefSeq scoring does not apply to them.

The Swiss-Prot download checks the server's TLS certificate, which
upstream skips with `wget --no-check-certificate`.

The wheel contains the Python implementation. The reference checkout
supplies the pinned comparison. TransDecoder and SNAP's scripts run as
separate tools from conda; see the [toolchain notes](toolchain.md) for
where they differ from upstream's bundled copies.
