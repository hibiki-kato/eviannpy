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
bytes. All 28 annotation-content comparisons match in each run. The user
approved keeping native StringTie IDs. Intermediate comparisons use feature
content after resolving parent relationships.

| Stage and cause | Size | RefSeq judgment | Example |
| --- | --- | --- | --- |
| Transcript assembly and merge, upstream StringTie ordering | StringTie varied its `STRG` IDs on equivalent assemblies. The merged GTF had 1,017 changed `oId` aliases on full reads and 54 on the subsample, with the same merged IDs and transcript chains. Two upstream runs on the subsample also differed at 52 aliases. | **Neutral.** The aliases changed intermediate labels. Final RefSeq matches and every metric are the same between seed-zero upstream and eviannpy. | On `NC_003421.2:20701–24414`, both full-read runs produced `MSTRG_00000003:2:4832.918544`. Its `oId` was `STRG.2719.1` upstream and `STRG.2718.1` in the Python run. |
| SNAP and downstream locus grouping, upstream seed variation | The second upstream subsample run at seed and perturbation `1/2` differed by 33/37 SNAP transcript records before evidence filtering and 9/8 after. Final upstream-only records by seed were 12/13 loci, 46/46 transcripts, and 46/46 CDS with key evidence attributes. | **Upstream nondeterminism.** Both upstream seeds retain 901 exact transcript matches and 1,370 exact CDS matches. Gene precision changes from 92.8 to 92.5 across the two upstream runs. The Python comparison uses the `0/0` baseline. | The `0/0` run includes `NC_003421.2-snap.21f.33` at `NC_003421.2:917311–918326` before evidence filtering. |

## S. pombe input branches

| Stage and cause | Size | RefSeq judgment | Example |
| --- | --- | --- | --- |
| RNA input branches, StringTie ID allocation | Two comparisons differed at 18 and 23 final CDS or mRNA records respectively for related transcripts and a single sample. A mixed-input repeat and an external-CDS-only repeat each differed at two records. | **Neutral.** CI resolves evidence IDs from assembled and trimmed transcripts to strand, exon coordinates, library count, and TPM. The differences do not affect RefSeq scores. | The related-transcript model at `NC_003421.2:506415–506875(-)` links to either `MREFSTRG.63.1:1:13107.395576` or `MREFSTRG.64.1:1:13107.395576` with the same transcript exons. |

The separate Iso-Seq, mixed-library, external-CDS-only, and functional cases
match the corresponding upstream snapshots. The missing-evidence run gives
upstream's exit status and diagnostic when its Swiss-Prot fallback is unavailable.

## Python splice scoring and masking

| Stage and cause | Size | RefSeq judgment | Example |
| --- | --- | --- | --- |
| Negative splice model, independent validation of donor and acceptor windows | On the D. melanogaster checkpoint, the Python model counts 172,266 windows. The seed-zero upstream model counts 172,263. The three additional donors change 65 rounded weights by 0.001. The cutoff stays at −2.13424 and the same 43,830 transcripts pass. | **Neutral at splice filtering.** The input windows are evaluated independently of hash order. | `NT_033779.5:6846873(+)` contributes the donor window `ATGGTAATACAAATAC` in Python. |
| SNAP, masked FASTA contig order | In the S. pombe base checkpoint, literal SNAP identifiers changed at 653 final CDS or mRNA records. The prediction and final model structures match. | **Neutral.** The comparison resolves SNAP protein evidence to strand and CDS coordinates. | On `NC_003421.2:1182796–1185168(+)`, `NC_003421.2-snap.171f.329` and `NC_003421.2-snap.171f.3376` name the same CDS chain. |

## D. melanogaster checkpoint validation

The base arm matches the pinned upstream annotation after resolving SNAP
evidence IDs. With external CDSs, the candidate adapter inherited from
milestone 2 changes 493 upstream CDS models and adds 294. The differences
contain 21 and 200 exact RefSeq matches respectively. Transcript F1 rises
from 53.2 to 53.9, CDS F1 from 70.1 to 71.1, and gene F1 stays at 83.7.
See the case report for sensitivity, precision, and the remaining #6 and
#7 counts before the native integration.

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

The wheel contains the Python implementation. The reference checkout
supplies the pinned comparison and the patched TransDecoder archive.
TransDecoder and SNAP's scripts run as separate tools.
