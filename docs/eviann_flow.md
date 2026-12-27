# eviannpy biological decision flow

The biological processing and evidence-selection rules in the current Python implementation (updated 2026-12-17).
Numbers are defaults. Blue diamonds branch on supplied evidence; white diamonds are decisions from the data.
Grey boxes discard candidates. Node IDs map to linked Python functions in the [decision map](decision_map.md).

The chart covers alignment, transcript assembly, CDS selection and repair, gene grouping, and annotation.
Memory limits, scheduling, checkpoint/resume, downloads, and other execution controls are outside its scope.
SNAP is shown as an optional biological step; execution eligibility is documented in the [stage map](stage_map.md).

```mermaid
flowchart TD

%% ---------------- inputs ----------------
subgraph IN["<span style='font-size:26px;font-weight:bold'>Inputs</span>"]
  G["Genome"]
  R["RNA-seq samples<br/>(short, long, or mixed)"]
  P["Proteins from related species"]
  E["Transcripts from related species (-e)"]
  X["External CDSs for this genome (-c)"]
end

G --> DM{"Maximum intron length given?"}
DM -->|yes| MI0["Use it"]
DM -->|no| MI["Estimate from genome size and ploidy<br/>= sqrt(genome kb / ploidy x 2) x 1000, at least 100 kb"]
G --> DMT{"Mitochondrial contigs listed?"}
DMT -->|yes| MT["Use the mitochondrial genetic code<br/>(stop codons) on those contigs"]

%% ---------------- transcripts_assemble ----------------
subgraph TA["<span style='font-size:26px;font-weight:bold'>transcripts_assemble: build transcripts per sample</span>"]
  E --> DE{"Transcripts from related species given?"}
  DE -->|no| DE0["Skip"]
  DE -->|yes| E1["Align with minimap2 (spliced)<br/>per read keep the best 2 alignments, plus any with MAPQ > 0<br/>snap splice sites to canonical<br/>count each read 6 times (weight in assembly)"]
  E1 --> E2["StringTie = sample 0, ids REFSTRG"]
  R --> DR{"RNA-seq given?"}
  DR -->|no| DR0["Only related-species transcripts<br/>(none of either: stop, no transcripts)"]
  DR -->|yes| RT{"Read type, per sample?"}
  RT -->|short reads| H["HISAT2, introns 20 bp to max"]
  RT -->|long reads| LR["minimap2 spliced (Iso-seq / ONT)"]
  H --> ST["StringTie per sample<br/>drop transcripts with TPM and FPKM both at or below min TPM (0)<br/>number loci by position"]
  LR --> STL["StringTie long-read mode"]
  RT -->|short + long, same sample| STM["HISAT2 + minimap2<br/>StringTie mixed mode"]
end

%% ---------------- transcripts_merge ----------------
subgraph TM["<span style='font-size:26px;font-weight:bold'>transcripts_merge: one transcript set</span>"]
  ST & STL & STM & E2 --> J["Count splice junction reads over all samples"]
  J --> NS{"How many samples?"}
  NS -->|one| ONE["Use it as is<br/>(samples = 1, TPM kept)"]
  NS -->|several| MG["Merge across samples (gffcompare)<br/>keep a transcript if seen in at least 10% of samples<br/>or max TPM at least 100<br/>choose the longest transcript ends per intron chain<br/>ties use the first sample; retain sample count and max TPM"]
end

%% ---------------- proteins ----------------
subgraph PA["<span style='font-size:26px;font-weight:bold'>protein2genome: protein evidence</span>"]
  P --> DP{"Proteins given?"}
  DP -->|yes| PD["Drop identical protein sequences"]
  DP -->|no| DC{"External CDSs given?"}
  DC -->|no| DSF{"Swiss-Prot file given (-s)?"}
  DSF -->|yes| SPU["Use Swiss-Prot as the protein evidence"]
  DSF -->|no| SPD["Use the default Swiss-Prot protein evidence"]
  SPU & SPD --> PD
  PD --> PM["miniprot to genome<br/>k = 5 (6 if genome over 1 Gb), up to 20 hits"]
end

%% ---------------- merge ----------------
subgraph MERGE["<span style='font-size:26px;font-weight:bold'>merge: transcripts + proteins -> gene models</span>"]
  ONE & MG --> O1
  PM --> O1
  DC -->|yes| XONLY["External CDSs used as the protein evidence"]
  XONLY --> O1

  O1["Fix transcript strand<br/>single-exon transcript flipped if the reverse strand matches a protein (= or k)<br/>unstranded transcript takes the strand of its protein match, else dropped"]
  O1 --> O2["Single-exon transcript vs multi-exon transcripts:<br/>drop if inside or overlapping their exons on the same strand<br/>keep if in an intron, opposite strand, retained-intron-like, or apart"]
  O2 --> C1["Match each transcript to its single best protein alignment (gffcompare)<br/>class code: = same introns, k protein inside transcript,<br/>j shares some junctions, others = no coding match"]

  C1 --> CB1["First combine: put the protein CDS on the transcript<br/>-> complete models (start and stop found)"]

  CB1 --> SP["Learn splice-site models (Markov chains)<br/>positive: introns of complete models with class =<br/>negative: RNA-seq junctions with at most 2 reads that are in no transcript<br/>model order grows with training introns (1024, 4096)"]
  SP --> SS["Score the splice sites of every transcript"]
  SS --> TH["Score = splice score<br/>+ number of samples (if more than 1)<br/>+ 30 if same introns as a protein (=)<br/>related-species transcripts: 30<br/>threshold: the score 99.9% of = transcripts pass"]
  CB1 --> RTX["Trim readthrough exons<br/>(UTR exons running into a neighbouring protein or coded gene)<br/>a trimmed part that matches another protein exactly stays as a transcript"]
  TH & RTX --> SF["Keep transcripts above the threshold<br/>multi-exon transcripts with the same introns: one copy, ends averaged"]

  SF --> LA["Local abundance filter, per locus and per protein:<br/>weight = samples x log(TPM+1) x class factor (= 20, k 22, j 3, other 0.5)<br/>keep if weight at least top weight ^0.5 (^0.75 when no protein)"]
  LA --> CB2["Second combine<br/>-> complete models, transcripts without protein (u), unused proteins"]
  CB2 --> RD["Readthrough transcripts: one transcript bridging two separate groups<br/>at a locus with more than 4 transcripts -> removed"]

  CB2 --> UP{"Unused protein alignments<br/>(no transcript)"}
  UP --> UP1["Both junction score and 7-mer score must exceed the splice threshold<br/>drop readthrough proteins"]
  UP1 --> UP2["Need a start codon and a stop codon near the ends<br/>gffread validity filter excludes in-frame stops"]
  UP2 --> UP3["Score = 100 - (100 - similarity) / number of proteins with this intron chain<br/>(similarity = mean identity and similarity;<br/>duplicate-chain support raises the score)<br/>floor: median - 5 (no floor if that is above 80)<br/>per locus keep the best and near ties;<br/>tie margin widens when protein-only loci are many vs complete models<br/>one per intron chain; externals always kept"]
  UP3 --> BUP["Protein-only candidates"]

  CB2 --> UT{"Transcripts with no protein match (u)"}
  UT --> TD["TransDecoder longest ORF (at least 75 aa)<br/>+ BLAST to the input proteins (e-value 1e-6)<br/>internal ORFs (no start, no stop) dropped"]
  TD --> UCDS["ORF-derived CDS candidates"]

  C1 --> JP["Transcripts matching a protein with class j:<br/>the protein alignment itself also becomes a candidate"]

  X --> XC{"External CDSs given, and proteins too?"}
  XC -->|"no"| XCN["Nothing to add here"]
  XC -->|"yes"| XC1{"Does the external match something?"}
  XC1 -->|"same introns as, or inside, a complete model,<br/>a protein-only candidate, or a transcript"| XC2["Added as a CDS candidate"]
  XC1 -->|"overlaps no gene model"| XC3["Added as a CDS candidate<br/>and as a protein-only candidate"]
  XC1 -->|"conflicts with a model<br/>(different introns, extends it)"| XC5["Discarded"]
  XC2 --> XC4["ORF-derived CDSs that match an external are removed"]

  RD & BUP & JP & XC3 --> ALL["All transcripts:<br/>StringTie + protein-only + j proteins"]
  UCDS & XC2 & XC4 --> CDSALL["All CDS candidates:<br/>protein alignments + externals + ORF-derived"]
  ALL & CDSALL --> C2["Find the best CDS match (gffcompare)<br/>with external CDS evidence, also retain every trmap candidate<br/>and the best match without external CDSs"]
  C2 --> C2S["Choose the CDS by the ordered evidence rules below<br/>record supporting proteins when an external CDS is chosen"]

  C2S --> CF{"Is the selected match believable?"}
  CF -->|"= k, or no coding match (u i y o x)"| BR
  CF -->|"j m n and the CDS stays within 300 bp of the transcript"| BR
  CF -->|"otherwise, incl. c (transcript is a fragment of the CDS)"| DROP0["Transcript dropped"]
  BR["Broken ORF repair: CDSs with a frame shift or in-frame stop<br/>-> TransDecoder + BLAST to the protein that suggested them -> fixed frame"]
  BR --> F0
end

%% ---------------- final combine, per transcript ----------------
subgraph FIN["<span style='font-size:26px;font-weight:bold'>Final combine: decide each transcript</span>"]
  F0{"Best match class?"}
  F0 -->|"i y u o x"| NC["Non-coding candidate"]
  F0 -->|"otherwise"| F1{"Redundant: contained in another transcript?"}
  F1 -->|"yes (except externals, and protein-only models<br/>inside a StringTie transcript)"| DROP1["Dropped"]
  F1 -->|no| F2["Place the selected CDS or its repaired frame on the transcript"]
  F2 --> F2X{"Is the transcript itself an external CDS model?"}
  F2X -->|yes| F9
  F2X -->|no| F3{"CDS length a multiple of 3?"}
  F3 -->|no| F3a["Trim at the end with a valid start,<br/>else at the start with a valid stop, else drop"]
  F3 -->|yes| F4
  F3a --> F4["Cut at in-frame stops, keeping the frame"]
  F4 --> F5["Find start and stop codons within the transcript<br/>if not found and the CDS reaches the transcript end:<br/>extend the transcript into the genome up to 48 bp"]
  F5 --> F6{"CDS still at least 75% of the protein length?"}
  F6 -->|no| DROP4["Dropped"]
  F6 -->|yes| F7
  F7{"Start and stop both present?<br/>(--partial: at least one)"}
  F7 -->|no| DROP2["Dropped"]
  F7 -->|yes| F8{"Weak match (not = k j) and CDS changed<br/>and CDS under 75% of the transcript?"}
  F8 -->|yes| DROP3["Dropped"]
  F8 -->|no| F9["Output per locus: StringTie transcripts first, then protein-only models,<br/>then external-only models; within each = k j m n<br/>skip a protein-only model whose protein was already used<br/>skip a protein-only or external model whose CDS exons are already output"]
  F9 --> F10["Mark selected references as used<br/>an emitted RNA transcript carrying an external CDS also consumes its supporting proteins<br/>remove their redundant protein-only models and shrink gene spans"]
  F10 --> EV["Label evidence: protein_only only if a protein-derived model carries its own CDS<br/>transcript_only for an ORF-derived CDS; otherwise complete"]
  NC --> F12{"Non-coding locus"}
  F12 --> F13["Only if no coding gene overlaps<br/>and junctions agree (distinct junctions / (junction count + 1) at most 0.66)<br/>and final StringTie models have TPM at least lncRNA min (0) and at least 2 samples<br/>-> lncRNA"]
end

%% ---------------- ab_initio ----------------
subgraph AB["<span style='font-size:26px;font-weight:bold'>Optional ab initio gene prediction</span>"]
  EV --> DAB{"Add SNAP-supported CDS candidates?"}
  DAB -->|no| L1
  DAB -->|yes| AB1["Train SNAP on the first isoform of complete models with class = or k"]
  AB1 --> AB2["Predict genes only around transcripts with no CDS<br/>(genome masked except 2 kb around them)"]
  AB2 --> AB3["Keep predictions that match a protein (=)<br/>or a transcript (= or k)"]
  AB3 --> DAB2{"Any kept?"}
  DAB2 -->|no| L1
  DAB2 -->|yes| AB4["Combine again with these as extra CDS candidates"]
end

%% ---------------- loci, pseudo, functional ----------------
subgraph LOC["<span style='font-size:26px;font-weight:bold'>loci: genes</span>"]
  AB4 --> L1["Group transcripts into genes by CDS overlap<br/>(CDS ends shrunk by 8 bp so touching CDSs stay apart)"]
end
  F13 --> L1

subgraph PS["<span style='font-size:26px;font-weight:bold'>pseudo_detect: processed pseudogenes</span>"]
  L1 --> PS1{"Single-exon gene whose protein is at least 95% identical over at least 95% length<br/>to another multi-exon gene's protein?"}
  PS1 -->|yes| PS1a["Labelled processed_pseudogene, CDS removed"]
  PS1 -->|no| PS2["Gene kept as is"]
  PS1a --> PS2
end

subgraph FN["<span style='font-size:26px;font-weight:bold'>functional (-f) and add_external (--extra)</span>"]
  PS2 --> DF{"Functional annotation requested?"}
  DF -->|yes| FN1["BLAST proteins to Swiss-Prot (e-value 1e-6)<br/>-> product names from the best hit"]
  DF -->|no| DX{"Extra GFF given?"}
  FN1 --> DX
  DX -->|yes| FN2["Add extra gene models unless they overlap an existing gene on the same strand"]
end

DX -->|no| OUT["Final gene annotation (GFF)<br/>protein and transcript sequences (FASTA)"]
FN2 --> OUT

classDef ask fill:#eef,stroke:#66c
class DM,DMT,DE,DR,DP,DC,DSF,XC,DAB,DF,DX ask
classDef drop fill:#eee,stroke:#999,color:#555
class DROP0,DROP1,DROP2,DROP3,DROP4,XC5 drop
```

## CDS selection with external evidence (C2S)

Apply these rules in order; the first applicable rule wins. Without external CDS evidence, keep gffcompare's match.

| Rule ID | Biological decision |
| --- | --- |
| CS1 | Keep the best match if it is a protein, transcript ORF, or SNAP CDS. |
| CS2 | Keep the best external CDS if its class is `=` or `k`. |
| CS3 | Otherwise use another external CDS with `=` or `k`, ranking exact matches, shared junctions, overlap, then ID. |
| CS4 | Otherwise use the coding match found without external CDSs. |
| CS5 | Otherwise use another coding candidate that is not external, ranked by class, shared junctions, overlap, then ID. |
| CS6 | Otherwise retain the noncoding result found without external CDSs. |

When an external CDS is chosen, record the supporting protein match and coding protein candidates with the same
CDS chain as that match or the chosen external CDS. Suppress their protein-only copies only if the RNA transcript
carrying that external CDS is actually emitted (F10).

## Notes

- External CDS evidence is tagged `EviAnnE`; protein-derived transcript candidates use `EviAnnP`.
  CDS matching is taken from the selected reference; no special self-reference override is needed for
  an `EviAnnP` transcript ending in `_EXTERNAL`.
- Evidence labels (EV) describe the emitted model, not just its original source. The label is assigned during
  record construction; EV groups that rule for readability rather than showing a separate execution pass.
- Thresholds that adapt to the data include the splice-score threshold (99.9% of protein-supported transcripts
  pass), Markov order, local abundance, and protein-only score thresholds and near-tie margins.
- Historical upstream bugs and measured annotation differences: [upstream findings](upstream_findings.md),
  [known differences](known_differences.md). Implementation entry points and constants for all chart nodes and
  selection rules: [decision map](decision_map.md). Files and stage boundaries: [stage map](stage_map.md).
