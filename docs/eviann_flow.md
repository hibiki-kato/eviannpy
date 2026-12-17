# EviAnn decision flow (upstream f39cb9b)

What upstream EviAnn decides and why, at the level of the biological heuristics, read from `src/eviann.sh` and its
helper scripts at f39cb9b (2026-12-05). Not a code map: one box is one decision a human designed, not one perl block.
Numbers are the defaults. Stage names in the subgraph titles are the `*.success` markers.

Known bugs are marked **BUG** ([#6](https://github.com/alekseyzimin/eviann/issues/6),
[#7](https://github.com/alekseyzimin/eviann/issues/7)). Blue diamonds are branches on what the user provided;
white diamonds are decisions EviAnn makes from the data. Grey boxes drop something.

Both bugs are fixed upstream. `8a105d7` fixes #6: a second gffcompare without external CDSs gives the transcript its
protein match when the external match is not `=` or `k`. `c46cca8` fixes #7 by skipping the `EviAnnP` copy of a protein
replaced by an external CDS. This chart still shows f39cb9b.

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
  H --> ST["StringTie per sample<br/>drop transcripts with TPM and FPKM both at or below min TPM (0)"]
  LR --> STL["StringTie long-read mode"]
  RT -->|short + long, same sample| STM["HISAT2 + minimap2<br/>StringTie mixed mode"]
end

%% ---------------- transcripts_merge ----------------
subgraph TM["<span style='font-size:26px;font-weight:bold'>transcripts_merge: one transcript set</span>"]
  ST & STL & STM & E2 --> J["Count splice junction reads over all samples"]
  J --> NS{"How many samples?"}
  NS -->|one| ONE["Use it as is<br/>(samples = 1, TPM kept)"]
  NS -->|several| MG["Merge across samples (gffcompare)<br/>keep a transcript if seen in at least 10% of samples<br/>or max TPM at least 100<br/>its name records sample count and max TPM"]
end

%% ---------------- proteins ----------------
subgraph PA["<span style='font-size:26px;font-weight:bold'>protein2genome: protein evidence</span>"]
  P --> DP{"Proteins given?"}
  DP -->|yes| PD["Drop identical protein sequences"]
  DP -->|no| DC{"External CDSs given?"}
  DC -->|no| DSF{"Swiss-Prot file given (-s)?"}
  DSF -->|yes| SPU["Use Swiss-Prot as the protein evidence"]
  DSF -->|no| SPD["Download Swiss-Prot from UniProt<br/>and use it as the protein evidence"]
  SPD -->|download fails| ERR["Stop: download failed"]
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
  CB1 --> RTX["Trim readthrough exons<br/>(UTR exons running into a neighbouring protein or coded gene)"]
  TH & RTX --> SF["Keep transcripts above the threshold<br/>multi-exon transcripts with the same introns: one copy, ends averaged"]

  SF --> LA["Local abundance filter, per locus and per protein:<br/>weight = samples x log(TPM+1) x class factor (= 20, k 22, j 3, other 0.5)<br/>keep if weight at least top weight ^0.5 (^0.75 when no protein)"]
  LA --> CB2["Second combine<br/>-> complete models, transcripts without protein (u), unused proteins"]
  CB2 --> RD["Readthrough transcripts: one transcript bridging two separate groups<br/>at a locus with more than 4 transcripts -> removed"]

  CB2 --> UP{"Unused protein alignments<br/>(no transcript)"}
  UP --> UP1["Splice sites must pass the same threshold<br/>drop readthrough proteins"]
  UP1 --> UP2["Need a start codon and a stop codon near the ends<br/>no in-frame stop"]
  UP2 --> UP3["Score = 100 - (100 - similarity) / number of proteins with this intron chain<br/>(agreement between species raises it)<br/>floor: median - 5 (no floor if that is above 80)<br/>per locus keep the best and near ties;<br/>tie margin widens when protein-only loci are many vs complete models<br/>one per intron chain; externals always kept"]
  UP3 --> BUP["Protein-only candidates"]

  CB2 --> UT{"Transcripts with no protein match (u)"}
  UT --> TD["TransDecoder longest ORF (at least 75 aa)<br/>+ BLAST to the input proteins (e-value 1e-6)<br/>internal ORFs (no start, no stop) dropped"]
  TD --> UCDS["ORF-derived CDS candidates"]

  C1 --> JP["Transcripts matching a protein with class j:<br/>the protein alignment itself also becomes a candidate"]

  X --> XC{"External CDSs given, and proteins too?"}
  XC -->|"no"| XCN["Nothing to add here"]
  XC -->|"yes"| XC0["Ab initio step switched off"]
  XC -->|"yes"| XC1{"Does the external match something?"}
  XC1 -->|"same introns as, or inside, a complete model,<br/>a protein-only candidate, or a transcript"| XC2["Added as a CDS candidate"]
  XC1 -->|"overlaps no gene model"| XC3["Added as a CDS candidate<br/>and as a protein-only candidate"]
  XC1 -->|"conflicts with a model<br/>(different introns, extends it)"| XC5["Discarded"]
  XC2 --> XC4["ORF-derived CDSs that match an external are removed"]

  RD & BUP & JP & XC3 --> ALL["All transcripts:<br/>StringTie + protein-only + j proteins"]
  UCDS & XC2 & XC4 --> CDSALL["All CDS candidates:<br/>protein alignments + externals + ORF-derived"]
  ALL & CDSALL --> C2["Match each transcript to ONE best CDS candidate (gffcompare)"]

  C2 --> CF{"Is the match believable?"}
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
  F0 -->|"external, not = or k"| BUG6["Transcript dropped<br/>BUG #6: its protein match is lost"]
  F0 -->|"otherwise"| F1{"Redundant: contained in another transcript?"}
  F1 -->|"yes (except externals, and protein-only models<br/>inside a StringTie transcript)"| DROP1["Dropped"]
  F1 -->|no| F2["Place CDS on the transcript"]
  F2 --> F3{"CDS length a multiple of 3?"}
  F3 -->|no| F3a["Use TransDecoder frame,<br/>else trim at the end with a valid start,<br/>else at the start with a valid stop, else drop"]
  F3 -->|yes| F4
  F3a --> F4["Cut at in-frame stops, keeping the frame"]
  F4 --> F5["Find start and stop codons within the transcript<br/>if not found and the CDS reaches the transcript end:<br/>extend the transcript into the genome up to 48 bp"]
  F5 --> F6{"CDS still at least 75% of the protein length?"}
  F6 -->|no| F6a["Longest ORF in the TransDecoder frame,<br/>else drop"]
  F6 -->|yes| F7
  F6a --> F7{"Start and stop both present?<br/>(--partial: at least one)"}
  F7 -->|no| DROP2["Dropped"]
  F7 -->|yes| F8{"Weak match (not = k j) and CDS changed<br/>and CDS under 75% of the transcript?"}
  F8 -->|yes| DROP3["Dropped"]
  F8 -->|no| F9["Output per locus: StringTie transcripts first, then protein-only models,<br/>then external-only models; within each = k j m n<br/>skip a protein-only model whose protein was already used<br/>skip a protein-only or external model whose CDS exons are already output"]
  F9 --> F10["Mark the CDS's protein as used<br/>BUG #7: if an external replaced protein P,<br/>P is not marked and comes out again as protein-only"]
  NC --> F12{"Non-coding locus"}
  F12 --> F13["Only if no coding gene overlaps<br/>and junctions agree (distinct / total at most 0.66)<br/>and TPM at least lncRNA min (0) and at least 2 samples<br/>-> lncRNA"]
end

%% ---------------- ab_initio ----------------
subgraph AB["<span style='font-size:26px;font-weight:bold'>ab_initio (skipped when -c is given together with proteins, or for large genomes)</span>"]
  F10 --> DAB{"Ab initio switched off?<br/>(-c with proteins, or the intron limit derived<br/>from the genome size is above 500 kb)"}
  DAB -->|yes| L1
  DAB -->|no| AB1["Train SNAP on the first isoform of complete models with class = or k"]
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
  F13 --> OUT

subgraph PS["<span style='font-size:26px;font-weight:bold'>pseudo_detect: processed pseudogenes</span>"]
  L1 --> PS1{"Single-exon gene whose protein is at least 95% identical over at least 95% length<br/>to another multi-exon gene's protein?"}
  PS1 -->|yes| PS1a["Labelled processed_pseudogene, CDS removed"]
  PS1 -->|no| PS2["Gene kept as is"]
  PS1a --> PS2
end

subgraph FN["<span style='font-size:26px;font-weight:bold'>functional (-f) and add_external (--extra)</span>"]
  PS2 --> DF{"Functional annotation requested?"}
  DF -->|yes| DSP{"Swiss-Prot file given?"}
  DSP -->|no| DL["Download Swiss-Prot from UniProt"]
  DSP -->|yes| FN1
  DL --> FN1["BLAST proteins to Swiss-Prot (e-value 1e-6)<br/>-> product names from the best hit"]
  PS2 --> DX{"Extra GFF given?"}
  DX -->|yes| FN2["Add its features to the annotation"]
end

PS2 --> OUT["genome.pseudo_label.gff<br/>proteins.fasta, transcripts.fasta"]

classDef bug fill:#fdd,stroke:#c00,color:#600
class BUG6,F10 bug
classDef ask fill:#eef,stroke:#66c
class DM,DMT,DE,DR,DP,DC,DSF,XC,DAB,DF,DSP,DX ask
classDef drop fill:#eee,stroke:#999,color:#555
class DROP0,DROP1,DROP2,DROP3,XC5,ERR drop
```

## Notes

- "Match to ONE best candidate" (gffcompare) appears twice; it is the root of both bugs. A transcript can only carry
  the candidate gffcompare picked, so a rejected external leaves nothing (#6) and the replaced protein is forgotten
  (#7). eviannpy keeps every candidate and the proteins that support each emitted transcript, so neither bug occurs.
- `-c` together with proteins switches off the ab initio step. So does a genome whose derived maximum intron is above
  500 kb (250 Mb at ploidy 2), unless `-m` sets the maximum intron.
- Thresholds that adapt to the data: the splice-score threshold (99.9% of protein-supported transcripts pass) and the
  protein-only score threshold (median - 5). Everything else is a fixed constant.
- Other upstream bugs and the measured eviannpy differences: [upstream findings](upstream_findings.md),
  [known differences](known_differences.md). Stage-to-module mapping: [stage map](stage_map.md). Box-to-function
  mapping and how to change a rule: [decision map](decision_map.md).
- Sources (upstream `src/`): `eviann.sh` 307-1164; `filter_by_score.pl`, `filter_by_local_abundance.pl`, `filter_by_class_code.pl`,
  `detect_readthroughs.pl`, `filter_unused_proteins.pl`, `check_cds.pl`, `combine_gene_protein_gff.pl`.
