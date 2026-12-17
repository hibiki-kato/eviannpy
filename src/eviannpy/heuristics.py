"""EviAnn's decision constants, named after the boxes of docs/eviann_flow.md.

Every number or class set that a flowchart box states lives here, so a change to a rule is a change to one
constant and the box it names. docs/decision_map.md lists the function that applies each one.
"""

# gffcompare class codes
CODING_CLASSES = ("=", "k", "j", "m", "n")  # in order of preference (F9)
NONCODING_CLASSES = frozenset("iyuox")

# CF "Is the match believable?": j, m and n matches must keep the CDS within this many bp of the transcript.
PARTIAL_MATCH_FLANK = 300

# LA "Local abundance filter": weight = samples x log(TPM + 1) x class factor.
ABUNDANCE_CLASS_FACTOR = {"=": 20, "k": 22, "j": 3, "q": 2}
ABUNDANCE_DEFAULT_FACTOR = 0.5
ABUNDANCE_EXPONENT = 0.5  # keep weights of at least top weight ** exponent
ABUNDANCE_EXPONENT_NO_PROTEIN = 0.75

# UP2 "start codon and stop codon near the ends": codon offsets searched around each end.
PROTEIN_END_SEARCH = range(-15, 33, 3)
# UP3 protein-only score: floor = median - margin, no floor when that is above the cap.
PROTEIN_SCORE_MARGIN = 5
PROTEIN_FLOOR_CAP = 80
PROTEIN_TIE_RATIO = 0.9999  # near ties: score above best x ratio
PROTEIN_TIE_WIDENING = 150  # the ratio drops by (protein-only loci / complete models) / this

# DAB: SNAP is skipped when the intron limit derived from the genome size exceeds this (250 Mb at ploidy 2).
SNAP_MAX_DERIVED_INTRON = 500_000

# C2/F0 external CDS selection: an external CDS is used only with these classes (Aleksey's rule, eviann#6).
EXTERNAL_ACCEPTED_CLASSES = frozenset({"=", "k"})

# F5 "extend the transcript into the genome up to 48 bp" when no start or stop is found.
TERMINAL_FLANK = 48
# F6 "CDS still at least 75% of the protein length", also the repair and weak-match length limit.
MIN_ALIGNMENT_FRACTION = 0.75
# F8 "Weak match (not = k j) and CDS changed": these classes are never weak.
STRONG_MATCH_CLASSES = frozenset({"=", "k", "j"})

# F13 lncRNA loci: distinct junctions / (junctions + 1) must stay at or below this.
LNC_JUNCTION_DIVERSITY_MAX = 0.66
# F13: a final-pass StringTie lncRNA needs at least this many samples (TPM minimum: --lncrnamintpm).
LNC_MIN_SAMPLES = 2
