"""EviAnn's decision constants.

Every number or class set that docs/eviann_flow.md states lives here, so a change to a rule is a change to one
constant. docs/decision_map.md links each box of the flowchart to its constants and to the function that applies them.
"""

# gffcompare class codes
CODING_CLASSES = ("=", "k", "j", "m", "n")  # in order of preference
NONCODING_CLASSES = frozenset("iyuox")

# Is the match believable? j, m and n matches must keep the CDS within this many bp of the transcript.
PARTIAL_MATCH_FLANK = 300

# Local abundance filter: weight = samples x log(TPM + 1) x class factor.
ABUNDANCE_CLASS_FACTOR = {"=": 20, "k": 22, "j": 3, "q": 2}
ABUNDANCE_DEFAULT_FACTOR = 0.5
ABUNDANCE_EXPONENT = 0.5  # keep weights of at least top weight ** exponent
ABUNDANCE_EXPONENT_NO_PROTEIN = 0.75

# A protein-only model needs a start and a stop codon near its ends: codon offsets searched around each end.
PROTEIN_END_SEARCH = range(-15, 33, 3)
# Protein-only score: floor = median - margin, no floor when that is above the cap.
PROTEIN_SCORE_MARGIN = 5
PROTEIN_FLOOR_CAP = 80
PROTEIN_TIE_RATIO = 0.9999  # near ties: score above best x ratio
PROTEIN_TIE_WIDENING = 150  # the ratio drops by (protein-only loci / complete models) / this

# SNAP is skipped when the intron limit derived from the genome size exceeds this (250 Mb at ploidy 2).
SNAP_MAX_DERIVED_INTRON = 500_000

# An external CDS is used only with these classes (Aleksey's rule, eviann#6).
EXTERNAL_ACCEPTED_CLASSES = frozenset({"=", "k"})

# How far (bp) a transcript may be extended into the genome when its CDS has no start or stop.
TERMINAL_FLANK = 48
# A placed CDS must keep this share of the aligned protein length; also the repair and weak-match length limit.
MIN_ALIGNMENT_FRACTION = 0.75
# A match of any other class is weak: if its CDS was changed, it must still cover most of the transcript.
STRONG_MATCH_CLASSES = frozenset({"=", "k", "j"})

# lncRNA loci: distinct junctions / (junctions + 1) must stay at or below this.
LNC_JUNCTION_DIVERSITY_MAX = 0.66
# A final-pass StringTie lncRNA needs at least this many samples (TPM minimum: --lncrnamintpm).
LNC_MIN_SAMPLES = 2
