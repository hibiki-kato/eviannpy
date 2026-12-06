import numpy as np

from eviannpy.integrate.coding import CodonPositions, ExonicCoordinates, _blocks_extension
from eviannpy.model import Interval


def test_mitochondrial_stop_table():
    sequence = b"ATGTGAAAATAGAGA"
    assert CodonPositions(sequence, False).first_stop(0, len(sequence)) == 3
    assert CodonPositions(sequence, True).first_stop(0, len(sequence)) == 9
    assert CodonPositions(b"ATGAGG", True).first_stop(0, 6) == 3
    assert CodonPositions(b"ATGAGG", False).first_stop(0, 6) is None


def test_transcript_coordinates_on_both_strands():
    exons = Interval(10, 15), Interval(30, 35)
    assert ExonicCoordinates(exons, "+").genomic(2, 10, Interval(10, 35)) == Interval(12, 33)
    assert ExonicCoordinates(exons, "-").genomic(2, 10, Interval(10, 35)) == Interval(12, 33)
    assert ExonicCoordinates(exons, "-").offset(33) == 2


def test_donor_scores_include_sequence_past_the_proposed_extension():
    matrix = np.ones((16, 5))
    matrix[:, 4] = 0
    matrix[7:, :4] = -10
    assert not _blocks_extension(b"GTAA", b"AAA", matrix, downstream=b"GTAAAAAAAAAAAAAA")
