from pathlib import Path

from eviannpy.io import fasta

# Expected values match the compiled ufasta from EviAnn 2.0.6, given a final newline.
SAMPLE = b">a desc text\nACGT\nAC\n\n>b\n>c  x y\nNNNN\r\nac\n> s3\nA C\n>d\tq\nGG"


def write(tmp_path: Path, content: bytes) -> Path:
    path = tmp_path / "in.fa"
    path.write_bytes(content)
    return path


def test_sizes_and_total_length(tmp_path):
    path = write(tmp_path, SAMPLE)
    assert fasta.sizes(path) == [("a", 6), ("b", 0), ("c", 7), ("", 3), ("d", 2)]
    assert fasta.total_length(path) == 18


def test_one_line(tmp_path):
    path = write(tmp_path, b"PRE\n" + SAMPLE)
    assert list(fasta.one_line(path)) == [
        "PRE", ">a desc text", "ACGTAC", ">b", "", ">c  x y", "NNNN\rac", "> s3", "A C", ">d\tq", "GG",
    ]


def test_extract_keeps_records_verbatim_in_input_order(tmp_path):
    path = write(tmp_path, SAMPLE + b"\n>a\nTT\n")
    names = tmp_path / "names.txt"
    names.write_text("c a\nzz\n")
    output = fasta.extract(path, fasta.read_names(names), tmp_path / "out.fa")
    assert output.read_bytes() == b">a desc text\nACGT\nAC\n\n>c  x y\nNNNN\r\nac\n>a\nTT\n"


def test_crlf_header_name_has_no_carriage_return(tmp_path):
    path = write(tmp_path, b">chr1 x\r\nAC\r\n>chr2\r\nG\r\n")
    assert fasta.sizes(path) == [("chr1", 3), ("chr2", 2)]
    names = tmp_path / "names.txt"
    names.write_text("chr2\n")
    output = fasta.extract(path, fasta.read_names(names), tmp_path / "out.fa")
    assert output.read_bytes() == b">chr2\r\nG\r\n"
