
import pytest

from mlvamaps.io import write_tsv












def test_atomic_tsv_failure_preserves_previous_result_and_removes_temporary(tmp_path):
    path = tmp_path / "calls.tsv"
    path.write_text("previous complete result\n")
    def broken_rows():
        yield {"locus": "L"}
        raise RuntimeError("interrupted evidence generator")
    with pytest.raises(RuntimeError, match="interrupted"):
        write_tsv(broken_rows(), path, ["locus"])
    assert path.read_text() == "previous complete result\n"
    assert list(tmp_path.iterdir()) == [path]


def test_cli_exposes_positive_resource_limits():
    from mlvamaps.cli import build_parser, _fastq_limits
    parser = build_parser()
    args = parser.parse_args(["call", "--fastq-max-candidates", "32"])
    assert _fastq_limits(args).maximum_candidates == 32
    with pytest.raises(SystemExit):
        parser.parse_args(["call", "--fastq-max-likelihood-cells", "0"])
