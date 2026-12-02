import json

import pytest

from clipkit.api import clipkit
from clipkit.clipkit import execute
from clipkit.files import FileFormat
from clipkit.logger import logger, log_file_logger
from clipkit.helpers import SeqType
from clipkit.modes import StopCodonMode, TrimmingMode


def test_execute_invalid_input_format_does_not_crash(tmp_path):
    input_file = tmp_path / "not_alignment.txt"
    input_file.write_text("hello world\n")
    output_file = tmp_path / "out.fa"

    exit_code = execute(
        input_file=str(input_file),
        input_file_format=None,
        output_file=str(output_file),
        output_file_format=FileFormat.fasta,
        sequence_type=None,
        gaps=0.9,
        gap_characters=None,
        complement=False,
        codon=False,
        ends_only=False,
        mode=TrimmingMode.gappy,
        use_log=False,
        quiet=True,
    )

    assert exit_code == 1
    assert not output_file.exists()


def test_validate_only_invalid_input_format_does_not_write_output(tmp_path):
    input_file = tmp_path / "not_alignment.txt"
    input_file.write_text("hello world\n")
    output_file = tmp_path / "out.fa"

    exit_code = execute(
        input_file=str(input_file),
        input_file_format=None,
        output_file=str(output_file),
        output_file_format=FileFormat.fasta,
        sequence_type=None,
        gaps=0.9,
        gap_characters=None,
        complement=False,
        codon=False,
        ends_only=False,
        mode=TrimmingMode.gappy,
        use_log=False,
        quiet=True,
        validate_only=True,
    )

    assert exit_code == 1
    assert not output_file.exists()


def test_execute_invalid_input_format_with_log_leaves_no_log_file(tmp_path):
    input_file = tmp_path / "not_alignment.txt"
    input_file.write_text("hello world\n")
    output_file = tmp_path / "out.fa"
    initial_handlers = len(log_file_logger.handlers)

    exit_code = execute(
        input_file=str(input_file),
        input_file_format=None,
        output_file=str(output_file),
        output_file_format=FileFormat.fasta,
        sequence_type=None,
        gaps=0.9,
        gap_characters=None,
        complement=False,
        codon=False,
        ends_only=False,
        mode=TrimmingMode.gappy,
        use_log=True,
        quiet=True,
    )

    assert exit_code == 1
    assert not output_file.exists()
    assert not (tmp_path / "out.fa.log").exists()
    assert len(log_file_logger.handlers) == initial_handlers


def test_execute_valid_input_returns_none(tmp_path):
    output_file = tmp_path / "simple.out.fa"

    exit_code = execute(
        input_file="tests/integration/samples/simple.fa",
        input_file_format=None,
        output_file=str(output_file),
        output_file_format=FileFormat.fasta,
        sequence_type=None,
        gaps=0.9,
        gap_characters=None,
        complement=False,
        codon=False,
        ends_only=False,
        mode=TrimmingMode.gappy,
        use_log=True,
        quiet=True,
    )

    assert exit_code is None
    assert output_file.exists()
    assert (tmp_path / "simple.out.fa.log").exists()


def test_execute_restores_logger_disabled_flag(tmp_path):
    output_file = tmp_path / "simple.out.fa"
    original_disabled = logger.disabled
    logger.disabled = False

    execute(
        input_file="tests/integration/samples/simple.fa",
        input_file_format=None,
        output_file=str(output_file),
        output_file_format=FileFormat.fasta,
        sequence_type=None,
        gaps=0.9,
        gap_characters=None,
        complement=False,
        codon=False,
        ends_only=False,
        mode=TrimmingMode.gappy,
        use_log=False,
        quiet=True,
    )

    assert logger.disabled is False
    logger.disabled = original_disabled


def test_execute_cleans_up_log_file_handler(tmp_path):
    output_file = tmp_path / "simple.logtest.fa"
    initial_handlers = len(log_file_logger.handlers)

    execute(
        input_file="tests/integration/samples/simple.fa",
        input_file_format=None,
        output_file=str(output_file),
        output_file_format=FileFormat.fasta,
        sequence_type=None,
        gaps=0.9,
        gap_characters=None,
        complement=False,
        codon=False,
        ends_only=False,
        mode=TrimmingMode.gappy,
        use_log=True,
        quiet=True,
    )

    assert len(log_file_logger.handlers) == initial_handlers


def test_api_restores_logger_disabled_flag():
    original_disabled = logger.disabled
    logger.disabled = False

    clipkit(
        input_file_path="tests/integration/samples/simple.fa",
        mode=TrimmingMode.gappy,
        gaps=0.3,
        sequence_type="nt",
    )

    assert logger.disabled is False
    logger.disabled = original_disabled


@pytest.mark.parametrize(("newline", "repeats"), [("\r\n", 1), ("\n", 8192), ("\r\n", 8192)])
def test_api_reads_ascii_fasta_text_without_temp_files(tmp_path, mocker, newline, repeats):
    raw = newline.join([">first a header", "Ac-G" * repeats, ">second", "At-G" * repeats, ""])
    source = tmp_path / "input.fa"
    source.write_bytes(raw.encode("ascii"))
    options = {"mode": TrimmingMode.gappy, "gaps": 0.5, "sequence_type": "nt"}
    mocker.patch("clipkit.api.NamedTemporaryFile", side_effect=AssertionError)

    expected, expected_stats = clipkit(input_file_path=str(source), **options)
    actual, actual_stats = clipkit(raw_alignment=raw, **options)

    assert actual.msa.header_info == expected.msa.header_info
    assert [str(row.seq) for row in actual.trimmed] == [
        str(row.seq) for row in expected.trimmed
    ]
    assert actual_stats.summary == expected_stats.summary


def test_execute_dry_run_writes_no_output_files(tmp_path):
    output_file = tmp_path / "dryrun.out.fa"

    execute(
        input_file="tests/integration/samples/simple.fa",
        input_file_format=None,
        output_file=str(output_file),
        output_file_format=FileFormat.fasta,
        sequence_type=None,
        gaps=0.9,
        gap_characters=None,
        complement=True,
        codon=False,
        ends_only=False,
        mode=TrimmingMode.gappy,
        use_log=True,
        quiet=True,
        dry_run=True,
    )

    assert not output_file.exists()
    assert not (tmp_path / "dryrun.out.fa.complement").exists()
    assert not (tmp_path / "dryrun.out.fa.log").exists()


def test_execute_validate_only_writes_no_output_files(tmp_path):
    output_file = tmp_path / "validate.out.fa"

    execute(
        input_file="tests/integration/samples/simple.fa",
        input_file_format=None,
        output_file=str(output_file),
        output_file_format=FileFormat.fasta,
        sequence_type=None,
        gaps=0.9,
        gap_characters=None,
        complement=True,
        codon=False,
        ends_only=False,
        mode=TrimmingMode.gappy,
        use_log=True,
        quiet=True,
        validate_only=True,
    )

    assert not output_file.exists()
    assert not (tmp_path / "validate.out.fa.complement").exists()
    assert not (tmp_path / "validate.out.fa.log").exists()


def test_execute_writes_report_json_for_dry_run(tmp_path):
    output_file = tmp_path / "report.out.fa"
    report_file = tmp_path / "report.json"

    execute(
        input_file="tests/integration/samples/simple.fa",
        input_file_format=None,
        output_file=str(output_file),
        output_file_format=FileFormat.fasta,
        sequence_type=None,
        gaps=0.9,
        gap_characters=None,
        complement=False,
        codon=False,
        ends_only=False,
        mode=TrimmingMode.gappy,
        use_log=False,
        quiet=True,
        dry_run=True,
        report_json=str(report_file),
    )

    assert report_file.exists()
    payload = json.loads(report_file.read_text())
    assert payload["status"] == "completed"
    assert payload["dry_run"] is True
    assert payload["validate_only"] is False
    assert "stats" in payload


def test_execute_writes_report_json_for_validate_only(tmp_path):
    output_file = tmp_path / "validate.report.out.fa"
    report_file = tmp_path / "validate.report.json"

    execute(
        input_file="tests/integration/samples/simple.fa",
        input_file_format=None,
        output_file=str(output_file),
        output_file_format=FileFormat.fasta,
        sequence_type=None,
        gaps=0.9,
        gap_characters=None,
        complement=False,
        codon=False,
        ends_only=False,
        mode=TrimmingMode.gappy,
        use_log=False,
        quiet=True,
        validate_only=True,
        report_json=str(report_file),
    )

    assert report_file.exists()
    payload = json.loads(report_file.read_text())
    assert payload["status"] == "validated"
    assert payload["validate_only"] is True
    assert payload["dry_run"] is False
    assert "stats" not in payload


def test_validate_only_checks_cst_auxiliary_file(tmp_path):
    auxiliary_file = tmp_path / "sites.cst"
    auxiliary_file.write_text("2\ttrim\n")
    output_file = tmp_path / "unused.fa"

    execute(
        input_file="tests/integration/samples/simple.fa",
        input_file_format=None,
        output_file=str(output_file),
        output_file_format=FileFormat.fasta,
        sequence_type=None,
        gaps=0.9,
        gap_characters=None,
        complement=False,
        codon=False,
        ends_only=False,
        mode=TrimmingMode.cst,
        use_log=False,
        quiet=True,
        validate_only=True,
        auxiliary_file=str(auxiliary_file),
    )

    assert not output_file.exists()


def test_execute_writes_trim_plot_report(tmp_path):
    output_file = tmp_path / "trimmed.fa"
    plot_file = tmp_path / "trim-report.html"

    execute(
        input_file="tests/integration/samples/simple.fa",
        input_file_format=None,
        output_file=str(output_file),
        output_file_format=FileFormat.fasta,
        sequence_type=None,
        gaps=0.3,
        gap_characters=None,
        complement=False,
        codon=False,
        ends_only=False,
        mode=TrimmingMode.gappy,
        use_log=False,
        quiet=True,
        plot_trim_report=str(plot_file),
    )

    assert output_file.exists()
    assert "ClipKIT Trim Report" in plot_file.read_text()


def test_execute_reports_stop_codon_mode_and_counts(tmp_path):
    input_file = tmp_path / "stops.fa"
    input_file.write_text(">stop\nATGTAACCTTGA\n>control\nATGCAACCTCAA\n")
    output_file = tmp_path / "stops.out.fa"
    report_file = tmp_path / "stops.report.json"

    execute(
        input_file=str(input_file),
        input_file_format=FileFormat.fasta,
        output_file=str(output_file),
        output_file_format=FileFormat.fasta,
        sequence_type=SeqType.nt,
        gaps=0.9,
        gap_characters=None,
        complement=False,
        codon=True,
        remove_stop_codons=StopCodonMode.all,
        ends_only=False,
        mode=TrimmingMode.gappy,
        use_log=False,
        quiet=False,
        dry_run=True,
        report_json=str(report_file),
    )

    payload = json.loads(report_file.read_text())
    assert payload["stop_codon_masking"] == {
        "mode": "all",
        "terminal_masked": 1,
        "internal_masked": 1,
        "total_masked": 2,
    }


def test_validate_only_report_includes_stop_codon_configuration(tmp_path):
    input_file = tmp_path / "stops.fa"
    input_file.write_text(">stop\nATGTAA\n>control\nATGCAA\n")
    report_file = tmp_path / "validate.report.json"

    execute(
        input_file=str(input_file),
        input_file_format=FileFormat.fasta,
        output_file=str(tmp_path / "unused.fa"),
        output_file_format=FileFormat.fasta,
        sequence_type=SeqType.nt,
        gaps=0.9,
        gap_characters=None,
        complement=False,
        codon=True,
        remove_stop_codons="terminal",
        ends_only=False,
        mode=TrimmingMode.gappy,
        use_log=False,
        quiet=True,
        validate_only=True,
        report_json=str(report_file),
    )

    payload = json.loads(report_file.read_text())
    assert payload["stop_codon_masking"] == {
        "mode": "terminal",
        "terminal_masked": 0,
        "internal_masked": 0,
        "total_masked": 0,
    }
