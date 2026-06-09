"""Tests for the Typer CLI."""

from typer.testing import CliRunner

from ec_molsubtype.cli import app

runner = CliRunner()


def test_classify_unannotated_maf_clean_error(tmp_path):
    """An unannotated MAF should produce a clean one-line error and exit 1,
    not an uncaught ValueError traceback."""
    content = (
        "Hugo_Symbol\tVariant_Classification\tHGVSp_Short\n"
        "-\tIGR\t\n"
        "-\tIGR\t\n"
    )
    p = tmp_path / "unannotated.maf"
    p.write_text(content)

    result = runner.invoke(app, ["classify", str(p)])

    assert result.exit_code == 1
    assert "unannotated" in result.output.lower()
    # Handled cleanly via typer.Exit, not propagated as a ValueError.
    assert not isinstance(result.exception, ValueError)
