"""MAF/VCF parsing for ec-molsubtype."""

from __future__ import annotations

import json
from pathlib import Path

import polars as pl

from .models import SampleInput, SampleMetadata, Variant

# Minimum required MAF columns
REQUIRED_MAF_COLUMNS = {
    "Hugo_Symbol",
    "Variant_Classification",
    "HGVSp_Short",
}

OPTIONAL_MAF_COLUMNS = {
    "Chromosome",
    "Start_Position",
    "End_Position",
    "Reference_Allele",
    "Tumor_Seq_Allele2",
    "t_alt_count",
    "t_ref_count",
    "ClinVar_Classification",
    "SIFT",
    "PolyPhen",
    "Tumor_Sample_Barcode",
}


def parse_maf_content(content: str) -> pl.DataFrame:
    """Parse MAF content from a string into a polars DataFrame.

    Strips comment lines starting with '#' and validates required columns.
    Usable for both file-based and in-memory (web upload) MAF parsing.
    """
    lines = [line for line in content.splitlines(keepends=True) if not line.startswith("#")]
    if not lines:
        raise ValueError("Empty MAF content (no non-comment lines)")

    cleaned = "".join(lines)
    df = pl.read_csv(cleaned.encode(), separator="\t", infer_schema_length=0)

    missing = REQUIRED_MAF_COLUMNS - set(df.columns)
    if missing:
        raise ValueError(f"MAF content missing required columns: {missing}")

    # Guard against an unannotated MAF: if there are variants but none carry a
    # real gene symbol, the file lost its functional annotation (e.g. a broken
    # VCF->MAF export). Without this guard the classifier silently returns NSMP.
    placeholders = {"", "-", "."}
    if df.height > 0:
        annotated = df.filter(~pl.col("Hugo_Symbol").str.strip_chars().is_in(placeholders))
        if annotated.height == 0:
            raise ValueError(
                f"MAF appears unannotated: all {df.height} variants have no gene "
                "symbol (Hugo_Symbol is '-'/empty). The functional annotation was "
                "lost, likely during VCF->MAF conversion. Re-annotate from the VCF "
                "(e.g. with vcf2maf-py) before classifying."
            )

    return df


def parse_maf(path: str | Path) -> pl.DataFrame:
    """Parse a MAF file into a polars DataFrame.

    Handles comment lines starting with '#'.
    """
    path = Path(path)
    content = path.read_text()
    return parse_maf_content(content)


def maf_row_to_variant(row: dict) -> Variant:
    """Convert a MAF row (as dict) to a Variant model."""
    return Variant(
        hugo_symbol=row.get("Hugo_Symbol") or "",
        chromosome=row.get("Chromosome") or "",
        start_position=int(row.get("Start_Position") or 0),
        end_position=int(row.get("End_Position") or 0),
        reference_allele=row.get("Reference_Allele") or "",
        tumor_seq_allele2=row.get("Tumor_Seq_Allele2") or "",
        variant_classification=row.get("Variant_Classification") or "",
        hgvsp_short=row.get("HGVSp_Short") or "",
        t_alt_count=int(row.get("t_alt_count") or 0),
        t_ref_count=int(row.get("t_ref_count") or 0),
        clinvar_classification=row.get("ClinVar_Classification") or "",
        sift=row.get("SIFT") or "",
        polyphen=row.get("PolyPhen") or "",
    )


def load_maf_variants(path: str | Path) -> list[Variant]:
    """Load all variants from a MAF file."""
    df = parse_maf(path)
    return [maf_row_to_variant(row) for row in df.iter_rows(named=True)]


def load_maf_variants_from_content(content: str) -> list[Variant]:
    """Load variants from MAF content string (for web upload)."""
    df = parse_maf_content(content)
    return [maf_row_to_variant(row) for row in df.iter_rows(named=True)]


def load_sample_metadata(path: str | Path) -> SampleMetadata:
    """Load sample metadata from a JSON sidecar file."""
    path = Path(path)
    with open(path) as f:
        data = json.load(f)

    return SampleMetadata(**data)


def load_sample_metadata_tsv(path: str | Path) -> list[SampleMetadata]:
    """Load sample metadata from a TSV file (for batch processing)."""
    df = pl.read_csv(str(path), separator="\t", infer_schema_length=0)
    results = []

    for row in df.iter_rows(named=True):
        meta = SampleMetadata(
            sample_id=row.get("sample_id", ""),
            tmb=float(row["tmb"]) if row.get("tmb") else None,
            panel_size_mb=float(row["panel_size_mb"]) if row.get("panel_size_mb") else None,
            msi_pct=float(row["msi_pct"]) if row.get("msi_pct") else None,
            msi_status=row.get("msi_status") or None,
            fraction_genome_altered=(
                float(row["fraction_genome_altered"])
                if row.get("fraction_genome_altered")
                else None
            ),
            signature_weights=(
                json.loads(row["signature_weights"])
                if row.get("signature_weights")
                else None
            ),
        )
        results.append(meta)

    return results


def load_sample(
    maf_path: str | Path,
    metadata_path: str | Path | None = None,
    sample_id: str | None = None,
) -> SampleInput:
    """Load a complete sample from MAF + optional metadata.

    If metadata_path is not provided, creates minimal metadata from the MAF.
    """
    variants = load_maf_variants(maf_path)

    if metadata_path:
        metadata = load_sample_metadata(metadata_path)
    else:
        # Infer sample_id from MAF if possible
        if not sample_id:
            # Try to get from first variant's Tumor_Sample_Barcode
            df = parse_maf(maf_path)
            if "Tumor_Sample_Barcode" in df.columns:
                sample_id = df["Tumor_Sample_Barcode"][0]
            else:
                sample_id = Path(maf_path).stem

        metadata = SampleMetadata(sample_id=sample_id)

    return SampleInput(metadata=metadata, variants=variants)
