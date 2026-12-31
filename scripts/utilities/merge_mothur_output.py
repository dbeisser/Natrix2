"""Merge Mothur taxonomy assignments with Natrix2 OTU/ASV abundances.

The abundance table defines the sequence IDs, representative sequences, sample
columns and counts. Mothur supplies taxonomy only. Preserve the existing
classification and output structure; never infer or select a taxonomy from
conflicting assignments.
"""

import csv
import logging
import re
from decimal import Decimal, InvalidOperation
import pandas as pd

METADATA_COLUMNS = ["seqid", "sequences", "taxonomy"]
# Mothur appends numeric confidence scores to taxon names before each semicolon.
BOOTSTRAP_PATTERN = re.compile(r"\(\d+(?:\.\d+)?\)(?=\s*(?:;|$))")
INT64_MAX = 2 ** 63 - 1

def read_table(path, delimiter, columns=None):
    """Read text fields without silently changing IDs or malformed rows."""
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle, delimiter=delimiter, strict=True)
        if columns is None:
            columns = next(reader, None)
            if not columns:
                raise ValueError(f"Missing table header: {path}")
            if len(set(columns)) != len(columns) or any(
                not column.strip() for column in columns
            ):
                raise ValueError(f"Empty or duplicate column names: {path}")

        rows = []
        for row in reader:
            if not row:
                continue
            if len(row) != len(columns):
                raise ValueError(
                    f"Invalid number of fields in {path}, line {reader.line_num}."
                )
            rows.append(row)

    return pd.DataFrame(rows, columns=columns)

def normalize_id(value):
    """Use the historical Mothur merge key, preserving the original output ID."""
    normalized = value.strip().lstrip(">").strip()
    if not normalized:
        raise ValueError("Missing or empty sequence ID.")
    return normalized

def parse_count(value):
    """Accept only finite, non-negative integer read counts; never round."""
    try:
        count = Decimal(value)
        if (
            not count.is_finite()
            or count < 0
            or count > INT64_MAX
            or count != count.to_integral_value()
        ):
            raise ValueError
        return int(count)
    except (InvalidOperation, ValueError):
        raise ValueError(f"Invalid abundance value: {value!r}") from None

def read_abundances(path):
    """Validate the representative sequences and sample abundance table."""
    counts = read_table(path, ",")
    missing = {"seqid", "sequences"} - set(counts.columns)
    if missing:
        raise ValueError(f"Missing abundance table columns: {sorted(missing)}")
    if set(counts.columns) & {"taxonomy", "taxonomy2", "merge_id"}:
        raise ValueError("Unexpected metadata or reserved columns in abundance table.")

    samples = [column for column in counts.columns if column not in ("seqid", "sequences")]
    if not samples:
        raise ValueError("No sample columns in abundance table.")
    if counts["sequences"].str.strip().eq("").any():
        raise ValueError("Missing representative sequences.")

    keys = counts["seqid"].map(normalize_id)
    if keys.duplicated().any():
        duplicates = keys[keys.duplicated(keep=False)].unique()
        raise ValueError(f"Duplicate abundance IDs after normalization: {duplicates[:10].tolist()}")

    for sample in samples:
        try:
            counts[sample] = counts[sample].map(parse_count).astype("int64")
        except ValueError as error:
            raise ValueError(f"Invalid abundances in sample {sample!r}: {error}") from error

    return counts, keys, samples

def read_taxonomy(path):
    """Collapse identical assignments, but reject ambiguous taxonomic mappings."""
    taxonomy = read_table(path, "\t", ["seqid", "taxonomy"])
    taxonomy["merge_id"] = taxonomy["seqid"].map(normalize_id)
    # Empty assignments remain unclassified; do not reinterpret taxon names.
    taxonomy["taxonomy"] = taxonomy["taxonomy"].map(
        lambda value: value if value.strip() else None
    )
    conflicts = taxonomy.groupby("merge_id")["taxonomy"].nunique(dropna=False)
    conflicts = conflicts[conflicts > 1]
    if not conflicts.empty:
        raise ValueError(
            f"Conflicting Mothur taxonomy assignments: {conflicts.index[:10].tolist()}"
        )

    unique = taxonomy.drop_duplicates(subset="merge_id", keep="first")
    logging.info("Identical duplicate taxonomy rows removed: %d", len(taxonomy) - len(unique))
    return unique.set_index("merge_id")["taxonomy"]

def clean_taxonomy(value):
    """Remove only numeric rank-ending confidence scores, not taxon name text."""
    if isinstance(value, str):
        return BOOTSTRAP_PATTERN.sub("", value)
    return value

def main():
    """Validate, align annotations, and write the three existing output tables."""
    counts, keys, samples = read_abundances(snakemake.input[1])
    taxonomy = read_taxonomy(snakemake.input[0])

    # Taxonomy records must refer to the current abundance table.
    unknown = taxonomy.index.difference(pd.Index(keys))
    if len(unknown):
        raise ValueError(f"Mothur IDs absent from abundance table: {unknown[:10].tolist()}")

    # A left alignment retains all original OTUs/ASVs, including unclassified
    # entries, while preserving the original IDs and their exact row order.
    result = counts.copy()
    result["taxonomy"] = keys.map(taxonomy)
    if not result[counts.columns].equals(counts):
        raise ValueError("Sequence IDs, sequences or abundances changed during merging.")

    # Keep the original output structure and the sample order unchanged.
    otu_table = result[["seqid"] + samples].copy()
    metadata = result[METADATA_COLUMNS].copy()
    metadata["taxonomy2"] = metadata["taxonomy"].map(clean_taxonomy)

    assigned = result["taxonomy"].notna()
    logging.info("OTUs/ASVs: %d", len(result))
    logging.info("Taxonomy present: %d; missing: %d", int(assigned.sum()), int((~assigned).sum()))
    logging.info("Missing taxonomy IDs (first 100): %s", result.loc[~assigned, "seqid"].head(100).tolist())
    logging.info("Sample totals: %s", {sample: sum(map(int, counts[sample])) for sample in samples})

    result.to_csv(snakemake.output[0], index=False)
    otu_table.to_csv(snakemake.output[1], index=False)
    metadata.to_csv(snakemake.output[2], index=False)

if __name__ == "__main__":
    logging.basicConfig(
        filename=str(snakemake.log[0]),
        level=logging.INFO,
        format="%(levelname)s: %(message)s",
    )
    try:
        main()
    except Exception:
        logging.exception("Mothur output merging failed.")
        raise
