"""Merge MUMU-curated abundances with pre-clustering Mothur annotations.

MUMU defines the retained OTUs and their sample abundances. The original
Mothur table supplies representative sequences and taxonomic annotations.
Non-retained OTUs are documented separately and must not be added back.
"""

import re
import pandas as pd

METADATA_COLUMNS = ["sequences", "taxonomy"]

def read_table(path, sep, label):
    """Read a table and require unique, non-empty sequence identifiers."""
    table = pd.read_csv(path, sep=sep, converters={0: str})
    table = table.set_index(table.columns[0])
    if table.index.hasnans or not table.index.is_unique or any(
        not str(seqid).strip() for seqid in table.index
    ):
        raise ValueError(f"Missing or duplicate sequence IDs in {label} table.")
    return table

def main():
    """Validate inputs, align annotations and write four result tables."""
    # MUMU writes a tab-separated table despite the CSV filename extension.
    mumu = read_table(snakemake.input[0], "\t", "MUMU")
    mothur = read_table(snakemake.input[1], ",", "Mothur")

    missing = set(METADATA_COLUMNS) - set(mothur.columns)
    if missing:
        raise ValueError(f"Missing Mothur metadata columns: {sorted(missing)}")

    # Preserve the sample order and exact OTU IDs of the direct MUMU output.
    sample_columns = list(mumu.columns)
    expected_samples = set(mothur.columns) - set(METADATA_COLUMNS)
    if not sample_columns or set(sample_columns) != expected_samples:
        raise ValueError("Sample columns differ between MUMU and Mothur tables.")

    # Mothur uses exact ID matching; do not infer IDs from abundance suffixes.
    unknown = mumu.index.difference(mothur.index)
    if len(unknown):
        raise ValueError(f"MUMU IDs not found in Mothur table: {unknown.tolist()}")

    # Never restore abundance values from the original classification table.
    abundances = mumu.apply(pd.to_numeric, errors="raise")
    if abundances.isna().any().any():
        raise ValueError("Missing abundance values in MUMU table.")
    if ((abundances < 0) | (abundances % 1 != 0)).any().any():
        raise ValueError("MUMU abundances must be non-negative integers.")

    metadata = mothur.loc[abundances.index, METADATA_COLUMNS].copy()
    if metadata["sequences"].isna().any() or metadata["sequences"].astype(str).str.strip().eq("").any():
        raise ValueError("Missing representative sequences.")

    # Preserve the original full-table column order.
    full = pd.concat([metadata[["sequences"]], abundances, metadata[["taxonomy"]]], axis=1)
    if not full.index.equals(abundances.index) or not full[sample_columns].equals(abundances):
        raise ValueError("Sequence IDs or abundances changed during MUMU merge.")

    # Retain the original taxonomy and provide a separate confidence-free column.
    # Strip numeric bootstrap/confidence values only, not arbitrary taxon text.
    metadata["taxonomy2"] = metadata["taxonomy"].map(
        lambda value: re.sub(r"\(\d+(?:\.\d+)?\)", "", value)
        if isinstance(value, str) else value
    )

    # Document original OTUs absent from the direct MUMU output.
    # This is an audit table, not a mapping of child OTUs to retained parents.
    non_retained = mothur.loc[~mothur.index.isin(abundances.index)].copy()

    # All output paths are defined centrally by the Snakemake rule.
    full.to_csv(snakemake.output[0])
    abundances.to_csv(snakemake.output[1])
    metadata.to_csv(snakemake.output[2])
    non_retained.to_csv(snakemake.output[3])

if __name__ == "__main__":
    main()
