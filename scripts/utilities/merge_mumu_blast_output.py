"""Merge MUMU-curated abundances with pre-clustering BLAST annotations.

MUMU defines the retained OTUs and their abundances. The BLAST table
provides representative sequences and annotation metadata only.
The fourth output documents original OTUs not retained by MUMU;
it is not an additional abundance table for downstream analysis.
"""

import re
import pandas as pd

BLAST_COLUMNS = [
    "sequences", "qlen", "length", "pident", "mismatch",
    "qstart", "qend", "sstart", "send", "gaps", "evalue",
]
METADATA_COLUMNS = BLAST_COLUMNS + ["taxonomy"]

def make_merge_key(seqid):
    """Preserve the existing Natrix2 prefix-based matching convention.

    For example, N181_20222 and N181_20694 both map to N181_.
    Duplicate keys are rejected before matching to prevent ambiguity.
    """
    match = re.match(r"(.+?_)", seqid)
    return match.group(1) if match else seqid

def index_by_merge_key(table, label):
    """Return a copy indexed by unique representative OTU keys."""
    result = table.copy()
    result.index = result.index.map(make_merge_key)
    duplicates = result.index[result.index.duplicated(keep=False)].unique()
    if len(duplicates):
        raise ValueError(f"Duplicate merge keys in {label}: {duplicates.tolist()}")
    return result

def main():
    """Validate inputs, align annotations, and write the four result tables."""
    # The direct MUMU output is tab-separated despite its .csv extension.
    mumu = pd.read_csv(snakemake.input[0], sep="\t", index_col=0)
    blast = pd.read_csv(snakemake.input[1], index_col=0)

    for label, table in [("MUMU", mumu), ("BLAST", blast)]:
        if table.index.hasnans or not table.index.is_unique:
            raise ValueError(f"Missing or duplicate sequence IDs in {label} table.")
        table.index = table.index.map(str)

    missing_metadata = set(METADATA_COLUMNS) - set(blast.columns)
    if missing_metadata:
        raise ValueError(f"Missing BLAST metadata columns: {sorted(missing_metadata)}")

    # Preserve the sample order of the original BLAST result table.
    sample_columns = [c for c in blast.columns if c not in METADATA_COLUMNS]
    if not sample_columns or set(sample_columns) != set(mumu.columns):
        raise ValueError("Sample columns differ between MUMU and BLAST tables.")

    # Preserve the previous handling of empty, unmatched MUMU rows.
    empty_unmatched = mumu.isna().all(axis=1) & ~mumu.index.isin(blast.index)
    mumu_clean = mumu.loc[~empty_unmatched].copy()

    # Match representative OTUs independently of their abundance suffix.
    mumu_by_key = index_by_merge_key(mumu_clean, "MUMU")
    blast_by_key = index_by_merge_key(blast, "BLAST")
    missing_keys = mumu_by_key.index.difference(blast_by_key.index)
    if len(missing_keys):
        raise ValueError(f"MUMU IDs not found in BLAST table: {missing_keys.tolist()}")

    # Keep only retained OTUs; never restore pre-clustering abundances.
    keys = sorted(mumu_by_key.index)
    abundances = mumu_by_key.loc[keys, sample_columns].copy()
    abundances = abundances.apply(pd.to_numeric, errors="raise")
    if abundances.isna().any().any():
        raise ValueError("Missing abundance values in MUMU table.")
    if ((abundances < 0) | (abundances % 1 != 0)).any().any():
        raise ValueError("MUMU abundances must be non-negative integers.")

    # Ensure that alignment preserves the total abundance of every sample.
    expected = mumu[sample_columns].sum()
    if not abundances.sum().eq(expected).all():
        raise ValueError("Abundances changed during MUMU merge.")

    metadata = blast_by_key.loc[keys, METADATA_COLUMNS].copy()

    # Preserve the existing output ID convention: key + final abundance.
    sizes = abundances.sum(axis=1).astype(int)
    new_ids = pd.Index([f"{key}{size}" for key, size in sizes.items()], name="seqid")
    if not new_ids.is_unique:
        raise ValueError("Duplicate reconstructed OTU IDs.")
    abundances.index = new_ids
    metadata.index = new_ids

    # Document non-retained representatives using the same matching keys.
    # A changed abundance suffix alone does not mean an OTU was removed.
    # Keep original sequences, annotations and counts for audit purposes.
    non_retained = blast.loc[~blast.index.map(make_merge_key).isin(keys)].copy()

    # Preserve the column order expected by the existing downstream workflow.
    full_table = pd.concat(
        [metadata[BLAST_COLUMNS], abundances, metadata[["taxonomy"]]], axis=1
    )

    # Use Snakemake output paths rather than hard-coded filenames.
    full_table.to_csv(snakemake.output[0], index_label="seqid")
    abundances.to_csv(snakemake.output[1], index_label="seqid")
    metadata.to_csv(snakemake.output[2], index_label="seqid")
    non_retained.to_csv(snakemake.output[3], index_label="seqid")

if __name__ == "__main__":
    main()
