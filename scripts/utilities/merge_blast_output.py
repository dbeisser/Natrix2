"""Merge BLAST annotations with Natrix2 OTU/ASV abundance tables.

Preserve the historical hit-selection policy: only the former Nanopore/VSEARCH
branch ranks multiple hits. Other branches expect a unique annotation per ID.
Do not change upstream classification, including NCBI Mscore.
"""

import logging
import pandas as pd

METADATA = [
    "sequences", "qlen", "length", "pident", "mismatch",
    "qstart", "qend", "sstart", "send", "gaps", "evalue", "taxonomy",
]
RANKING = ["evalue", "pident", "length"]

def normalize_id(value):
    """Preserve the legacy normalization of plain and semicolon-based IDs."""
    if pd.isna(value):
        raise ValueError("Missing sequence ID.")
    value = str(value).strip().lstrip(">")
    if not value.strip():
        raise ValueError("Empty sequence ID.")
    if ";" in value:
        fields = value.replace("size=", "").split(";")
        if not fields[0] or not fields[1]:
            raise ValueError("Invalid sequence ID: {}".format(value))
        return "N{}_{}".format(fields[0], fields[1])
    return value

def read_table(path, sep):
    """Read identifiers as strings and apply the shared normalization."""
    table = pd.read_csv(path, sep=sep, dtype={"seqid": str})
    if "seqid" not in table.columns:
        raise ValueError("Missing seqid column: {}".format(path))
    table["seqid"] = table["seqid"].map(normalize_id)
    return table.set_index("seqid")

def select_hits(blast, select_best_hit):
    """Apply the historical VSEARCH ranking when selected by the workflow configuration."""
    if not select_best_hit:
        # Never silently introduce a new classification policy.
        if blast.index.has_duplicates:
            ids = blast.index[blast.index.duplicated(keep=False)].unique()
            raise ValueError("Multiple BLAST rows in standard workflow: {}".format(ids[:10].tolist()))
        return blast
    missing = set(RANKING) - set(blast.columns)
    if missing:
        raise ValueError("Missing ranking columns: {}".format(sorted(missing)))
    blast = blast.copy()
    for column in RANKING:
        blast[column] = pd.to_numeric(blast[column], errors="raise")
    # Use the same sorting and first-hit selection as the old VSEARCH script.
    ranked = blast.sort_values(RANKING, ascending=[True, False, False])
    # Report taxonomic ambiguity without changing the historical tie selection.
    if "taxonomy" in ranked.columns:
        for seqid, hits in ranked.loc[ranked.index.duplicated(keep=False)].groupby(level=0):
            first = hits.iloc[0]
            equal_scores = hits[RANKING].eq(first[RANKING])
            missing_scores = hits[RANKING].isna() & first[RANKING].isna()
            tied = hits.loc[(equal_scores | missing_scores).all(axis=1)]
            if tied["taxonomy"].nunique(dropna=False) > 1:
                logging.warning("Equally ranked hits with conflicting taxonomy: %s; retaining historical first hit", seqid)
    return ranked.loc[~ranked.index.duplicated(keep="first")]

def validate_inputs(counts, blast):
    """Validate identifiers, metadata and sample counts before merging."""
    if counts.index.has_duplicates:
        raise ValueError("Duplicate abundance table IDs after normalization.")
    if (
        "sequences" not in counts
        or counts["sequences"].isna().any()
        or counts["sequences"].astype(str).str.strip().eq("").any()
    ):
        raise ValueError("Missing representative sequences.")
    samples = [c for c in counts.columns if c != "sequences"]
    if not samples or set(samples) & set(METADATA):
        raise ValueError("Missing sample columns or metadata in abundance table.")
    # Reject unexpected columns rather than accidentally treating them as samples.
    unexpected = set(blast.columns) - set(METADATA[1:])
    if unexpected:
        raise ValueError("Unexpected BLAST columns: {}".format(sorted(unexpected)))
    missing = set(METADATA[1:]) - set(blast.columns)
    if missing:
        raise ValueError("Missing BLAST metadata: {}".format(sorted(missing)))
    values = counts[samples].apply(pd.to_numeric, errors="raise")
    if values.isna().any().any() or ((values < 0) | (values % 1 != 0)).any().any():
        raise ValueError("Sample abundances must be non-negative integers.")
    counts[samples] = values
    unknown = blast.index.difference(counts.index)
    if len(unknown):
        raise ValueError("BLAST IDs absent from abundance table: {}".format(unknown[:10].tolist()))
    return samples

def merge_annotations(counts, blast, best):
    """Merge annotations without changing sequences or sample abundances."""
    blast = select_hits(blast, best)
    # The abundance table defines the sequence units; annotations cannot add rows.
    result = counts.join(blast, how="left")
    if (
        not result.index.equals(counts.index)
        or not result[counts.columns].equals(counts)
    ):
        raise ValueError("Sequence IDs, sequences or abundances changed during merge.")

    # Restore the historical lexicographic OTU order before FASTA export.
    # Keep the validated left join; only the row order is changed.
    return result.sort_index()

def write_outputs(result, samples):
    """Write the four existing result tables and assignment statistics."""
    # Preserve the old filtering criterion: taxonomy must not be missing.
    assigned = result["taxonomy"].notna()
    logging.info("Annotated: %s; unassigned: %s", int(assigned.sum()), int((~assigned).sum()))
    logging.info("Unassigned IDs (first 100): %s", result.index[~assigned][:100].tolist())
    logging.info("Sample totals: %s", result[samples].sum().to_dict())
    columns = METADATA + samples
    result[columns].to_csv(snakemake.output["complete"], index_label="seqid")
    result.loc[assigned, columns].to_csv(snakemake.output["filtered"], index_label="seqid")
    result[samples].to_csv(snakemake.output["otus"], index_label="seqid")
    result[METADATA].to_csv(snakemake.output["metadata"], index_label="seqid")

def main():
    """Read inputs, validate, merge and export BLAST results."""
    logging.basicConfig(filename=str(snakemake.log[0]), level=logging.INFO)
    # Preserve the exact condition previously used in blast.smk.
    # Read the workflow configuration directly; no additional rule parameter is needed.
    config = snakemake.config
    best = config["clustering"] == "vsearch" and bool(config["dataset"]["nanopore"])
    logging.info("Historical best-hit selection enabled: %s", best)
    counts = read_table(snakemake.input["merged"], ",")
    blast = read_table(snakemake.input["blast_result"], "\t")

    samples = validate_inputs(counts, blast)
    result = merge_annotations(counts, blast, best)
    write_outputs(result, samples)

if __name__ == "__main__":
    main()
