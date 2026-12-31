"""Export representative OTU sequences from a Natrix2 full table to FASTA.

Both Mothur and BLAST provide a CSV table containing the sequence identifiers
and representative nucleotide sequences. VSEARCH uses the resulting FASTA
for the pairwise comparisons required by MUMU.

Preserve each identifier, sequence and input row order exactly. This script
does not filter, sort, cluster, deduplicate or modify biological sequences.
"""

import csv
import logging

def generate_fasta(input_path, output_path):
    """Write one FASTA record per input row and validate required fields."""
    seen_ids = set()

    with open(input_path, "r", encoding="utf-8-sig", newline="") as source:
        reader = csv.reader(source, strict=True)
        header = next(reader, None)

        # Select columns by name rather than relying on their positions.
        if not header:
            raise ValueError(f"Missing CSV header: {input_path}")
        if len(set(header)) != len(header):
            raise ValueError(f"Duplicate CSV column names: {input_path}")
        missing = {"seqid", "sequences"} - set(header)
        if missing:
            raise ValueError(f"Missing required columns: {sorted(missing)}")

        id_column = header.index("seqid")
        sequence_column = header.index("sequences")

        with open(output_path, "w", encoding="utf-8", newline="\n") as fasta:
            for row in reader:
                line = reader.line_num
                if len(row) != len(header):
                    raise ValueError(f"Invalid number of CSV fields at line {line}.")

                seqid = row[id_column]
                sequence = row[sequence_column]

                # VSEARCH uses sequence labels for matching against OTU IDs.
                # Reject whitespace rather than silently truncating identifiers.
                if not seqid or any(char.isspace() for char in seqid):
                    raise ValueError(f"Missing or whitespace-containing sequence ID at line {line}.")
                if seqid in seen_ids:
                    raise ValueError(f"Duplicate sequence ID at line {line}: {seqid}")

                # Preserve the sequence as supplied; reject malformed FASTA
                # records without changing case or removing nucleotide symbols.
                if not sequence or any(char.isspace() for char in sequence) or ">" in sequence:
                    raise ValueError(f"Missing or malformed representative sequence for {seqid}.")

                # Add the FASTA delimiter without altering the original ID.
                # Do not strip size suffixes, reorder rows, or collapse records.
                fasta.write(f">{seqid}\n{sequence}\n")
                seen_ids.add(seqid)

            if not seen_ids:
                raise ValueError("The input table contains no representative sequences.")

    return len(seen_ids)

def main():
    """Export the FASTA specified by Snakemake and report the record count."""
    input_path = snakemake.input[0]
    output_path = snakemake.output[0]
    logging.info("Input table: %s", input_path)
    logging.info("Output FASTA: %s", output_path)
    record_count = generate_fasta(input_path, output_path)
    logging.info("FASTA records written: %d", record_count)

if __name__ == "__main__":
    logging.basicConfig(
        filename=str(snakemake.log[0]),
        level=logging.INFO,
        format="%(levelname)s: %(message)s",
    )
    try:
        main()
    except Exception:
        logging.exception("FASTA generation failed.")
        raise
