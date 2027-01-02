# Count reads in FASTQ files before starting a Natrix2 workflow.
# Run this tool with the input directory and a minimum read count per file.
# SeqKit counts reads in .fastq and .fastq.gz files in the given directory.
# Files below the threshold are flagged for review. Input files are never modified.

import argparse
import csv
import io
from pathlib import Path
import shutil
import subprocess
import sys


# Run SeqKit for one file and read the reported sequence count.
def count_reads(file_path):
    # The named TSV column is independent of the human-readable table layout.
    result = subprocess.run(
        ["seqkit", "stats", "--tabular", str(file_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    row = next(csv.DictReader(io.StringIO(result.stdout), delimiter="\t"), {})
    try:
        return int(row["num_seqs"])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError("SeqKit did not report a valid read count.") from error


# Report counts for the directory and return a nonzero status if a file fails.
def check_folder(folder, threshold):
    files = sorted(
        path for path in folder.iterdir()
        if path.name.endswith((".fastq", ".fastq.gz"))
        and not path.name.startswith(".")
        and path.is_file()
    )
    if not files:
        print(f"ERROR: No FASTQ files found in {folder}.", file=sys.stderr)
        return 1

    below_threshold = []
    failed = False
    for path in files:
        try:
            count = count_reads(path)
        except subprocess.CalledProcessError as error:
            message = error.stderr.strip() or str(error)
            print(f"ERROR: Could not count {path.name}: {message}", file=sys.stderr)
            failed = True
            continue
        except (OSError, ValueError) as error:
            print(f"ERROR: Could not count {path.name}: {error}", file=sys.stderr)
            failed = True
            continue

        print(f"{path.name}: {count} sequences")
        if count < threshold:
            below_threshold.append((path.name, count))

    # Low counts call for review. A failed count is a separate error.
    if below_threshold:
        print(f"\nWARNING: Review files with fewer than {threshold} reads:")
        for name, count in below_threshold:
            print(f"  {name}: {count} sequences")
    elif not failed:
        print(f"\nAll files meet the threshold of {threshold} reads.")

    return int(failed)


# Validate command-line arguments and check that SeqKit is available.
def main():
    parser = argparse.ArgumentParser(
        description="Count reads in FASTQ files with SeqKit and flag files below a threshold."
    )
    parser.add_argument("folder_path", type=Path, help="directory containing FASTQ files")
    parser.add_argument("threshold", type=int, help="minimum reads per file")
    args = parser.parse_args()
    if args.threshold < 0:
        parser.error("threshold must be zero or greater")
    if not args.folder_path.is_dir():
        parser.error(f"not a directory: {args.folder_path}")
    if shutil.which("seqkit") is None:
        parser.error("SeqKit was not found. Activate the Natrix2 Conda environment.")

    try:
        return check_folder(args.folder_path.absolute(), args.threshold)
    except OSError as error:
        print(f"ERROR: Could not read {args.folder_path}: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
