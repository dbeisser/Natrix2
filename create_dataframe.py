"""
Natrix2; Sample table generation

Creates the sample table (units.tsv) for the Natrix2 amplicon workflow.
The table links each sample to its sequencing unit and FASTQ file(s) and is
used by Snakemake to resolve wildcards and locate the input data.

Before the table is written, the script checks the configuration for
incompatible option combinations, stops if uncompressed FASTQ files are
present, verifies the FASTQ naming convention and confirms that the sample
names derived from the FASTQ files match the 'Probe' column of the primer
table.

Usage:
python create_dataframe.py <config.yaml>
"""

# Standard library
import os
import pathlib
import re
import shutil
import sys
from datetime import datetime
from glob import glob

# Third-party
import numpy as np
import pandas as pd
import yaml

# Configuration
# Load the workflow configuration. The path to the YAML file is passed as the
# first command-line argument; the parsed content is a nested dictionary
# (e.g. config["general"]["output_dir"]) used throughout the script.

with open(sys.argv[1]) as f_:
    config = yaml.load(f_, Loader=yaml.FullLoader)

# Functions

def print_header(config_path):
    print("\nNatrix2; Pipeline for Amplicon Data")
    # Path relative to the working directory, to keep the line short.
    print(f"Config:  {os.path.relpath(config_path)}")
    # Start time of the run, formatted as YYYY-MM-DD HH:MM:SS.
    print(f"Started: {datetime.now():%Y-%m-%d %H:%M:%S}\n")

def validate_sample_names(fl):
    """
    Check FASTQ filenames against the Natrix2 naming convention.

    Expected format: <sampleID>_<unit>_R<read>.fastq.gz, where sampleID is
    the sample identifier without underscores, unit is the sequencing unit
    (A or B) and read is the read direction (1 = forward, 2 = reverse).

    Terminates the script and lists all non-conforming filenames.
    """
    # Accept only the documented format: sampleID_(A|B)_R(1|2).fastq.gz.
    # Regular expression for a valid filename:
    #   ^[^_]+      sample ID: one or more characters, no underscore
    #   _(A|B)      sequencing unit A or B
    #   _R(1|2)     read direction R1 or R2
    #   \.fastq\.gz$  gzip-compressed FASTQ extension at the end
    valid_pattern = re.compile(r'^[^_]+_(A|B)_R(1|2)\.fastq\.gz$')
    
    # Collect every filename that contains the combined unit label '_AB_'
    # or does not match the pattern above. All offending files are gathered
    # first so that they can be reported in a single error message.
    invalid_samples = [
        file for file in fl
        if '_AB_' in file or not valid_pattern.match(file)
    ]

    # Abort with a list of all invalid filenames and the expected format.
    if invalid_samples:
        error_message = (
            "\nERROR: Invalid FASTQ sample names detected.\n"
            + "\n".join(f"- {name}" for name in invalid_samples) +
            "\nRequired filename format:\n"
            "- Allowed: sample_(A|B)_R(1|2).fastq.gz\n"
            "- Not allowed: _AB_, _A_A_, _A_B_, or _R3\n"
        )
        sys.exit(error_message)

def validate_primer_samples(file_list, config):
    """
    Check that FASTQ sample names and primer-table entries match exactly.

    The sample name of each FASTQ file is its filename without the read
    suffix (_R1/_R2.fastq.gz), e.g. 'Probe1_A_R1.fastq.gz' -> 'Probe1_A'.
    These names are compared with the 'Probe' column of the primer table
    (config: general -> primertable).

    All detected problems are collected and reported together. The script
    terminates before units.tsv is written if any problem is found.
    """

    # Primer table: locate and load
    # Read the primer-table path from the config; stop with an example entry
    # if the key does not exist.
    try:
        primer_table_path = config["general"]["primertable"]
    except KeyError:
        sys.exit(
            "\nERROR: Primer-table path is missing in the config.\n"
            "Expected config entry:\n"
            "general:\n"
            "  primertable: path/to/primer_table.csv\n"
        )

    # The entry must be a non-empty string (YAML may also yield None, numbers or booleans).
    if not isinstance(primer_table_path, str) or not primer_table_path.strip():
        sys.exit(
            "\nERROR: Config entry 'general: primertable' is empty or invalid.\n"
        )

    # The file must exist before it can be read.
    if not os.path.isfile(primer_table_path):
        sys.exit(
            "\nERROR: Primer table was not found:\n"
            f"- {primer_table_path}\n"
        )

    # sep=None with the Python engine detects the delimiter automatically
    # (comma, semicolon or tab). All values are read as strings so that
    # sample names such as '001' are not converted to numbers.
    try:
        primer_df = pd.read_csv(
            primer_table_path,
            sep=None,
            engine="python",
            dtype=str
        )

    # Any read error (encoding, malformed rows, ...) 
    # is reported together with the original reason.
    except Exception as exc:
        sys.exit(
            "\nERROR: Primer table could not be read:\n"
            f"- {primer_table_path}\n"
            f"Reason: {exc}\n"
        )

    # Strip whitespace and a UTF-8 byte-order mark (common in files exported
    # from spreadsheet software) from the column names, so that 'Probe' is
    # found even if the header was written as ' Probe' or 'Probe'.
    primer_df.columns = [
        str(column).strip().lstrip("\ufeff")
        for column in primer_df.columns
    ]

    # The 'Probe' column holds the sample names; 
    # without it no comparison is possible.
    if "Probe" not in primer_df.columns:
        sys.exit(
            "\nERROR: Primer table must contain a column named 'Probe'.\n"
            f"Primer table: {primer_table_path}\n"
            f"Available columns: {', '.join(primer_df.columns)}\n"
        )

# FASTQ files: derive sample names

    # file_to_sample maps each FASTQ filename to its sample name,
    # e.g. 'Probe1_A_R1.fastq.gz' -> 'Probe1_A'.
    file_to_sample = {}
    invalid_input_files = []

    for filename in file_list:
        # Use only the filename, independent of the directory.
        basename = os.path.basename(filename)
        # Everything before '_R1.fastq.gz' / '_R2.fastq.gz' 
        # is captured as the named group 'sample'.
        match = re.fullmatch(r"(?P<sample>.+)_R[12]\.fastq\.gz", basename)

        if match is None:
            # No read suffix found: the sample name cannot be derived.
            invalid_input_files.append(basename)
        else:
            file_to_sample[basename] = match.group("sample")

    # Stop if any filename lacks the expected read suffix.
    if invalid_input_files:
        sys.exit(
            "\nERROR: Sample names could not be extracted from these files:\n- "
            + "\n- ".join(sorted(invalid_input_files))
            + "\nExpected filename ending: _R1.fastq.gz or _R2.fastq.gz\n"
        )

    # The list keeps duplicates (needed for the duplicate check);
    # the set is used for the comparison with the primer table.
    input_sample_list = list(file_to_sample.values())
    input_samples = set(input_sample_list)

# Primer table: normalise and check 'Probe' entries

    # Replace missing values with empty strings, convert everything to text
    # and remove leading/trailing whitespace, so that e.g. 'Probe1_A ' and
    # 'Probe1_A' are treated as the same sample.
    primer_series = (
        primer_df["Probe"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    # Find rows with an empty 'Probe' entry. Reported row numbers refer to
    # the file: +1 for the header line, +1 for 1-based counting.
    empty_rows = primer_series[primer_series == ""].index.tolist()
    if empty_rows:
        sys.exit(
            "\nERROR: Empty entries were found in primer-table column 'Probe'.\n"
            "Affected CSV row(s): "
            + ", ".join(str(row_index + 2) for row_index in empty_rows)
            + "\n"
        )

    # As for the FASTQ files: list for duplicates, set for the comparison.
    primer_sample_list = primer_series.tolist()
    primer_samples = set(primer_sample_list)

    # 'Probe' entries name samples, not read files; a read suffix
    # (_R1/_R2, optionally with .fastq or .fastq.gz) is therefore rejected.
    invalid_primer_names = sorted(
        name for name in primer_samples
        if re.search(r"_R[12](?:\.fastq(?:\.gz)?)?$", name)
    )
    
    if invalid_primer_names:
        sys.exit(
            "\nERROR: Primer-table names must not contain _R1 or _R2.\n"
            "Correct example: Probe1_A\n"
            "Incorrect example: Probe1_A_R1\n"
            "Invalid primer-table entries:\n- "
            + "\n- ".join(invalid_primer_names)
            + "\n"
        )

# Consistency checks

    # Sample names that occur more than once among the FASTQ files.
    duplicate_input_samples = sorted({
        sample for sample in input_sample_list
        if input_sample_list.count(sample) > 1
    })

    # For paired-end data, R1 and R2 of a sample share the same sample name
    # by design, so duplicates are expected and not reported.
    if config["merge"]["paired_End"]:
        duplicate_input_samples = []

    # Each sample must appear exactly once in the primer table.
    duplicate_primer_samples = sorted({
        sample for sample in primer_sample_list
        if primer_sample_list.count(sample) > 1
    })

    # Set differences in both directions: samples with FASTQ files but no
    # primer-table entry, and primer-table entries without FASTQ files.
    missing_in_primer = sorted(input_samples - primer_samples)
    missing_in_input = sorted(primer_samples - input_samples)

    # Each detected problem is added as a text block to this list; all blocks
    # are printed together at the end.
    errors = []

    if duplicate_input_samples:
        errors.append(
            "Duplicate normalized sample names in input files:\n- "
            + "\n- ".join(duplicate_input_samples)
        )

    if duplicate_primer_samples:
        errors.append(
            "Duplicate sample names in primer table:\n- "
            + "\n- ".join(duplicate_primer_samples)
        )

    if missing_in_primer:
        # Also list the affected FASTQ files, so the user can locate them.
        affected_files = sorted(
            filename
            for filename, sample in file_to_sample.items()
            if sample in missing_in_primer
        )
        errors.append(
            "Input samples missing from primer table:\n- "
            + "\n- ".join(missing_in_primer)
            + "\nAffected input files:\n- "
            + "\n- ".join(affected_files)
        )

    if missing_in_input:
        errors.append(
            "Primer-table samples without matching input files:\n- "
            + "\n- ".join(missing_in_input)
        )

# Result

    # Any problem: print the full report and stop before units.tsv is written.
    if errors:
        sys.exit(
            "\nERROR: Sample-name validation failed.\n\n"
            + "\n\n".join(errors)
            + f"\n\nUnique input samples {len(input_samples)}"
            + f"\nPrimer-table samples {len(primer_samples)}"
            + "\n\nunits.tsv file was NOT created.\n"
        )

    # No problem: print a short summary of the validated sample counts.
    print(
        "Sample names validated:\n"
        f"Detected FASTQ files {len(file_list)}\n"
        f"Unique input samples {len(input_samples)}\n"
        f"Primer-table samples {len(primer_samples)}\n"
        "All sample names match the primer table.\n"
    )

def create_dataframe(fl, fpl, config, slice):
    """
    Build the sample table used by Snakemake.
    Parameters:
    fl : list of str; Sorted FASTQ filenames (basenames).
    fpl : list of str; FASTQ paths, in the same order as fl.
    config : dict; Workflow configuration.
    slice : int or None; End index applied to each path (-3 removes '.gz'; None keeps it).

    Returns:
    pandas.DataFrame:
    Columns 'sample', 'unit', 'fq1' and, except for Nanopore data, 'fq2'.

    For Illumina paired-end data, the table contains one row per sample with
    the forward read (R1) in fq1 and the reverse read (R2) in fq2. For
    Nanopore data, it contains one row per file and no fq2 column. For
    single-end data, it contains one row per file with fq2 set to NaN.
    """

    # Check all filenames first; raises an error if any 
    # file does not follow the naming convention.
    validate_sample_names(fl)
    # Paired-end, not yet assembled: one row per R1/R2 pair.
    if config['merge']['paired_End'] and not config['general']['already_assembled']:
        # Empty table with one row per sample (= half the number of files).
        df = pd.DataFrame(columns=['sample', 'unit', 'fq1', 'fq2'],
            index =range(int(len(fl)/2)), dtype=str)
        # i: row index in the table, j: index in the file list.
        i, j = (0, 0)

        # fl is sorted, so R1 and R2 of a sample are adjacent (j, j+1).
        while i < len(fl)/2:
            # Filename fields: <sample>_<unit>_<read>.fastq.gz
            # The second-to-last field holds the sequencing unit (A or B).
            unit = fl[j].split('_')[-2]
            if unit in ['A', 'B']:
                # Unit present: sample name = all fields before unit and read.
                df.loc[i, 'unit'] = unit
                df.loc[i, 'sample'] = '_'.join(fl[j].split('_')[:-2])
            else:
                # No unit: sample name = all fields before the read field.
                df.loc[i, 'unit'] = ''
                df.loc[i, 'sample'] = '_'.join(fl[j].split('_')[:-1])
            # Forward read (R1) and reverse read (R2) of the same sample;
            # 'slice' shortens the path (e.g. removes '.gz').
            df.loc[i, 'fq1'] = fpl[j][:slice]
            df.loc[i, 'fq2'] = fpl[j+1][:slice]
            # Advance two files (one R1/R2 pair) and one table row.
            j += 2
            i += 1

    # Nanopore: single reads, one row per file.
    elif config['dataset']['nanopore']:
        # Empty table with one row per file; no fq2 column.
        df = pd.DataFrame(columns=['sample', 'unit', 'fq1'],
                          index=range(int(len(fl))), dtype=str)
        i = 0
        while i < len(fl):
            # Second-to-last field = sequencing unit (A or B).
            unit = fl[i].split('_')[-2]
            # Sample name = all fields before unit and read.
            df.loc[i, 'sample'] = '_'.join(fl[i].split('_')[:-2])
            # Full path to the file (slice is None, nothing is removed).
            df.loc[i, 'fq1'] = fpl[i][:slice]
            df.loc[i, 'unit'] = unit
            i += 1

    # Single-end (or already assembled): one row per file, no reverse read.
    else:
        # Empty table with one row per file.
        df = pd.DataFrame(columns=['sample', 'unit', 'fq1', 'fq2'],
            index = range(int(len(fl))), dtype=str)

        i = 0
        while i < len(fl):
            # Filename fields: <sample>_<unit>_<read>.fastq.gz
            # The second-to-last field holds the sequencing unit (A or B).
            unit = fl[i].split('_')[-2]
            if unit in ['A', 'B']:
                # Unit present: sample name = all fields before unit and read.
                df.loc[i, 'unit'] = unit
                df.loc[i, 'sample'] = '_'.join(fl[i].split('_')[:-2])
            else:
                # No unit: sample name = all fields before the read field.
                df.loc[i, 'unit'] = ''
                df.loc[i, 'sample'] = '_'.join(fl[i].split('_')[:-1])
            # Single file per row; no reverse read, so fq2 stays empty (NaN).
            df.loc[i, 'fq1'] = fpl[i][:slice]
            df.loc[i, 'fq2'] = np.nan
            i += 1
    return df

# Main

if __name__ == '__main__':
    print_header(sys.argv[1])

# Configuration checks

    # Dashes in the output directory name are not supported by the workflow.
    if "-" in config["general"]["output_dir"]:
        sys.exit(
            "\nERROR: The output directory name contains a dash.\n"
            "Rename the output directory and use a name without dashes.\n"
        )

    # Search the input directory for uncompressed '.fastq' files; the
    # workflow expects gzip-compressed input ('.fastq.gz').
    uncompressed_files = glob(config['general']['filename'].rstrip("/") + '/*.fastq')
    if uncompressed_files:
        sys.exit(
            "\nERROR: Uncompressed FASTQ files were found.\n"
            + "\n".join(f"- {file}" for file in uncompressed_files)
            + "\n\nCompress these files before starting the workflow.\n"
            + "Command: pigz -k filename.fastq\n"
        )

    # Only one taxonomic classification method can be active.
    if config["classify"]["mothur"] and config["blast"]["blast"]:
        sys.exit(
            "\nERROR: BLAST and Mothur classification cannot both be enabled.\n"
            "Set either 'blast: blast' or 'classify: mothur' to FALSE.\n"
        )

    # MUMU post-clustering is not supported for ASVs.
    if config["general"]["seq_rep"] == "ASV" and config["postcluster"]["mumu"]:
        sys.exit(
            "\nERROR: MUMU post-clustering is not supported for ASVs.\n"
            "Set 'postcluster: mumu' to FALSE in the configuration file.\n"
        )

    # ASVs require Swarm; VSEARCH clustering is not supported for ASVs.
    if config['general']['seq_rep'] == 'ASV' and config['clustering'] == 'vsearch':
        sys.exit(
            "\nERROR: ASV representation cannot be used with VSEARCH clustering.\n"
            "Set 'clustering' to 'swarm' in the configuration file.\n"
        )

# Input files

    # Illumina: collect all '.gz' files in the input directory and build the
    # paths under which the demultiplexed files will be stored
    # (<output_dir>/demultiplexed/<filename>).
    if not config['general']['already_assembled']:
        file_path_list = [os.path.join(config["general"]["output_dir"],'demultiplexed/' + name.split('/')[-1]) for name in
                          sorted(glob(config['general']['filename'].rstrip("/") + '/*.gz'))]
        # Filenames only (without directory), sorted alphabetically so that
        # R1 and R2 of each sample follow each other.
        file_list = sorted([file_.split('/')[-1] for file_
                    in file_path_list])
        # Downstream rules expect the paths without the '.gz' extension.
        slice = -3

    # Nanopore: only R1 files are used; paths point to the original input
    # files and are kept unchanged (including '.gz').
    if config['dataset']['nanopore']:
        file_path_list = sorted(glob(os.path.join(config["general"]["filename"],'*R1.fastq.gz')))

        # Filenames only (without directory), sorted alphabetically.
        file_list = sorted([file_.split('/')[-1] for file_ in file_path_list])
        slice = None
        # Keep complete paths for Nanopore input files.

# Sample table and validation

    # Build the sample table.
    df = create_dataframe(file_list, file_path_list, config, slice)

    # Compare FASTQ sample names with the primer table; 
    # terminates the script if they do not match.
    validate_primer_samples(file_list, config)

# Output

    # Create the output directory (including parent directories) if needed.
    output_dir = pathlib.Path(config["general"]["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)

    # Optional: copy the configuration file to the output directory for
    # reproducibility (config: general -> backup_config, default FALSE).
    backup_enabled = config["general"].get("backup_config", False)

    # Accept only TRUE/FALSE; other values (e.g. strings) are rejected.
    if not isinstance(backup_enabled, bool):
        sys.exit("\nERROR: 'general.backup_config' must be TRUE or FALSE.\n")

    if backup_enabled:
        # Absolute path of the config file and target path in output_dir.
        source = pathlib.Path(sys.argv[1]).resolve()
        destination = output_dir / source.name

        # Skip the copy if the config file already resides in the output
        # directory. copy2 also preserves the file timestamps.
        if source != destination.resolve():
            shutil.copy2(source, destination)

        print(f"Configuration backup saved:\n{destination}\n")

    # Write the sample table as a tab-separated file; the filename is taken
    # from the config (general -> units).
    df.to_csv(os.path.join(config["general"]["output_dir"],config["general"]['units']), sep='\t')

    # Confirm where the sample table was written.
    print(f"Sample table saved:\n{os.path.join(config['general']['output_dir'], config['general']['units'])}\n")

    # Print a preview of the sample table (up to 10 rows) for inspection.
    print(f"{config['general']['units']} sample table ({len(df)} rows, first {min(10, len(df))} shown):")
    print(df.head(10).to_string())
    print()
