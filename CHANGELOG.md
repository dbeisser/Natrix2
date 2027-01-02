[Natrix2 – Bioinformatics Pipeline](https://github.com/dbeisser/Natrix2)

---

# Changelog
This document summarizes all notable changes to **Natrix2**, including updates, fixes, and improvements across releases. It is intended to provide a clear overview of the project's development history. For the most recent updates, ongoing changes, and experimental features, please refer to the [dev branch](https://github.com/dbeisser/Natrix2/tree/dev).

---

### [2027-01-02]

- Organize databases in subdirectories and update preset and Docker paths
- Preserve legacy Mothur paths and stage downloads in `databases.smk`
- Declare FASTA and taxonomy inputs in `classify.smk`
- Separate ROD and Eukaryome indexes and lineage tables in `blast.smk`
- Write header-only taxonomy tables for SILVA, ROD, and Eukaryome without hits
- Move and rename the sequence counter to `natrix_tools/nseqc_count.py`
- Refactor SeqKit read counting and clarify warnings and errors in `nseqc_count.py`
- Move and rename the Docker builder to `docker_setup/build_image.sh`
- Clarify launcher setup and execution in `pipeline.sh` comments
- Update setup, taxonomy, and output documentation in `README.md`
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-12-31]

- Use the configured SILVA release for BLAST
- Improve sequence ID normalization across workflows
- Fix duplicate abundance counts after MUMU post-clustering
- Preserve abundances and metadata during MUMU merging
- Refactor and rename BLAST and Mothur MUMU merge scripts
- Document non-retained OTUs after MUMU post-clustering
- Organize MUMU results in dedicated output directories
- Standardize MUMU output tables across classification methods
- Consolidate BLAST annotation merging into a single script
- Refactor and rename the Mothur merge script
- Preserve existing Nanopore and VSEARCH hit selection
- Preserve historical OTU ordering for MUMU reproducibility
- Detect conflicting taxonomies and duplicate sequence IDs
- Preserve unclassified OTUs and ASVs during merging
- Preserve taxonomic names during bootstrap value removal
- Validate sequence integrity and sample abundances
- Standardize BLAST output tables across reference databases
- Refactor and rename the representative FASTA generation script
- Select FASTA input columns by name instead of position
- Add input validation and logging to FASTA generation
- Add adjustable MUMU post-clustering parameters to the config
- Improve code documentation and maintainability
- Prevent empty taxonomy filters from excluding annotations
- Update the DADA2 Conda environment
- Redirect database download output exclusively to log files
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-12-04]

- Add header and reorder output in `create_dataframe.py`
- Use `df.loc[i, col]` for pandas 3 compatibility
- Exit with non-zero status on uncompressed FASTQ files
- Replace `ValueError` traceback with plain error message
- Unify error formatting and remove debug output
- Add module docstring and revise comments
- Add `nodefaults` to conda environment files
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-12-03]

- Ignore local `.tests/` and `.pytest_cache/` in `.gitignore`
- Add Illumina test run unit tests to [NEST](https://github.com/d11ustn/NEST)
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-11-18]

- Improve code documentation in `prinseq.py`
- Add error handling to `prinseq.py`
- Refactor and update the entire `prinseq.py` script
- Remove `perl-threaded` dependency from `prinseq.yaml`
- Update tool versions: `chopper=0.12.0`
- Update Python version in `qcontrol.yaml` to `python=3.13`
- Fix channel configuration in environment files
- Verify compatibility of updated tool versions
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-11-11]

- Improve documentation in `Snakefile`
- Update Python version in `qcontrol.yaml` to `python=3.12`
- Update tool versions: `multiqc=1.35`, `fastqc=0.13.0`
- Adapt `qcontrol.smk` to FastQC 0.13.0
- Verify compatibility of updated tool versions
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-11-04]

- Improve rule documentation and logging in Snakemake workflows
  - `pychopper.smk`, `rcorrection.smk`, `vsearch.smk`
- Improve Pychopper statistics output
- Update software citations in `CITATION.cff` and `README.md`
- Update `.gitignore` to improve file and directory exclusions
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-10-29]

- Improve rule documentation and logging across Snakemake workflows
  - `assembly.smk`, `chimera.smk`, `qcontrol.smk`
  - `classify.smk`, `blast.smk`, `clustering.smk`
  - `databases.smk`, `demultiplexing.smk`, `dereplication.smk`
  - `merging.smk`, `mumu.smk`, `qfiltering.smk`
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-10-20]

- Update `README.md` installation and environment documentation
- Support custom Conda environment names in `pipeline.sh`
- Add Conda environment validation and error handling to `pipeline.sh`
- Improve Conda environment activation within GNU Screen sessions
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-10-18]

- Improve logging in `classify.smk`, `chimera.smk`, and `qcontrol.smk`
- Update `README.md` structure and content
- Improve rule documentation in Snakemake workflow files
- Add optional config backup to `create_dataframe.py`
- Add `backup_config` parameter to all preset configuration files
- Add `1` as a shortcut for the Natrix2 test run in `pipeline.sh`
- Pin Python to version 3.11 in `qcontrol.yaml`
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-10-07]

- Update `README.md` structure and content
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-10-06]

- Update `README.md` structure and content
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-10-05]

- Update `README.md` structure and content
- Update image for Natrix2 output files
- Add image for split-sample approach
- Update folder structure for images
- Add image for nseqc tool section
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-10-01]

- Update `README.md` structure and content
- Update image for Natrix2 output files
- Add image for Natrix2 test run
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-09-29]

- Improve `LOG-System` for selected workflow files:
  - Update `classify.smk`, `databases.smk`, `demultiplexing.smk`
  - Update `dereplication.smk`, `merging.smk`, `qcontrol.smk`
  - Update `qfiltering.smk`, `rcorrection.smk`, `vsearch.smk`
- Update `README.md` structure and content
- Update image for FASTQ file naming conventions
- Update image for Natrix2 output files
- Update `docker-compose.yaml`
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-09-21]

- Improve `LOG-System` for selected workflow files:
  - Update `assembly.smk`, `blast.smk`, `chimera.smk`
  - Update `clustering.smk`, `mumu.smk`, `pychopper.smk`
  - Standardize log handling
- Improve workflow structure and rule organization
- Update `README.md` structure and content
- Validate workflow execution using the provided test datasets
- Update the Docker image with the latest changes

---

### [2026-08-27]

- Improve workflow structure and rule organization
- Add subfolders to `envs/` and `scripts/`
- Update rule paths for new subfolder structure
- Update Docker image with latest changes
- Validate workflow execution using the provided test datasets
- Remove invalid Snakemake configuration schema

---

### [2026-08-22]

- Improve `create_dataframe.py`
  - Add validation of FASTQ sample names against the primer table
  - Validate required `Probe` column and sample consistency
  - Improve user-facing validation messages and error reporting
  - Refactor code structure and update inline comments
- Fix and improve single-end read processing in `assembly.py`
  - Fix inconsistent sequence and quality lengths after trimming
  - Trim quality scores using the corresponding sequence offset
  - Improve primer and barcode trimming
  - Replace sequence-based removal with position-based trimming
  - Check all intended primer positions (`0`, `±1`, `±2`)
  - Improve code structure and add detailed inline comments
  - Keep paired-end PANDAseq processing unchanged
- Update Docker image with latest changes
- Validate workflow execution using the provided test datasets
- Fix environment issue by pinning Python=3.7
- Remove unused and invalid files from the pipeline

---

### [2026-07-13]
- Improve Natrix2 Launcher `pipeline.sh`
  - Add interactive pipeline launcher
  - Add built-in `illumina_testrun` configuration preset
  - Support configuration names with and without `.yaml`
  - Add Bash tab completion for configuration input
  - Add case-insensitive `exit` and `quit` commands
  - Validate empty configuration input
  - Improve launcher error handling
  - Fix preset configuration handling
- Add `illumina_testrun.yaml` example configuration
- Add automatic Docker build script: `build_docker.sh`
- Update Docker image with latest changes
- Fix Conda dependency resolution in `natrix2.yaml`
- Remove unused pipeline files

---

### [2026-06-23]
- Add `Eukaryome` and `ROD` reference databases
- Add preset configuration files for Eukaryome and ROD databases
- Fix ROD database download and cleanup in `blast.smk`
- Fix SILVA database merge handling for VSEARCH
- Validate `Eukaryome` and `ROD` databases with test datasets
- Standardize database name handling
- Update configuration files for new database support
- Improve database configuration comments and documentation
- Fix VSEARCH ID handling in `merge_results_vsearch_blast.py`
  - Fix VSEARCH sequence ID parsing
  - Fix duplicate BLAST assignments in `full_table.csv`
  - Select best hit by e-value, identity, and alignment length
- Rename workflow rule files for consistency
- Add workflow descriptions to Snakefile rule imports
- Improve workflow structure and rule organization
- Refactor `blast.smk`, `classify.smk`, and `databases.smk`
- Rename environment files for consistency
- Remove unused `merging.yaml` environment file
- Fix pipeline inconsistencies

---

### [2026-06-09]
- Rename all preset configuration files and output directories
- Fix taxonomy merge issue in `merge_results2.py`
- Add robust sequence ID normalization for ASV and OTU workflows
- Add documentation comments to `merge_results2.py`
- Validate merge functionality with multiple configuration files

---

### [2026-05-28]
- Add documentation comments to `pychop.smk` and `read_correction.smk`
- Add `vsearch_id` comment to all preset configs

---

### [2026-04-16]
- Update configuration files for unified output naming
- Update `README.md` and `CHANGELOG.md`
- Update `.gitignore` file
- Fix SILVA database version issue in `pr2_unite_silva.smk`
- Clean up and restructure root directory
- Rename `natrixlib` directory and `nsceq` tool
- Update `natrix2.yaml` environment file
- Revise and update Docker section
- Refactor `Dockerfile` and `docker_pipeline.sh`
- Create and update Docker image
- Refactor `pipeline.sh` script

---

### [2026-03-12]
- Update BLAST rule for specific input data
- Update `merge_results` rule in `blast.smk`
- Update conditional input selection for OTU tables
- Add merge script for VSEARCH with BLAST
- Run tests and benchmarks with different config files

---

### [2026-03-05]
- Fix BLAST rule for NCBI database
- Add selection of specific NCBI databases:
  - core_nt (default), nt (entire database)
  - nt_euk, nt_prok, nt_viruses, nt_others
- Add `db_type` parameter for NCBI DB in configfiles
- Improve download speed for the NCBI database
- Update BLAST to v2.17.0
- Update rules `make_ncbi_db` and `blast`
- Update specific rules for NCBI files
- Update `blast.yaml` environment

---

### [2026-02-11]
- Add 18S Illumina Testdata; 18SV9_Illumina_NextSeq500
- Add 16S Nanopore Testdata; 16S_Cyprus_Nanopore
- Revise Testdata folder structure
- Rename primer_table files for Testdata
- Revise preset configfiles for Testdata

---

### [2026-01-27]
- Apply `filter_unclassified` to Nanopore Mothur outputs
- Update `classify.smk`
- Complete test run for nanopore data

---

### [2026-01-01]
- Update README structure and content
- Update CHANGELOG
- Bump MultiQC to v1.33 and fix Conda environment issue
- Refine `filter_unclassified.py` unclassified handling
- Apply `filter_unclassified` to Illumina Mothur outputs
- Fix logical operator in `classify.smk` rule for vsearch
- Reorder channels in `natrix.yaml`
- Fix Mothur `_unclassified` taxonomy repetition
- Release Natrix2 v2.0.1

---

### [2025-12-03]
- Rewrite `merge_mumu_output_2.py` with new merge-key logic
- Add handling of empty/missing mumu OTUs
- Preserve all BLAST OTUs (right-join)
- Generate new OTU identifiers from merge key and size
- Add `unmerged_seqids.csv` output
- Standardize outputs to use `seqid` as index label
- Clean up script and update Snakemake rule

---

### [2025-11-17]
- Fix download issue of the NCBI database for BLAST
- Add packages to `blast.yaml`
- Update BLAST version in `blast.yaml`
- Remove the `screen` package from `natrix.yaml`
- Update and revise `CHANGELOG.md`

---

### [2025-10-12]
- Update `README.md` and revise the Troubleshooting section

---

### [2025-09-26]
- Add new section "Common issues" to `README`
  - Add "Causes of pipeline aborts"
  - Add "Problems with installation"
- Update `.gitignore`

---

### [2025-07-14]
- Update text color in `filename.png` to improve readability
- Add citation section to `README.md`
- Add `CITATION.cff` file for GitHub citation support

---

### [2025-06-13]
- Update `README.md` with the latest usage instructions and options
- Update `docker_manual.tex` and `docker_manual.pdf`

---

### [2025-06-12]
- Add output file `multi_hits_blast_mumu.csv` to log all duplicate OTUs
- Allow `no_filter` as a valid option for `drop_tax_classes` in the config file
- Update merge script `merge_mumu_output_2.py`:
  - Retain only duplicate entries with pident ≥ 90
  - Select the best hit per OTU based on highest pident
  - Export all duplicates to `multi_hits_blast_mumu.csv` for traceability
- Update all pre-set config files
- Update `README.md` with the latest usage instructions and options
- Improve image backgrounds for better visual clarity

---

### [2025-05-30]
- Update `CHANGELOG.md` and `README.md`
- Update `Dockerfile` to fix build issue
- Update version: `seqkit=2.10.0`
- Release Natrix2 v2.0.0 (major update)
- Rename tool `fastq_inspector.py` to `nseqc.py`
- Improve `nseqc.py` with code documentation

---

### [2025-05-13]
- Fix OTU merge bug in `merge_results.py`

---

### [2025-05-04]
- Remove demultiplexing option for Illumina datatype
- Update config files
- Add syntax comments to `Snakefile`
- Rename folder `tools/` to `natrixlib/`
- Update `README.md`

---

### [2025-04-22]
- Update `pipeline.sh` and improve overall script structure
- Add `screen` dependency to `natrix.yaml`
- Fix OTU merging issue in Mothur with SILVA; add rule `filter_unclassified`
- Add script `filter_unclassified.py` for taxonomy cleanup
- Update `README.md` and `CHANGELOG.md`
- Create folder `documentation/manuals` for user manuals

---

### [2025-04-08]
- Update main config structure
- Create folder `config_presets/` for pre-set configs
- Move and update test configs into `config_presets/`
- Remove outdated test configs
- Update Docker dummy files
- Add Mothur CutOff parameter to config

---

### [2024-12-27]
- Change sample names in `input_data/Nanopore_data` folder

---

### [2024-12-19]
- Enforce valid sample names with clear error message
- Revise DADA2 rule for efficient resource utilization
- Protect output files in the DADA2 rule if an error occurs
- Remove redundant loop in DADA2 script

---

### [2024-12-05]
- Fix clustering logic in `classify.smk` for ASV
- Update version: `bioconductor-dada2=1.30.0`

---

### [2024-11-20]
- Improve velocity with `pigz` in applicable rules
- Update database versions: `SILVA=138.2`, `PR2=5.0.0`
- Adjust MultiQC version to prevent issues
- Adapt configuration files for new database versions

---

### [2024-11-04]
- Add `docker_manual.pdf` and `docker_manual.tex`
- Update `docker-compose.yaml`
- Update `README.md`

---

### [2024-10-24]
- Add `test_docker.yaml` for Docker container testing
- Update `docker_pipeline.sh` script

---

### [2024-10-16]
- Update version: `multiqc=1.25.1`
- Update `README.md`
- Update `docker_pipeline.sh`, `docker-compose.yaml`, `natrix.yaml`
- Build new Docker image `natrix2:latest`
- Update Natrix2 version: v1.1.2

---

### [2024-10-04]
- Add file verification to check for uncompressed files
- Add folder to `.gitignore`
- Add new section “Use dev-branch” to `README`
- Update `README.md`
- Update `natrix.yaml`

---

### [2024-09-30]
- Update filename in `pipeline.sh` to fix execution

---

### [2024-09-24]
- Add agreement note to the download link for the UNITE database
- Add new Docker image release Natrix2 v1.1.1
- Update `README.md`
- Update Docker image, `Dockerfile`, and `docker-compose`
- Update SILVA database download

---

### [2024-08-19]
- Update `README.md`

---

### [2024-08-12]
- Update UNITE database (release date: 2024-04-04; version: 10.0)

---

### [2024-07-25]
- Add `.gitignore`

---

### [2024-07-22]
- Fix rule `make_silva_db` to dynamically download the latest SILVA database
- Add tool `fastq_inspector.py` (see section Sequence Count)
- Add package: `seqkit=2.8.2` to `natrix.yaml`
- Add package: `python=3.8` to `filtering.yaml`
- Add package: `pigz=2.8` to `blast.yaml` and `natrix.yaml`
- Replace tool `gunzip` with `pigz` in `quality_filt.smk`, `demultiplexing.smk`, `blast.smk`
- Add folders: `input_data`, `primer_table`, `dag_plots`, `tools`
- Add new sections “Sequence Count” and “Table of Contents” to `README`
- Organize root directory structure
- Adjust all existing configuration files
- Update tool versions: `fastqc=0.12.1`, `multiqc=1.23`

---

### [2024-07-18]
- Add checks to ensure `seq_rep: ASV` is not used with incompatible options in `create_dataframe.py`
- Fix issue in error message handling in `create_dataframe.py`

---

### [2024-07-02]
- Add channels for package availability

---

### [2024-07-01]
- Fix issues in `read_assembly.smk` and `assembly.py`
- Set `threads=1` in `vsearch_chim` rule in `chim_rm.smk`

---

### [2024-06-24]
- Update `cutadapt.py`: Change processing order of barcode and primer patterns

---

### [2023-09-22]
- Add PR2 and UNITE databases
- Add mumu for post-clustering
- Add Mothur
- Add Nanopore workflow

---

### [2021-03-12]
- Cluster split samples together in DADA2
- Update all packages except SWARM

---

### [2021-02-19]
- Update Snakemake version

---

### [2021-01-27]
- Reduce RAM usage in DADA2 by running clustering on single samples while still estimating errors on all samples

---

### [2020-04-01]
- Add additional logging information

---

### [2020-03-23]
- Add support for amplicon sequence variants using the DADA2 algorithm

---

### [2020-02-28]
- Update to NCBI dbV5 BLAST databases requiring BLAST+ > 2.9.0
- Update SILVA rules to work with the new BLAST
- Drop support for older NCBI database versions (v4 soon deprecated)
