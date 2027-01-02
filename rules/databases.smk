import os

mothur_database = config["classify"]["database"]
if mothur_database in ("unite", "silva", "rod", "eukaryome"):
    version = config["database_version"][mothur_database] if mothur_database != "unite" else None
    mothur_basename = {
        "unite": "unite_v10",
        "silva": "silva_db.{version}",
        "rod": "RODdb.{version}_reference_sequences",
        "eukaryome": "EUK.{version}",
    }[mothur_database].format(version=version)
    mothur_download_ref = f"database/{mothur_database}/{mothur_basename}.fasta"
    mothur_download_tax = f"database/{mothur_database}/{mothur_basename}.tax"
    mothur_reference = config["database_path"][f"{mothur_database}_ref"]
    mothur_taxonomy = config["database_path"][f"{mothur_database}_tax"]

    # Redirect an uncached legacy default pair to the new download location.
    if (
        (mothur_reference, mothur_taxonomy) == (f"database/{mothur_basename}.fasta", f"database/{mothur_basename}.tax")
        and not os.path.lexists(mothur_reference)
        and not os.path.lexists(mothur_taxonomy)
    ):
        mothur_reference = mothur_download_ref
        mothur_taxonomy = mothur_download_tax


# Download and prepare reference databases for the configured classifier.
# Only the branch matching classify.database is defined by this file.
if config["classify"]["database"] == "pr2":
    pr2_version = config["database_version"]["pr2"]
    pr2_basename = f"pr2db.{pr2_version}"
    pr2_download_reference = f"database/pr2/{pr2_basename}.fasta"
    pr2_download_taxonomy = f"database/pr2/{pr2_basename}.tax"
    pr2_reference = config["database_path"]["pr2_ref"]
    pr2_taxonomy = config["database_path"]["pr2_tax"]

    # Redirect legacy defaults only when neither local file exists.
    if (
        (pr2_reference, pr2_taxonomy) == (f"database/{pr2_basename}.fasta", f"database/{pr2_basename}.tax")
        and not os.path.lexists(pr2_reference)
        and not os.path.lexists(pr2_taxonomy)
    ):
        pr2_reference = pr2_download_reference
        pr2_taxonomy = pr2_download_taxonomy

    # Download and decompress PR2 reference sequences and taxonomy files.
    rule download_pr2:
        output:
            reference=pr2_download_reference,
            taxonomy=pr2_download_taxonomy
        params:
            db_version=pr2_version
        log:
            os.path.join(config["general"]["output_dir"], "logfiles/databases/download_pr2.log")
        shell:
            """
                db_dir=$(dirname {output.reference:q})
                mkdir -p "$db_dir"
                tmp_dir=$(mktemp -d "$db_dir/.download.XXXXXX")
                trap 'rm -rf -- "$tmp_dir"' EXIT

                release="https://github.com/pr2database/pr2database/releases/download/v{params.db_version}/pr2_version_{params.db_version}_SSU_mothur"
                wget --progress=bar -O "$tmp_dir/reference.fasta.gz" "$release.fasta.gz" > {log:q} 2>&1
                wget --progress=bar -O "$tmp_dir/taxonomy.tax.gz" "$release.tax.gz" >> {log:q} 2>&1
                pigz -dc "$tmp_dir/reference.fasta.gz" > "$tmp_dir/reference.fasta" 2>> {log:q}
                pigz -dc "$tmp_dir/taxonomy.tax.gz" > "$tmp_dir/taxonomy.tax" 2>> {log:q}
                mv -- "$tmp_dir/reference.fasta" {output.reference:q}
                mv -- "$tmp_dir/taxonomy.tax" {output.taxonomy:q}
            """

elif config["classify"]["database"] == "unite":
    # Download and extract the specified UNITE release in mothur format.
    rule download_unite:
        output:
            mothur_download_ref,
            mothur_download_tax
        log:
            os.path.join(config["general"]["output_dir"], "logfiles/databases/download_unite.log")
        shell:
            """
                # Logging: stdout and stderr of download commands are written only to the log file;
                # the first command creates the log (>), all following commands append (>> or tee -a).
                # For pigz/gunzip/cat the data still go to the output file, only messages are logged.
                db_dir=$(dirname {output[0]:q})
                mkdir -p "$db_dir"
                tmp_dir=$(mktemp -d "$db_dir/.download.XXXXXX")
                trap 'rm -rf -- "$tmp_dir"' EXIT

                # Download the UNITE mothur release archive.
                wget --progress=bar -O "$tmp_dir/sh_mothur_release_2024-04-04.tgz" https://s3.hpc.ut.ee/plutof-public/original/10220f9f-17c8-4a2f-aada-1f852f50c0f7.tgz > {log:q} 2>&1;
                # Extract the archive into that directory.
                tar -xvf "$tmp_dir/sh_mothur_release_2024-04-04.tgz" -C "$tmp_dir" 2>&1 | tee -a {log:q};
                # Move the taxonomy mapping to its expected output path.
                mv "$tmp_dir/UNITEv10_sh_99.tax" {output[1]:q} 2>&1 | tee -a {log:q};
                # Move the reference FASTA to its expected output path.
                mv "$tmp_dir/UNITEv10_sh_99.fasta" {output[0]:q} 2>&1 | tee -a {log:q};
            """
            # IMPORTANT: By using this direct download link (https://s3.hpc.ut.ee/plutof-public/original/10220f9f-17c8-4a2f-aada-1f852f50c0f7.tgz), you agree to the terms and conditions of the UNITE website.
            # Please review the terms and conditions at: https://doi.plutof.ut.ee/doi/10.15156/BIO/2959342
            # License: Data is available under the Creative Commons Attribution 4.0 International License (CC BY 4.0).
            # Reference: Abarenkov K, Nilsson RH, Larsson K-H, Taylor AFS, May TW, Frøslev TG, Pawlowska J, Lindahl B, Põldmaa K, Truong C, Vu D, Hosoya T, Niskanen T, Piirmann T, Ivanov F, Zirk A, Peterson M, 
            # Cheeke TE, Ishigami Y, Jansson AT, Jeppesen TS, Kristiansson E, Mikryukov V, Miller JT, Oono R, Ossandon FJ, Paupério J, Saar I, Schigel D, Suija A, Tedersoo L, Kõljalg U. 2023. 
            # The UNITE database for molecular identification and taxonomic communication of fungi and other eukaryotes: sequences, taxa and classifications reconsidered. Nucleic Acids Research, https://doi.org/10.1093/nar/gkad1039

elif config["classify"]["database"] == "silva":
        # Download and decompress SILVA sequences and taxonomy mapping data.
        rule download_silva:
            output:
                mothur_download_ref,
                mothur_download_tax + ".temp"
            params:
                db_version=config["database_version"]["silva"]
            log:
                os.path.join(config["general"]["output_dir"], "logfiles/databases/download_silva.log")
            shell:
                """
                # Logging: stdout and stderr of download commands are written only to the log file;
                # the first command creates the log (>), all following commands append (>> or tee -a).
                # For pigz/gunzip/cat the data still go to the output file, only messages are logged.
                # Download the compressed SILVA reference FASTA.
                wget -P ./ --progress=bar -O database/silva/silva_{params.db_version}.fasta.gz https://www.arb-silva.de/fileadmin/silva_databases/release_{params.db_version}/Exports/SILVA_{params.db_version}_SSURef_tax_silva.fasta.gz > {log:q} 2>&1;
                # Decompress the reference sequences into the expected FASTA.
                pigz -dc database/silva/silva_{params.db_version}.fasta.gz 2>&1 > {output[0]:q} | tee -a {log:q};
                # Download the SILVA taxonomy mapping archive.
                wget -P ./ --progress=bar -O database/silva/silva_{params.db_version}.tax.gz https://www.arb-silva.de/fileadmin/silva_databases/release_{params.db_version}/Exports/taxonomy/taxmap_slv_ssu_ref_{params.db_version}.txt.gz >> {log:q} 2>&1
                # Decompress the taxonomy mapping into an intermediate file.
                pigz -dc database/silva/silva_{params.db_version}.tax.gz 2>&1 > {output[1]:q} | tee -a {log:q};
                """
        
        # Convert the downloaded SILVA taxonomy mapping using a Python script.
        rule edit_silva:
            input:
                mothur_download_tax + ".temp"
            output:
                mothur_download_tax
            log:
                os.path.join(config["general"]["output_dir"], "logfiles/databases/edit_silva.log")
            conda:
                "../envs/classification/blast.yaml"
            script:
                "../scripts/classification/edit_silva_mothur.py"

elif config["classify"]["database"] == "rod":
    # Download and extract ROD reference sequences and tabular annotations.
    rule download_ROD:
        output:
            mothur_download_ref,
            temp(mothur_download_ref.replace(".fasta", ".tab.temp"))
        params:
            db_version=config["database_version"]["rod"]
        log:
            os.path.join(config["general"]["output_dir"], "logfiles/databases/download_ROD.log")
        shell:
            """
                # Logging: stdout and stderr of download commands are written only to the log file;
                # the first command creates the log (>), all following commands append (>> or tee -a).
                # For pigz/gunzip/cat the data still go to the output file, only messages are logged.
                db_dir=$(dirname {output[0]:q})
                mkdir -p "$db_dir"
                tmp_dir=$(mktemp -d "$db_dir/.download.XXXXXX")
                trap 'rm -rf -- "$tmp_dir"' EXIT

                # Download the compressed ROD release archive.
                wget --progress=bar -O "$tmp_dir/v{params.db_version}-goldenrod.zip" https://github.com/krabberod/ROD/archive/refs/tags/v{params.db_version}-goldenrod.zip > {log:q} 2>&1;
                # Extract the release into the database directory.
                unzip -o "$tmp_dir/v{params.db_version}-goldenrod.zip" -d "$tmp_dir" 2>&1 | tee -a {log:q};
                # Decompress the ROD reference sequences into the expected FASTA.
                gunzip -c "$tmp_dir/ROD-{params.db_version}-goldenrod/ROD_v{params.db_version}_reference_sequences.fasta.gz" 2>&1 > {output[0]:q} | tee -a {log:q}
                # Decompress the ROD annotation table into a temporary file.
                gunzip -c "$tmp_dir/ROD-{params.db_version}-goldenrod/ROD_v{params.db_version}_reference_sequences.tab.gz" 2>&1 > {output[1]:q} | tee -a {log:q}
            """

    # Convert the intermediate ROD annotation table using a Python script.
    rule edit_ROD:
        input:
            mothur_download_ref.replace(".fasta", ".tab.temp")
        output:
            mothur_download_tax
        log:
            os.path.join(config["general"]["output_dir"], "logfiles/databases/edit_ROD.log")
        conda:
            "../envs/classification/blast.yaml"
        script:
            "../scripts/classification/edit_ROD_mothur.py"

elif config["classify"]["database"] == "eukaryome":
    # Download and extract Eukaryome mothur reference and taxonomy files.
    rule download_eukaryome:
        output:
            mothur_download_tax,
            mothur_download_ref
        params:
            db_version=config["database_version"]["eukaryome"],
            eukaryome_version=config["database_path"]["eukaryome_version"]
        log:
            os.path.join(config["general"]["output_dir"], "logfiles/databases/download_eukaryome.log")
        shell:
            """
                # Logging: stdout and stderr of download commands are written only to the log file;
                # the first command creates the log (>), all following commands append (>> or tee -a).
                # For pigz/gunzip/cat the data still go to the output file, only messages are logged.
                db_dir=$(dirname {output[0]:q})
                mkdir -p "$db_dir"
                tmp_dir=$(mktemp -d "$db_dir/.download.XXXXXX")
                trap 'rm -rf -- "$tmp_dir"' EXIT

                # Download the selected Eukaryome mothur archive.
                wget --progress=bar -O "$tmp_dir/mothur_EUK_{params.eukaryome_version}_v{params.db_version}.zip" https://sisu.ut.ee/wp-content/uploads/sites/643/mothur_EUK_{params.eukaryome_version}_v{params.db_version}.zip > {log:q} 2>&1
                # Extract the ZIP archive into the database directory.
                python3 -m zipfile -e "$tmp_dir/mothur_EUK_{params.eukaryome_version}_v{params.db_version}.zip" "$tmp_dir" 2>&1 | tee -a {log:q}
                # Copy the extracted FASTA to the configured output filename.
                cat "$tmp_dir/mothur_EUK_{params.eukaryome_version}_v{params.db_version}.fasta" 2>&1 > {output[1]:q} | tee -a {log:q}
                # Copy the extracted taxonomy file to the configured output filename.
                cat "$tmp_dir/mothur_EUK_{params.eukaryome_version}_v{params.db_version}.tax" 2>&1 > {output[0]:q} | tee -a {log:q}
            """
