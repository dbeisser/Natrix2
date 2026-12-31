import os

# Assign sequence taxonomy with MOTHUR and a configured reference database.
# Separate rule branches provide inputs for Illumina and Nanopore datasets.
# Classification uses the configured search method, classifier, and cutoff.
# MOTHUR produces taxonomy assignments and summary files.
# A downstream script processes the raw taxonomy and summary files.
# The merge rule combines taxonomy assignments with an abundance table
# and writes final tables for subsequent analysis.

# [Dataset-specific workflow: Illumina data]
if not config['dataset']['nanopore'] and config['classify']['mothur']:
    # DATABASE: PR2
    if config["classify"]["database"] == "pr2":
        rule mothur_classify:
            input:
                os.path.join(config["general"]["output_dir"],"clustering/representatives_mod.fasta") if config["general"]["seq_rep"] == "OTU" and config['clustering'] == "swarm" else ( os.path.join(config["general"]["output_dir"],"clustering/vsearch_mod.fasta") if config['clustering']== "vsearch" else os.path.join(config["general"]["output_dir"],"filtering/filtered.fasta")),
                expand("database/pr2db.{pr2_db_version}.fasta", pr2_db_version=config["database_version"]["pr2"])
            output:
                os.path.join(config["general"]["output_dir"], "mothur/pr2/mothur_out_raw.summary"),
                os.path.join(config["general"]["output_dir"],"mothur/pr2/mothur_out_raw.taxonomy")
            params:
                template=config['database_path']['pr2_ref'],
                taxonomy=config['database_path']['pr2_tax'],
                search=config['classify']['search'],
                method=config['classify']["method"],
                cutoff=config['classify']['cutoff'],
                threads=config['general']['cores'],
                output=config['general']['output_dir'],
                input=os.path.join(config["general"]["output_dir"],"clustering") if config["general"]["seq_rep"] == "OTU" else os.path.join(config["general"]["output_dir"],"filtering"),
            log:
                os.path.join(config["general"]["output_dir"], "logfiles/classify/mothur_classify.log")
            conda:
                "../envs/classification/mothur.yaml"
            shell:
                """
                    # Classify with MOTHUR (log stdout and stderr to file and terminal)
                    mothur "#set.logfile(name={log}.mothur); \
                            classify.seqs(fasta={input[0]}, \
                            cutoff={params.cutoff}, \
                            reference={params.template}, \
                            taxonomy={params.taxonomy}, \
                            method={params.method}, \
                            processors={params.threads}, \
                            output=simple, \
                            search={params.search})" 2>&1 | tee {log:q}

                    # Move classification results (append errors to log)
                    input_dir=$(dirname {input[0]:q})
                    mv "$input_dir"/*.taxonomy {output[1]:q} 2>&1 | tee -a {log:q}
                    mv "$input_dir"/*.summary {output[0]:q} 2>&1 | tee -a {log:q}
                """
    
    # DATABASE: UNITE
    elif config["classify"]["database"] == "unite":
        rule mothur_classify:
            input:
                os.path.join(config["general"]["output_dir"],"clustering/representatives_mod.fasta") if config["general"]["seq_rep"] == "OTU" and config['clustering'] == "swarm" else ( os.path.join(config["general"]["output_dir"],"clustering/vsearch_mod.fasta") if config['clustering']== "vsearch" else os.path.join(config["general"]["output_dir"],"filtering/filtered.fasta")),
                "database/unite_v10.fasta"
            output:
                os.path.join(config["general"]["output_dir"],"mothur/unite/mothur_out_raw.summary"),
                os.path.join(config["general"]["output_dir"],"mothur/unite/mothur_out_raw.taxonomy")
            params:
                template=config['database_path']['unite_ref'],
                taxonomy=config['database_path']['unite_tax'],
                search=config['classify']['search'],
                method=config['classify']["method"],
                cutoff=config['classify']['cutoff'],
                output=config['general']['output_dir'],
                threads=config['general']['cores'],
                input=os.path.join(config["general"]["output_dir"],"clustering") if config["general"]["seq_rep"] == "OTU" else os.path.join(config["general"]["output_dir"],"filtering"),
            log:
                os.path.join(config["general"]["output_dir"], "logfiles/classify/mothur_classify.log")
            conda:
                "../envs/classification/mothur.yaml"
            shell:
                """
                    # Classify with MOTHUR (log stdout and stderr to file and terminal)
                    mothur "#set.logfile(name={log}.mothur); \
                            classify.seqs(fasta={input[0]}, \
                            cutoff={params.cutoff}, \
                            reference={params.template}, \
                            taxonomy={params.taxonomy}, \
                            method={params.method}, \
                            processors={params.threads}, \
                            output=simple, \
                            search={params.search})" 2>&1 | tee {log:q}

                    # Move classification results (append errors to log)
                    input_dir=$(dirname {input[0]:q})
                    mv "$input_dir"/*.taxonomy {output[1]:q} 2>&1 | tee -a {log:q}
                    mv "$input_dir"/*.summary {output[0]:q} 2>&1 | tee -a {log:q}
                """
    
    # DATABASE: SILVA
    elif config["classify"]["database"] == "silva":
        rule mothur_classify:
            input:
                os.path.join(config["general"]["output_dir"],"clustering/representatives_mod.fasta") if config["general"]["seq_rep"] == "OTU" and config['clustering'] == "swarm" else ( os.path.join(config["general"]["output_dir"],"clustering/vsearch_mod.fasta") if config['clustering']== "vsearch" else os.path.join(config["general"]["output_dir"],"filtering/filtered.fasta")),
                expand(["database/silva_db.{silva_db_version}.fasta", "database/silva_db.{silva_db_version}.tax"], silva_db_version=config["database_version"]["silva"])
            output:
                os.path.join(config["general"]["output_dir"],"mothur/silva/mothur_out_raw.summary"),
                os.path.join(config["general"]["output_dir"],"mothur/silva/mothur_out_raw.taxonomy")
            params:
                template=config['database_path']['silva_ref'],
                taxonomy=config['database_path']['silva_tax'],
                search=config['classify']['search'],
                method=config['classify']["method"],
                cutoff=config['classify']['cutoff'],
                output=config['general']['output_dir'],
                threads=config['general']['cores'],
                input=os.path.join(config["general"]["output_dir"],"clustering") if config["general"]["seq_rep"] == "OTU" else os.path.join(config["general"]["output_dir"],"filtering"),
            log:
                os.path.join(config["general"]["output_dir"], "logfiles/classify/mothur_classify.log")
            conda:
                "../envs/classification/mothur.yaml"
            shell:
                """
                    # Classify with MOTHUR (log stdout and stderr to file and terminal)
                    mothur "#set.logfile(name={log}.mothur); \
                            classify.seqs(fasta={input[0]}, \
                            cutoff={params.cutoff}, \
                            reference={params.template}, \
                            taxonomy={params.taxonomy}, \
                            method={params.method}, \
                            processors={params.threads}, \
                            output=simple, \
                            search={params.search})" 2>&1 | tee {log:q}

                    # Move classification results (append errors to log)
                    input_dir=$(dirname {input[0]:q})
                    mv "$input_dir"/*.taxonomy {output[1]:q} 2>&1 | tee -a {log:q}
                    mv "$input_dir"/*.summary {output[0]:q} 2>&1 | tee -a {log:q}
                """

    # DATABASE: ROD
    elif config["classify"]["database"] == "rod":
        rule mothur_classify:
            input:
                os.path.join(config["general"]["output_dir"],"clustering/representatives_mod.fasta") if config["general"]["seq_rep"] == "OTU" or config['clustering'] == "swarm" else ( os.path.join(config["general"]["output_dir"],"clustering/vsearch_mod.fasta") if config['clustering']== "vsearch" else os.path.join(config["general"]["output_dir"],"filtering/filtered.fasta")),
                expand(["database/RODdb.{ROD_db_version}_reference_sequences.fasta", "database/RODdb.{ROD_db_version}_reference_sequences.tax"], ROD_db_version=config["database_version"]["rod"]),
            output:
                os.path.join(config["general"]["output_dir"], "mothur/rod/mothur_out.summary"),
                os.path.join(config["general"]["output_dir"], "mothur/rod/mothur_out.taxonomy")
            params:
                template=config['database_path']['rod_ref'],
                taxonomy=config['database_path']['rod_tax'],
                search=config['classify']['search'],
                method=config['classify']["method"],
                cutoff=config['classify']['cutoff'],
                threads=config['general']['cores'],
                output=config['general']['output_dir'],
                input=os.path.join(config["general"]["output_dir"],"clustering") if config["general"]["seq_rep"] == "OTU" or config["general"]["seq_rep"] == "ASV" else os.path.join(config["general"]["output_dir"],"filtering"),
            log:
                os.path.join(config["general"]["output_dir"], "logfiles/classify/mothur_classify.log")
            conda:
                "../envs/classification/mothur.yaml"
            shell:
                """
                    # Classify with MOTHUR (log stdout and stderr to file and terminal)
                    mothur "#set.logfile(name={log}.mothur); \
                            classify.seqs(fasta={input[0]}, \
                            cutoff={params.cutoff}, \
                            reference={params.template}, \
                            taxonomy={params.taxonomy}, \
                            method={params.method}, \
                            processors={params.threads}, \
                            output=simple, \
                            search={params.search})" 2>&1 | tee {log:q}

                    # Move classification results (append errors to log)
                    input_dir=$(dirname {input[0]:q})
                    mv "$input_dir"/*.taxonomy {output[1]:q} 2>&1 | tee -a {log:q}
                    mv "$input_dir"/*.summary {output[0]:q} 2>&1 | tee -a {log:q}
                """

    # DATABASE: Eukaryome
    elif config["classify"]["database"] == "eukaryome":
        rule mothur_classify:
            input:
                os.path.join(config["general"]["output_dir"],"clustering/representatives_mod.fasta") if config["general"]["seq_rep"] == "OTU" or config['clustering'] == "swarm" else ( os.path.join(config["general"]["output_dir"],"clustering/vsearch_mod.fasta") if config['clustering']== "vsearch" else os.path.join(config["general"]["output_dir"],"filtering/filtered.fasta")),
                expand(["database/EUK.{eukaryome_db_version}.fasta"], eukaryome_db_version=config["database_version"]["eukaryome"])
            output:
                os.path.join(config["general"]["output_dir"],"mothur/eukaryome/mothur_out.summary"),
                os.path.join(config["general"]["output_dir"],"mothur/eukaryome/mothur_out.taxonomy")
            params:
                template=config['database_path']['eukaryome_ref'],
                taxonomy=config['database_path']['eukaryome_tax'],
                search=config['classify']['search'],
                method=config['classify']["method"],
                cutoff=config['classify']['cutoff'],
                output=config['general']['output_dir'],
                threads=config['general']['cores'],
                input=os.path.join(config["general"]["output_dir"],"clustering") if config["general"]["seq_rep"] == "OTU"   or config["general"]["seq_rep"] == "ASV" else os.path.join(config["general"]["output_dir"],"filtering"),
            log:
                os.path.join(config["general"]["output_dir"], "logfiles/classify/mothur_classify.log")
            conda:
                "../envs/classification/mothur.yaml"
            shell:
                """
                    # Classify with MOTHUR (log stdout and stderr to file and terminal)
                    mothur "#set.logfile(name={log}.mothur); \
                            classify.seqs(fasta={input[0]}, \
                            cutoff={params.cutoff}, \
                            reference={params.template}, \
                            taxonomy={params.taxonomy}, \
                            method={params.method}, \
                            processors={params.threads}, \
                            output=simple, \
                            search={params.search})" 2>&1 | tee {log:q}

                    # Move classification results (append errors to log)
                    input_dir=$(dirname {input[0]:q})
                    mv "$input_dir"/*.taxonomy {output[1]:q} 2>&1 | tee -a {log:q}
                    mv "$input_dir"/*.summary {output[0]:q} 2>&1 | tee -a {log:q}
                """

    # Removes redundant 'unclassified' entries from the taxonomy file (/mothur_out_raw.taxonomy)
    rule filter_unclassified:
        input:
            raw_taxonomy=os.path.join(config["general"]["output_dir"], "mothur/{database}/mothur_out_raw.taxonomy"),
            raw_summary=os.path.join(config["general"]["output_dir"], "mothur/{database}/mothur_out_raw.summary")
        output:
            cleaned_taxonomy=os.path.join(config["general"]["output_dir"], "mothur/{database}/mothur_out.taxonomy"),
            cleaned_summary=os.path.join(config["general"]["output_dir"], "mothur/{database}/mothur_out.summary")
        log:
            os.path.join(config["general"]["output_dir"], "logfiles/classify/filter_unclassified/{database}.log")
        script:
            "../scripts/classification/filter_unclassified.py"

    # Merge MOTHUR taxonomy and abundance data into final output tables.
    rule merge_output:
        input:
            os.path.join(config["general"]["output_dir"],"mothur/{database}/mothur_out.taxonomy"),
            os.path.join(config["general"]["output_dir"], "clustering/swarm_table.csv") if config["general"]["seq_rep"] == "OTU" and config['clustering']=="swarm" else (os.path.join(config["general"]["output_dir"], "clustering/vsearch_table.csv") if config['clustering'] == "vsearch" else os.path.join(config["general"]["output_dir"], "filtering/filtered_table.csv")),
        output:
            os.path.join(config["general"]["output_dir"],"finalData/{database}/full_table.csv"),
            os.path.join(config["general"]["output_dir"],"finalData/{database}/OTU_table.csv"),
            os.path.join(config["general"]["output_dir"],"finalData/{database}/metadata_table.csv")
        params:
            clustering=config['clustering']
        log:
            os.path.join(config["general"]["output_dir"], "logfiles/classify/merge_output/{database}.log")
        script:
            "../scripts/utilities/merge_mothur_output.py"



# [Dataset-specific workflow: Nanopore data]
elif config['dataset']['nanopore']:
    # DATABASE: PR2
    if config["classify"]["database"] == "pr2":
        rule mothur_classify:
            input:
                expand(os.path.join(config["general"]["output_dir"],"clustering/vsearch_mod.fasta")) if config['clustering'] == "vsearch" else os.path.join(config["general"]["output_dir"],"filtering/filtered.fasta"),
                expand("database/pr2db.{pr2_db_version}.fasta",pr2_db_version=config["database_version"]["pr2"])
            output:
                os.path.join(config["general"]["output_dir"],"mothur/pr2/mothur_out_raw.summary"),
                os.path.join(config["general"]["output_dir"],"mothur/pr2/mothur_out_raw.taxonomy")
            params:
                template=config['database_path']['pr2_ref'],
                taxonomy=config['database_path']['pr2_tax'],
                search=config['classify']['search'],
                method=config['classify']["method"],
                cutoff=config['classify']['cutoff'],
                threads=config['general']['cores'],
                output=config['general']['output_dir'],
                input=os.path.join(config["general"]["output_dir"],"clustering") if config["general"][
                                                                                        "seq_rep"] == "OTU" and config ["dataset"]["nanopore"] == "FALSE" 
                   else ( os.path.join(config["general"]["output_dir"],"clustering") if config["clustering"]=="vsearch" else os.path.join(config["general"]["output_dir"],"filtering")),
            log:
                os.path.join(config["general"]["output_dir"], "logfiles/classify/mothur_classify.log")
            conda:
                "../envs/classification/mothur.yaml"
            shell:
                """
                    # Classify with MOTHUR (log stdout and stderr to file and terminal)
                    mothur "#set.logfile(name={log}.mothur); \
                            classify.seqs(fasta={input[0]}, \
                            cutoff={params.cutoff}, \
                            reference={params.template}, \
                            taxonomy={params.taxonomy}, \
                            method={params.method}, \
                            processors={params.threads}, \
                            output=simple, \
                            search={params.search})" 2>&1 | tee {log:q}

                    # Move classification results (append errors to log)
                    input_dir=$(dirname {input[0]:q})
                    mv "$input_dir"/*.taxonomy {output[1]:q} 2>&1 | tee -a {log:q}
                    mv "$input_dir"/*.summary {output[0]:q} 2>&1 | tee -a {log:q}
                """

    # DATABASE: UNITE
    elif config["classify"]["database"] == "unite":
        rule mothur_classify:
            input:
                expand(os.path.join(config["general"]["output_dir"],"clustering/vsearch_mod.fasta")) if config['clustering'] == "vsearch" else os.path.join(config["general"]["output_dir"],"filtering/filtered.fasta"),
                "database/unite_v10.fasta"
            output:
                os.path.join(config["general"]["output_dir"],"mothur/unite/mothur_out_raw.summary"),
                os.path.join(config["general"]["output_dir"],"mothur/unite/mothur_out_raw.taxonomy")
            params:
                template=config['database_path']['unite_ref'],
                taxonomy=config['database_path']['unite_tax'],
                search=config['classify']['search'],
                method=config['classify']["method"],
                cutoff=config['classify']['cutoff'],
                output=config['general']['output_dir'],
                threads=config['general']['cores'],
                input=os.path.join(config["general"]["output_dir"],"clustering") if config["general"][
                                                                                        "seq_rep"] == "OTU" and config ["dataset"]["nanopore"] == "FALSE" 
                   else ( os.path.join(config["general"]["output_dir"],"clustering") if config["clustering"]=="vsearch" else os.path.join(config["general"]["output_dir"],"filtering")),
            log:
                os.path.join(config["general"]["output_dir"], "logfiles/classify/mothur_classify.log")
            conda:
                "../envs/classification/mothur.yaml"
            shell:
                """
                    # Classify with MOTHUR (log stdout and stderr to file and terminal)
                    mothur "#set.logfile(name={log}.mothur); \
                            classify.seqs(fasta={input[0]}, \
                            cutoff={params.cutoff}, \
                            reference={params.template}, \
                            taxonomy={params.taxonomy}, \
                            method={params.method}, \
                            processors={params.threads}, \
                            output=simple, \
                            search={params.search})" 2>&1 | tee {log:q}

                    # Move classification results (append errors to log)
                    input_dir=$(dirname {input[0]:q})
                    mv "$input_dir"/*.taxonomy {output[1]:q} 2>&1 | tee -a {log:q}
                    mv "$input_dir"/*.summary {output[0]:q} 2>&1 | tee -a {log:q}
                """
    
    # DATABASE: SILVA
    elif config["classify"]["database"] == "silva":
        rule mothur_classify:
            input:
                expand(os.path.join(config["general"]["output_dir"],"clustering/vsearch_mod.fasta")) if config['clustering']== "vsearch" else os.path.join(config["general"]["output_dir"],"filtering/filtered.fasta"),
                expand(["database/silva_db.{silva_db_version}.fasta",
                "database/silva_db.{silva_db_version}.tax"],silva_db_version=config["database_version"]["silva"])
            output:
                os.path.join(config["general"]["output_dir"],"mothur/silva/mothur_out_raw.summary"),
                os.path.join(config["general"]["output_dir"],"mothur/silva/mothur_out_raw.taxonomy")
            params:
                template=config['database_path']['silva_ref'],
                taxonomy=config['database_path']['silva_tax'],
                search=config['classify']['search'],
                method=config['classify']["method"],
                cutoff=config['classify']['cutoff'],
                output=config['general']['output_dir'],
                threads=config['general']['cores'],
                input=os.path.join(config["general"]["output_dir"],"clustering") if config["general"][
                                                                                        "seq_rep"] == "OTU" and config ["dataset"]["nanopore"] == "FALSE" 
                   else ( os.path.join(config["general"]["output_dir"],"clustering") if config["clustering"]=="vsearch" else os.path.join(config["general"]["output_dir"],"filtering")),
            log:
                os.path.join(config["general"]["output_dir"], "logfiles/classify/mothur_classify.log")
            conda:
                "../envs/classification/mothur.yaml"
            shell:
                """
                    # Classify with MOTHUR (log stdout and stderr to file and terminal)
                    mothur "#set.logfile(name={log}.mothur); \
                            classify.seqs(fasta={input[0]}, \
                            cutoff={params.cutoff}, \
                            reference={params.template}, \
                            taxonomy={params.taxonomy}, \
                            method={params.method}, \
                            processors={params.threads}, \
                            output=simple, \
                            search={params.search})" 2>&1 | tee {log:q}

                    # Move classification results (append errors to log)
                    input_dir=$(dirname {input[0]:q})
                    mv "$input_dir"/*.taxonomy {output[1]:q} 2>&1 | tee -a {log:q}
                    mv "$input_dir"/*.summary {output[0]:q} 2>&1 | tee -a {log:q}
                """

    # DATABASE: ROD
    elif config["classify"]["database"] == "rod":
        rule mothur_classify:
            input:
                expand(os.path.join(config["general"]["output_dir"],"clustering/vsearch_mod.fasta")) if config['clustering'] == "vsearch" else os.path.join(config["general"]["output_dir"],"filtering/filtered.fasta"),
                expand(["database/RODdb.{ROD_db_version}_reference_sequences.fasta", "database/RODdb.{ROD_db_version}_reference_sequences.tax"], ROD_db_version=config["database_version"]["rod"]),
            output:
                os.path.join(config["general"]["output_dir"],"mothur/rod/mothur_out.summary"),
                os.path.join(config["general"]["output_dir"],"mothur/rod/mothur_out.taxonomy")
            params:
                template=config['database_path']['rod_ref'],
                taxonomy=config['database_path']['rod_tax'],
                search=config['classify']['search'],
                method=config['classify']["method"],
                cutoff=config['classify']['cutoff'],
                threads=config['general']['cores'],
                output=config['general']['output_dir'],
                input=os.path.join(config["general"]["output_dir"],"clustering") if config["general"]["seq_rep"] == "OTU" and config ["dataset"]["nanopore"] == "FALSE" 
                   else ( os.path.join(config["general"]["output_dir"],"clustering") if config["clustering"]=="vsearch" else os.path.join(config["general"]["output_dir"],"filtering")),
            log:
                os.path.join(config["general"]["output_dir"], "logfiles/classify/mothur_classify.log")
            conda:
                "../envs/classification/mothur.yaml"
            shell:
                """
                    # Classify with MOTHUR (log stdout and stderr to file and terminal)
                    mothur "#set.logfile(name={log}.mothur); \
                            classify.seqs(fasta={input[0]}, \
                            cutoff={params.cutoff}, \
                            reference={params.template}, \
                            taxonomy={params.taxonomy}, \
                            method={params.method}, \
                            processors={params.threads}, \
                            output=simple, \
                            search={params.search})" 2>&1 | tee {log:q}

                    # Move classification results (append errors to log)
                    input_dir=$(dirname {input[0]:q})
                    mv "$input_dir"/*.taxonomy {output[1]:q} 2>&1 | tee -a {log:q}
                    mv "$input_dir"/*.summary {output[0]:q} 2>&1 | tee -a {log:q}
                """

    # DATABASE: Eukaryome
    elif config["classify"]["database"] == "eukaryome":
        rule mothur_classify:
            input:
                expand(os.path.join(config["general"]["output_dir"],"clustering/vsearch_mod.fasta")) if config['clustering'] == "vsearch" else os.path.join(config["general"]["output_dir"],"filtering/filtered.fasta"),
                expand(["database/EUK.{eukaryome_db_version}.fasta"], eukaryome_db_version=config["database_version"]["eukaryome"])
            output:
                os.path.join(config["general"]["output_dir"],"mothur/eukaryome/mothur_out.summary"),
                os.path.join(config["general"]["output_dir"],"mothur/eukaryome/mothur_out.taxonomy")
            params:
                template=config['database_path']['eukaryome_ref'],
                taxonomy=config['database_path']['eukaryome_tax'],
                search=config['classify']['search'],
                method=config['classify']["method"],
                cutoff=config['classify']['cutoff'],
                output=config['general']['output_dir'],
                threads=config['general']['cores'],
                input=os.path.join(config["general"]["output_dir"],"clustering") if config["general"][
                                                                                        "seq_rep"] == "OTU" and config ["dataset"]["nanopore"] == "FALSE" 
                   else ( os.path.join(config["general"]["output_dir"],"clustering") if config["clustering"]=="vsearch" else os.path.join(config["general"]["output_dir"],"filtering")),
            log:
                os.path.join(config["general"]["output_dir"], "logfiles/classify/mothur_classify.log")
            conda:
                "../envs/classification/mothur.yaml"
            shell:
                """
                    # Classify with MOTHUR (log stdout and stderr to file and terminal)
                    mothur "#set.logfile(name={log}.mothur); \
                            classify.seqs(fasta={input[0]}, \
                            cutoff={params.cutoff}, \
                            reference={params.template}, \
                            taxonomy={params.taxonomy}, \
                            method={params.method}, \
                            processors={params.threads}, \
                            output=simple, \
                            search={params.search})" 2>&1 | tee {log:q}

                    # Move classification results (append errors to log)
                    input_dir=$(dirname {input[0]:q})
                    mv "$input_dir"/*.taxonomy {output[1]:q} 2>&1 | tee -a {log:q}
                    mv "$input_dir"/*.summary {output[0]:q} 2>&1 | tee -a {log:q}
                """

    # Removes redundant 'unclassified' entries from the taxonomy file (/mothur_out_raw.taxonomy)
    rule filter_unclassified:
        input:
            raw_taxonomy=os.path.join(config["general"]["output_dir"], "mothur/{database}/mothur_out_raw.taxonomy"),
            raw_summary=os.path.join(config["general"]["output_dir"], "mothur/{database}/mothur_out_raw.summary")
        output:
            cleaned_taxonomy=os.path.join(config["general"]["output_dir"], "mothur/{database}/mothur_out.taxonomy"),
            cleaned_summary=os.path.join(config["general"]["output_dir"], "mothur/{database}/mothur_out.summary")
        log:
            os.path.join(config["general"]["output_dir"], "logfiles/classify/filter_unclassified/{database}.log")
        script:
            "../scripts/classification/filter_unclassified.py"

    # Merge MOTHUR taxonomy and abundance data into final output tables.
    rule merge_output:
        input:
            os.path.join(config["general"]["output_dir"],"mothur/{database}/mothur_out.taxonomy"),
            expand(os.path.join(config["general"]["output_dir"], "clustering/vsearch_table.csv")) if config['clustering'] == "vsearch" else os.path.join(config["general"]["output_dir"], "filtering/filtered_table.csv"),
        output:
            os.path.join(config["general"]["output_dir"],"finalData/{database}/full_table.csv"),
            os.path.join(config["general"]["output_dir"],"finalData/{database}/OTU_table.csv"),
            os.path.join(config["general"]["output_dir"],"finalData/{database}/metadata_table.csv")
        params:
            clustering=config['clustering']
        log:
            os.path.join(config["general"]["output_dir"], "logfiles/classify/merge_output/{database}.log")
        script:
            "../scripts/utilities/merge_mothur_output.py"
