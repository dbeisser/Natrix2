#!/bin/bash

# Launch Natrix2 from the project root using an interactively selected YAML file.
# The launcher prepares the input data and runs Snakemake in a GNU Screen session
# so the workflow can continue after the user detaches.
echo ""
echo "Natrix2 Pipeline Launcher"
echo "Custom Conda ENV: ./pipeline.sh env_name"
echo "Exit launcher: enter 'exit' or 'quit'"
echo ""
echo "Enter config:"
echo "Project:  your_config.yaml (root directory)"
echo "Test run: illumina_testrun (example config)"

# Enable Readline so the user can edit the filename at the prompt.
read -e -p "> " varname

# Reject empty input before appending the file extension.
if [[ -z "$varname" ]]; then
    echo "ERROR: No configuration entered."
    exit 1
fi

# Lowercase only the command comparison to preserve case in filenames.
case "${varname,,}" in
    exit|quit)
        echo "Launcher aborted."
        exit 0
        ;;
esac

# Accept configuration names with or without the .yaml extension.
if [[ "$varname" != *.yaml ]]; then
    varname="${varname}.yaml"
fi

# Both "1" and "illumina_testrun" select the bundled test configuration.
if [[ "$varname" == "1.yaml" || "$varname" == "illumina_testrun.yaml" ]]; then
    varname="config_presets/illumina_testrun.yaml"
fi

# Check the resolved path before initializing Conda.
if [[ ! -f "$varname" ]]; then
    echo ""
    echo "ERROR: '$varname' not found. Please check the filename and try again."
    exit 1
fi

# Use the first argument as the environment name, defaulting to natrix2.
# Load Conda's shell functions so this script can activate the environment.
env_name="${1:-natrix2}"
env_loc="$(conda info --base)/etc/profile.d/conda.sh"
source "$env_loc"

# Match the full environment name in the first column of the environment list.
if ! conda env list | awk '{print $1}' | grep -Fxq "$env_name"; then
    echo "ERROR: Conda environment '$env_name' not found."
    exit 1
fi

conda activate "$env_name" || exit 1

# Read general.cores from the YAML file to set Snakemake's CPU limit.
cores=$(python -c "
import yaml
data = yaml.safe_load(open('$varname'))
print(data['general']['cores'])
" 2>/dev/null)

# Stop if Python returned no value, including when YAML parsing failed.
if [ -z "$cores" ]; then
    echo "ERROR: No 'general.cores' entry found in '$varname'."
    exit 1
fi

# Start the workflow only if the input dataframe was created successfully.
if python create_dataframe.py "$varname"; then
    # Name the Screen session after the configuration file, omitting its path and extension.
    session_name="$(basename "$varname" .yaml)"
    # Activate Conda again in the new Bash shell started by Screen.
    # The final "exec sh" keeps the session open so the user can review the output.
    screen -S "$session_name" bash -c "source \"$env_loc\"; conda activate \"$env_name\" && snakemake --use-conda --cores \"$cores\" --configfile \"$varname\" -p -r; exec sh"
else
    echo "ERROR: Failed to create dataframe."
    exit 1
fi
