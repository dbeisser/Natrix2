#!/bin/bash

# Build the Natrix2 Docker image and optionally publish it to Docker Hub.
# From the repository root, run ./docker_setup/build_image.sh.
# The script uses the parent of docker_setup/ as its working directory.
# Docker reads the Dockerfile there and uses the repository root as the build
# context, so paths such as docker_setup/env_build.yaml resolve during the build.
#
# The script requires Git, a running Docker daemon, the official Natrix2
# repository as the origin remote, and the dev branch checked out.
# It builds dbeisser/natrix2:latest or lets you reuse an existing local image.
# Docker stores the image locally. If you confirm the upload, the script checks
# the Docker login configuration and pushes the image to dbeisser/natrix2 on
# Docker Hub.

# Treat unset variables as errors.
set -u

IMAGE="dbeisser/natrix2:latest"
REQUIRED_BRANCH="dev"
REQUIRED_REMOTE="dbeisser/Natrix2"

# Resolve paths from the script's location so the caller can start it from any
# working directory. Running from the repository root gives Docker the full
# build context and lets Git read the repository's settings.
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
project_root="$(dirname "$script_dir")"

cd "$project_root" || {
    echo "ERROR: Cannot access the Natrix2 project root."
    exit 1
}

# Show the image tag and branch before prompting for input.
echo ""
echo "Natrix2 Docker Builder"
echo "Build and upload the Docker image"
echo "Docker image: $IMAGE"
echo "Required branch: $REQUIRED_BRANCH"

# Check that both command-line tools are available on PATH.
for command in git docker; do
    if ! command -v "$command" >/dev/null 2>&1; then
        echo "ERROR: Required command '$command' is not installed."
        exit 1
    fi
done

# Read the origin URL. A missing origin is handled by the same check as an
# origin that points to a different repository.
remote_url="$(git remote get-url origin 2>/dev/null || true)"

if [[ "$remote_url" != *"$REQUIRED_REMOTE"* ]]; then
    echo "ERROR: This script may only be used in the official Natrix2 repository."
    echo "Detected remote: ${remote_url:-none}"
    exit 1
fi

# Require a named branch and only allow builds from dev. A detached HEAD
# returns an empty branch name.
current_branch="$(git branch --show-current 2>/dev/null)"

if [[ -z "$current_branch" ]]; then
    echo "ERROR: Cannot determine the current Git branch."
    exit 1
fi

if [[ "$current_branch" != "$REQUIRED_BRANCH" ]]; then
    echo "ERROR: Docker images may only be built from the '$REQUIRED_BRANCH' branch."
    echo "Current branch: $current_branch"
    echo "Switch branch with: git switch $REQUIRED_BRANCH"
    exit 1
fi

# The default Docker build expects this file in the build context root.
if [[ ! -f "Dockerfile" ]]; then
    echo "ERROR: Dockerfile not found in the Natrix2 project root."
    exit 1
fi

# Verify that the Docker CLI can reach the daemon with the current permissions.
if ! docker info >/dev/null 2>&1; then
    echo "ERROR: Docker is not running or cannot be accessed."
    exit 1
fi

# Collect the account name for Docker Hub login if the upload needs it later.
echo ""
echo "Docker Hub username:"
read -r -p "> " docker_username

if [[ -z "$docker_username" ]]; then
    echo "ERROR: No Docker Hub username entered."
    exit 1
fi

# If the tag already exists locally, let the user choose whether to rebuild it.
# An empty answer keeps the existing image.
SKIP_BUILD=false

if docker image inspect "$IMAGE" >/dev/null 2>&1; then
    echo ""
    echo "A local Docker image was found."
    read -r -p "Do you want to rebuild it? [yes/no]: " rebuild

    case "${rebuild,,}" in
        yes|y)
            ;;
        no|n|"")
            echo "Using existing Docker image."
            SKIP_BUILD=true
            ;;
        *)
            echo "ERROR: Invalid response."
            exit 1
            ;;
    esac
fi

# Use the repository root (.) as the build context. --pull asks Docker to check
# for a newer base image before building under the configured tag.
if [[ "$SKIP_BUILD" != true ]]; then
    echo ""
    echo "Building Docker image..."
    echo "Source branch: $current_branch"
    echo "Docker image:  $IMAGE"
    echo ""

    if ! docker build --pull --tag "$IMAGE" .; then
        echo ""
        echo "ERROR: Docker image build failed."
        exit 1
    fi
fi

# Publish only after explicit confirmation. An empty answer cancels the upload
# and leaves the image in Docker's local storage.
echo ""
echo "Docker image built successfully."
echo "Docker image: $IMAGE"
echo ""

read -r -p "Upload '$IMAGE' to Docker Hub? [yes/no]: " confirmation

case "${confirmation,,}" in
    yes|y)
        ;;
    no|n|"")
        echo "Upload cancelled. The image remains available locally."
        exit 0
        ;;
    *)
        echo "ERROR: Invalid response. Upload cancelled."
        exit 1
        ;;
esac

# Read Docker's config from DOCKER_CONFIG or the default ~/.docker directory.
# Credential-related entries make the script skip the login prompt. The push
# itself determines whether the available credentials can publish the image.
echo ""
docker_config="${DOCKER_CONFIG:-$HOME/.docker}/config.json"

if [[ -f "$docker_config" ]] && grep -Eq '"(auths|credsStore|credHelpers)"' "$docker_config"; then
    echo "Docker Hub login detected."
else
    echo "No Docker Hub login detected."
    echo "Log in to Docker Hub as '$docker_username'."
    echo "Use your personal access token as the password."

    if ! docker login --username "$docker_username"; then
        echo "ERROR: Docker Hub login failed."
        exit 1
    fi
fi

# Push the local tag to Docker Hub and report any failure.
echo ""
echo "Uploading Docker image..."

if ! docker push "$IMAGE"; then
    echo ""
    echo "ERROR: Docker image upload failed."
    echo "Verify that '$docker_username' has write access to '$IMAGE'."
    exit 1
fi

# Report success after Docker confirms the push.
echo ""
echo "Docker image uploaded successfully."
echo "Docker image: $IMAGE"
