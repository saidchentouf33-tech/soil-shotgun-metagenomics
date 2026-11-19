#!/usr/bin/env bash
# Install the pinned Nextflow launcher into bin/ (needs Java 17+ and internet).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/../config/project.env"
[[ "${LOCAL_MODE:-0}" == "1" ]] && source "${HERE}/../config/local.env"
source "${HERE}/hpc_env.sh"      # Java 17 from conda (NF_CONDA_ENV), if set
java -version 2>&1 | head -1 || { echo "Java 17+ not found: conda env create -f envs/hpc-tools.yml" >&2; exit 1; }
cd "${HERE}"
export NXF_VER
curl -fsSL https://get.nextflow.io | bash
chmod +x nextflow
./nextflow -version
echo "Nextflow ${NXF_VER} installed at ${HERE}/nextflow"
