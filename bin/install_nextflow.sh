#!/usr/bin/env bash
# Install the pinned Nextflow launcher into bin/ (needs Java 17+ and internet).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/../config/project.env"
cd "${HERE}"
export NXF_VER
curl -fsSL https://get.nextflow.io | bash
chmod +x nextflow
./nextflow -version
echo "Nextflow ${NXF_VER} installed at ${HERE}/nextflow"
