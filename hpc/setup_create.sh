#!/bin/bash
# Build the toolchain for the v1.38 run on KCL CREATE.
#
# CREATE is a bare environment: no bwa, samtools or bcftools module, no
# container runtime (no apptainer, singularity, podman or docker), no conda,
# and no bzip2 on the login node. Everything therefore goes into the user's
# own space via a static micromamba binary.
#
# The micromamba tarball is bzip2'd and bzip2 is absent, so python3 (which is
# present, at /usr/bin/python3) does the extraction.
#
#     bash hpc/setup_create.sh
#
# Verified on a login node on 2026-12-27: bwa 0.7.19, samtools 1.25,
# bcftools 1.25, sra-tools 3.4.1.

set -euo pipefail

ROOT="${1:-$PWD}"
cd "$ROOT"
mkdir -p tools logs vcf scratch
cd tools

if [ ! -x bin/micromamba ]; then
  curl -L -o mm.tar.bz2 --max-time 300 https://micro.mamba.pm/api/micromamba/linux-64/latest
  python3 -c "import tarfile; tarfile.open('mm.tar.bz2','r:bz2').extract('bin/micromamba','.')"
  chmod +x bin/micromamba
fi
./bin/micromamba --version

if [ ! -x env/bin/bwa ]; then
  export MAMBA_ROOT_PREFIX="$PWD/mamba"
  ./bin/micromamba create -y -p "$PWD/env" -c conda-forge -c bioconda \
    bwa samtools bcftools sra-tools
fi

E="$PWD/env/bin"
"$E/bwa" 2>&1 | sed -n 3p
"$E/samtools" --version | head -1
"$E/bcftools" --version | head -1
"$E/fasterq-dump" --version 2>&1 | sed -n 2p
echo "toolchain ready at $PWD/env"
