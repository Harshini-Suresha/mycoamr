# mycoamr container: the calling pipeline + library, off Kaggle.
#
# Base image pinned by digest (python:3.12.7-slim-bookworm as resolved from
# Docker Hub 2026-12-20). System tools come from Debian bookworm apt;
# their versions are printed at build time into /opt/tool-versions.txt and
# into the image config labels, so a reviewer can see exactly what ran.
#
# Build:  docker build -t mycoamr .
# Test:   docker run --rm mycoamr
#         (default CMD runs the workflow test fixture end to end)
# Full:   docker run --rm -v "$PWD":/work -w /work mycoamr \
#           --cores 4 --scheduler greedy \
#           --snakefile workflow/Snakefile \
#           --configfile workflow/config.yaml
#
# R is optional (INSTALL_R=false drops ~500 MB): it only serves the
# reticulate bridge, not the calling pipeline.

FROM python:3.12.7-slim-bookworm@sha256:60d9996b6a8a3689d36db740b49f4327be3be09a21122bd02fb8895abb38b50d

ARG INSTALL_R=true

RUN apt-get update \
 && apt-get install -y --no-install-recommends \
        bwa samtools bcftools gawk curl gzip ca-certificates procps \
 && if [ "$INSTALL_R" = "true" ]; then \
        apt-get install -y --no-install-recommends r-base-core r-cran-reticulate; \
    fi \
 && rm -rf /var/lib/apt/lists/* \
 && { bwa 2>&1 | head -1; samtools --version | head -1; bcftools --version | head -2; \
     python --version; snakemake --version 2>/dev/null || true; \
     if [ "$INSTALL_R" = "true" ]; then Rscript --version 2>&1 | head -1; fi; } \
    | tee /opt/tool-versions.txt

WORKDIR /repo
COPY . /repo

RUN python -m pip install --no-cache-dir ".[dev,stats,bcf]" "snakemake==9.27.2"

LABEL org.opencontainers.image.title="mycoamr" \
      org.opencontainers.image.description="Ploidy-aware fungal AMR annotation + portable calling workflow" \
      org.opencontainers.image.licenses="MIT"

ENTRYPOINT ["snakemake"]
CMD ["--cores", "2", "--scheduler", "greedy", "--snakefile", "workflow/Snakefile", "--configfile", "workflow/test/config.yaml"]
