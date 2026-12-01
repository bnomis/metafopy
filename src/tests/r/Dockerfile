# Pinned R environment for regenerating src/tests/reference fixtures, built from the pin in src/audit/data/r-versions.json.
#
#   docker build -t metafopy-r -f src/tests/r/Dockerfile .
#   docker run --rm -v "$PWD":/work -w /work metafopy-r bin/regenerate-fixtures.sh
#   docker run --rm -v "$PWD":/work -w /work metafopy-r bin/regenerate-fixtures.sh generate_escalc.R
#
# The R version is the pin's R; src/audit/r/setup.R installs the packages of src/tests/r/packages.txt (and what they need) at their pinned versions into
# /opt/rlib, which bin/regenerate-fixtures.sh reads through METAFOPY_AUDIT_RLIB.
FROM rocker/r-ver:4.6.2

# libgsl-dev: gsl; the other libraries are those the pinned packages compile against
RUN apt-get update && apt-get install -y --no-install-recommends libgsl-dev pkg-config libssl-dev libcurl4-openssl-dev libxml2-dev \
 && rm -rf /var/lib/apt/lists/*

COPY src/audit/r/setup.R /build/src/audit/r/setup.R
COPY src/audit/data/r-versions.json /build/src/audit/data/r-versions.json
COPY src/tests/r/packages.txt /build/src/tests/r/packages.txt

RUN Rscript /build/src/audit/r/setup.R /opt/rlib /tmp/r-versions.json "$(paste -sd, /build/src/tests/r/packages.txt)" | tee /tmp/setup.log \
 && ! grep -q '^NOT INSTALLED' /tmp/setup.log

ENV METAFOPY_AUDIT_RLIB=/opt/rlib
