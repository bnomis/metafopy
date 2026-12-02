# Pinned R environment for regenerating src/tests/reference fixtures, built from the pin in src/audit/data/r-versions.json.
#
#   docker build -t metafopy-r -f src/tests/r/Dockerfile .
#   docker run --rm -v "$PWD":/work -w /work metafopy-r bin/regenerate-fixtures.sh
#   docker run --rm -v "$PWD":/work -w /work metafopy-r bin/regenerate-fixtures.sh generate_escalc.R
#
# R is built from source at the pin's version with its own reference BLAS and LAPACK (libRblas, libRlapack), as CRAN's builds use: require_pin() in
# src/tests/r/common.R refuses any other BLAS, and a prebuilt R image (rocker/r-ver) links OpenBLAS. The compiler flags are rocker's, so R's
# arithmetic is fused as the pin records. src/audit/r/setup.R then installs the packages of src/tests/r/packages.txt (and what they need) at their
# pinned versions into /opt/rlib, which bin/regenerate-fixtures.sh reads through METAFOPY_AUDIT_RLIB.
#
# The image runs Linux, and the committed fixtures come from the R fixtures workflow's macOS runner: a regeneration here differs from them beyond
# the tests' tolerance (optimiser-driven results, printouts, glibc's last bits of dbinom(); see the README), so it is for running and probing R,
# not for replacing the committed fixtures.
FROM ubuntu:26.04

ARG R_VERSION=4.6.2
ENV DEBIAN_FRONTEND=noninteractive LANG=C.UTF-8
# a failed install inside a pipe (| tee) must fail the build
SHELL ["/bin/bash", "-o", "pipefail", "-c"]

# R's build and run-time libraries; libgsl-dev for gsl, cmake for nloptr (lme4), and the libraries the other pinned packages compile against
RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates cmake curl file g++ gfortran make perl pkg-config tzdata unzip zip \
    libbz2-dev libcurl4-openssl-dev libicu-dev liblzma-dev libpcre2-dev libreadline-dev zlib1g-dev \
    libgsl-dev libssl-dev libxml2-dev \
 && rm -rf /var/lib/apt/lists/*

RUN curl -fsSL "https://cloud.r-project.org/src/base/R-${R_VERSION%%.*}/R-${R_VERSION}.tar.gz" -o /tmp/R.tar.gz \
 && tar -xzf /tmp/R.tar.gz -C /tmp && cd "/tmp/R-${R_VERSION}" \
 && CFLAGS="-g -O2 -fstack-protector-strong -Wformat -Werror=format-security -Wdate-time -D_FORTIFY_SOURCE=2" \
    CXXFLAGS="-g -O2 -fstack-protector-strong -Wformat -Werror=format-security -Wdate-time -D_FORTIFY_SOURCE=2" \
    ./configure --enable-R-shlib --with-readline --without-x --with-recommended-packages \
 && make -j"$(nproc)" && make install \
 && cd / && rm -rf /tmp/R.tar.gz "/tmp/R-${R_VERSION}" \
 && Rscript -e 'b <- extSoftVersion()[["BLAS"]]; if (!nzchar(b)) b <- sessionInfo()$BLAS; cat("BLAS:", b, "\n"); if (!startsWith(basename(b), "libRblas")) quit(status = 1)'

COPY src/audit/r/setup.R src/audit/r/common.R /build/src/audit/r/
COPY src/audit/data/r-versions.json /build/src/audit/data/r-versions.json
COPY src/tests/r/packages.txt /build/src/tests/r/packages.txt

RUN Rscript /build/src/audit/r/setup.R /opt/rlib /tmp/r-versions.json "$(paste -sd, /build/src/tests/r/packages.txt)" | tee /tmp/setup.log \
 && ! grep -q '^NOT INSTALLED' /tmp/setup.log

ENV METAFOPY_AUDIT_RLIB=/opt/rlib
