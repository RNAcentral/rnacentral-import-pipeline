# Multi-stage Dockerfile for RNAcentral Import Pipeline
# This reduces final image size by ~30-40% by separating build and runtime dependencies

# Build arguments for tool versions
ARG INFERNAL_VERSION=1.1.5
ARG SAMTOOLS_VERSION=1.22.1
# rust-utils images are tagged py<version>-<rust-version>; default matches
# .python-version at repo root so a plain `docker build` can't pull a wheel
# built for a different Python. Override with
# --build-arg RUST_VERSION=py$(cat .python-version | tr -d .)-latest
ARG RUST_VERSION=py314-latest
# Default matches .python-version at repo root; override with
# --build-arg PYTHON_VERSION=$(cat .python-version)-trixie
ARG PYTHON_VERSION=3.14-trixie

# Stage 1: Pull pre-built Infernal container
FROM rnacentral/infernal:${INFERNAL_VERSION} AS infernal

# Stage 2: Pull pre-built Samtools/HTSlib container
FROM rnacentral/samtools:${SAMTOOLS_VERSION} AS samtools

# Stage 3: Pull pre-built Rust utilities container
FROM rnacentral/rust-utils:${RUST_VERSION} AS rust-utils

# Stage 4: Python environment builder
FROM python:${PYTHON_VERSION} AS python-builder

# Install uv
RUN curl -LsSf https://astral.sh/uv/install.sh | sh
ENV PATH="/root/.local/bin:$PATH"

# Copy dependency files and install dependencies only
WORKDIR /app
COPY pyproject.toml .
COPY uv.lock .
RUN uv sync --no-editable --frozen --no-install-project

# Download NLTK data
RUN /app/.venv/bin/python3 -m nltk.downloader -d /app/.venv/nltk_data words punkt punkt_tab

# Stage 5: Final runtime image
FROM python:${PYTHON_VERSION}
ARG INFERNAL_VERSION=1.1.5
ARG SAMTOOLS_VERSION=1.22.1
ARG RUST_VERSION=py314-latest
ENV RNA=/rna
WORKDIR $RNA

# Install ONLY runtime dependencies (no gcc, no -dev packages)
# postgresql-16 isn't in Debian trixie's own repos (trixie only ships 17), so
# pull it from the PGDG apt repo, which carries every supported major version.
RUN apt update && apt upgrade -y && \
    apt install -y ca-certificates curl gnupg && \
    install -d /usr/share/postgresql-common/pgdg && \
    curl -o /usr/share/postgresql-common/pgdg/apt.postgresql.org.asc \
    https://www.postgresql.org/media/keys/ACCC4CF8.asc && \
    . /etc/os-release && \
    echo "deb [signed-by=/usr/share/postgresql-common/pgdg/apt.postgresql.org.asc] https://apt.postgresql.org/pub/repos/apt ${VERSION_CODENAME}-pgdg main" \
    > /etc/apt/sources.list.d/pgdg.list && \
    apt update && \
    apt install -y \
    bedtools \
    default-mysql-client \
    gawk \
    git \
    gzip \
    hmmer \
    jq \
    lftp \
    libbz2-1.0 \
    liblzma5 \
    libncurses6 \
    libopenmpi-dev \
    libssl3 \
    libxml2-utils \
    moreutils \
    mysql-common \
    openssl \
    pandoc \
    pgloader \
    postgresql-16 \
    postgresql-client-16 \
    procps \
    python3 \
    python3-pip \
    rsync \
    sbcl \
    tabix \
    tar \
    time \
    unzip \
    wget \
    zlib1g && \
    rm -rf /var/lib/apt/lists/*

# Copy Infernal from tool container
COPY --from=infernal /rna/infernal-${INFERNAL_VERSION} $RNA/infernal-${INFERNAL_VERSION}

# Copy Samtools + HTSlib from tool container
COPY --from=samtools /usr/local/bin/samtools /usr/local/bin/tabix /usr/local/bin/bgzip /usr/local/bin/
COPY --from=samtools /usr/local/lib/libhts* /usr/local/lib/

# Run ldconfig to register shared libraries
RUN ldconfig

# Install blat and faToTwoBit (pre-compiled), the only UCSC tools the pipeline uses. They are fetched one by one
# from hgdownload: the blatSuite zip on hgwdev.gi.ucsc.edu now answers 403 to everyone.
RUN mkdir blat_suite && \
    wget -q https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/blat/blat -O blat_suite/blat && \
    wget -q https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/faToTwoBit -O blat_suite/faToTwoBit && \
    chmod +x blat_suite/blat blat_suite/faToTwoBit

# Install minimap2 (pre-compiled), which maps the sequences too long for blat
RUN wget -q https://github.com/lh3/minimap2/releases/download/v2.28/minimap2-2.28_x64-linux.tar.bz2 && \
    tar -jxf minimap2-2.28_x64-linux.tar.bz2 && \
    rm minimap2-2.28_x64-linux.tar.bz2

# Install seqkit (pre-compiled)
RUN mkdir seqkit && \
    cd seqkit && \
    wget https://github.com/shenwei356/seqkit/releases/download/v2.10.1/seqkit_linux_amd64.tar.gz && \
    tar xvf seqkit_linux_amd64.tar.gz && \
    rm seqkit_linux_amd64.tar.gz

# Clone ribovore (Perl scripts, no compilation)
RUN git clone https://github.com/nawrockie/epn-ofile.git && \
    cd epn-ofile && git checkout ribovore-0.40 && \
    cd .. && \
    git clone https://github.com/nawrockie/epn-options.git && \
    cd epn-options && git checkout ribovore-0.40 && \
    cd .. && \
    git clone https://github.com/nawrockie/epn-test.git && \
    cd epn-test && git checkout ribovore-0.40 && \
    cd .. && \
    git clone https://github.com/nawrockie/ribovore.git && \
    cd ribovore && git checkout ribovore-0.40

# Copy Python environment from builder
ENV RNACENTRAL_IMPORT_PIPELINE="$RNA/rnacentral-import-pipeline"
COPY --from=python-builder /app/.venv $RNA/venv

# Copy only essential runtime files (exclude build artifacts, tests, Nextflow files)
# Copy Rust binaries from rust-utils container (shell scripts will come from bind mount)
COPY --from=rust-utils /rna/bin/* $RNACENTRAL_IMPORT_PIPELINE/bin/

# Package metadata - required for module imports
COPY pyproject.toml $RNACENTRAL_IMPORT_PIPELINE/

WORKDIR $RNA
# Setup environmental variables
ENV PERL5LIB="/usr/bin/env:$PERL5LIB"
ENV RIBOINFERNALDIR="$RNA/infernal-${INFERNAL_VERSION}/bin"
ENV RIBODIR="$RNA/ribovore"
ENV RIBOEASELDIR="$RNA/infernal-${INFERNAL_VERSION}/bin"
ENV EPNOPTDIR="$RNA/epn-options"
ENV EPNOFILEDIR="$RNA/epn-ofile"
ENV EPNTESTDIR="$RNA/epn-test"
ENV RIBOTIMEDIR="/usr/bin"
ENV BIOEASELDIR="$RNA/Bio-Easel/blib/lib:$RNA/Bio-Easel/blib/arch:$RNA/Bio-Easel:$RNA/Bio-Easel/lib"
ENV PERL5LIB="$BIOEASELDIR:$RIBODIR:$EPNOPTDIR:$EPNOFILEDIR:$EPNTESTDIR:$PERL5LIB"

ENV PATH="$RNA/infernal-${INFERNAL_VERSION}/bin:$PATH"
ENV PATH="$RNA/blat_suite:$PATH"
ENV PATH="$RNA/minimap2-2.28_x64-linux:$PATH"
ENV PATH="$RNA/seqkit:$PATH"
ENV PATH="$RNACENTRAL_IMPORT_PIPELINE/bin:$PATH"
ENV PATH="$RNA/venv/bin:$PATH"
ENV NLTK_DATA="$RNA/venv/nltk_data"

ENTRYPOINT ["/bin/bash"]
