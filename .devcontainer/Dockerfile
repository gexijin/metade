FROM node:24-trixie-slim AS node-tools

# R 4.6.1 with Bioconductor 3.23: the versions the stored results were produced with.
FROM rocker/r-ver:4.6.1 AS development

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        curl \
        git \
        jq \
        libbz2-dev \
        libcurl4-openssl-dev \
        liblzma-dev \
        libpng-dev \
        libssl-dev \
        libxml2-dev \
        python3 \
        python3-pip \
        python3-venv \
        ripgrep \
        sqlite3 \
        sudo \
        time \
        zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

# The executor's dependency set, as listed in deg/R/00_check_env.R.
RUN Rscript -e 'cran <- c("BiocManager", "DBI", "RSQLite", "jsonlite", "digest", "filelock", "ashr", "matrixStats", "languageserver"); bioc <- c("rhdf5", "DESeq2", "edgeR", "SummarizedExperiment"); install.packages(cran); install.packages(bioc, repos = BiocManager::repositories(version = "3.23")); for (p in c(cran, bioc)) stopifnot(requireNamespace(p, quietly = TRUE)); stopifnot(packageVersion("DESeq2") >= "1.52.0", packageVersion("DESeq2") < "1.53.0")'

COPY --from=node-tools /usr/local/bin/node /usr/local/bin/node
COPY --from=node-tools /usr/local/lib/node_modules/npm /usr/local/lib/node_modules/npm

# The base image already has a user with uid 1000; rename it rather than add a second.
RUN ln -s ../lib/node_modules/npm/bin/npm-cli.js /usr/local/bin/npm \
    && ln -s ../lib/node_modules/npm/bin/npx-cli.js /usr/local/bin/npx \
    && if id -u 1000 >/dev/null 2>&1; then \
         old="$(id -un 1000)"; \
         groupmod --new-name vscode "$(id -gn 1000)"; \
         usermod --login vscode --home /home/vscode --move-home --shell /bin/bash "$old"; \
       else \
         useradd --create-home --uid 1000 --user-group --shell /bin/bash vscode; \
       fi \
    && echo 'vscode ALL=(ALL) NOPASSWD:ALL' > /etc/sudoers.d/vscode \
    && chmod 0440 /etc/sudoers.d/vscode

ENV NPM_CONFIG_PREFIX=/home/vscode/.local
ENV PATH=/home/vscode/.local/bin:${PATH}

USER vscode
RUN curl -fsSL https://claude.ai/install.sh | bash
RUN curl -fsSL https://antigravity.google/cli/install.sh | bash
RUN curl -fsSL https://chatgpt.com/codex/install.sh | sh
