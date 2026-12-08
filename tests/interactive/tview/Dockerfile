# samtools 1.25 WITH curses, only for tests/interactive/tview (interactive tview screen comparison).
# Expected outputs still come only from reference/Dockerfile; this differs from it only in configure
# (curses on) and the ncurses runtime.
# Pinned: base image by digest, samtools release tarball by sha256 (bundles htslib 1.25).
FROM debian:bookworm-slim@sha256:e67eeead736ff7bbe258ef088bff683635c561b1fcfefad0806c1df4ab49ce0e AS build
ARG SAMTOOLS_VERSION=1.25
ARG SAMTOOLS_SHA256=8bbd2b3cb447953149a74ab0b00e3ec4e88a789a27b8373a31fa6b5b2dee02b1
RUN apt-get update && apt-get install -y --no-install-recommends \
      ca-certificates curl bzip2 make gcc libc6-dev zlib1g-dev libbz2-dev liblzma-dev \
      libcurl4-openssl-dev libdeflate-dev libncurses-dev \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
RUN curl -fsSL -o samtools.tar.bz2 \
      https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VERSION}/samtools-${SAMTOOLS_VERSION}.tar.bz2 \
    && echo "${SAMTOOLS_SHA256}  samtools.tar.bz2" | sha256sum -c - \
    && tar xjf samtools.tar.bz2 \
    && cd samtools-${SAMTOOLS_VERSION} \
    && ./configure --prefix=/opt/samtools \
    && make -j"$(nproc)" && make install \
    && cd htslib-${SAMTOOLS_VERSION} && make -j"$(nproc)" && make install prefix=/opt/samtools

FROM debian:bookworm-slim@sha256:e67eeead736ff7bbe258ef088bff683635c561b1fcfefad0806c1df4ab49ce0e
RUN apt-get update && apt-get install -y --no-install-recommends \
      zlib1g libbz2-1.0 liblzma5 libcurl4 libdeflate0 libncursesw6 libtinfo6 ncurses-base \
    && rm -rf /var/lib/apt/lists/*
COPY --from=build /opt/samtools /opt/samtools
ENV PATH=/opt/samtools/bin:$PATH \
    LD_LIBRARY_PATH=/opt/samtools/lib
# Never fetch references from the network (EBI) during tests.
ENV REF_PATH=: REF_CACHE=/tmp/ref_cache
WORKDIR /work
CMD ["samtools", "--version"]
