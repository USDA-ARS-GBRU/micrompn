# syntax=docker/dockerfile:1
# Build from the repository root:  docker build -f docker/Dockerfile .

# ---- build stage: build a wheel from the checked-out source -----------------
FROM python:3.15-slim-trixie@sha256:08a4c22c92b79ec821a7ad49768480039ee5b7accac3955228e75366e30abc8e AS build
# git is needed because setuptools-scm reads the version from the repository
RUN apt-get update \
    && apt-get install -y --no-install-recommends git \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY . .
RUN git config --global --add safe.directory /src \
    && pip install --no-cache-dir build \
    && python -m build --wheel --outdir /dist .

# ---- runtime stage ------------------------------------------------------------
FROM python:3.15-slim-trixie@sha256:08a4c22c92b79ec821a7ad49768480039ee5b7accac3955228e75366e30abc8e
LABEL author="Adam Rivers"
LABEL description="MicroMPN: Software for automating most probable number (MPN) estimates from laboratory microplates"

RUN useradd --create-home --uid 1000 micrompn \
    && mkdir /data \
    && chown micrompn /data
COPY --from=build /dist/*.whl /tmp/
RUN pip install --no-cache-dir /tmp/*.whl && rm /tmp/*.whl

USER micrompn
# micrompn writes its log file to the working directory
WORKDIR /data
CMD ["micrompn", "--help"]
