FROM python:3.12-slim-bookworm@sha256:44cf1793efa7c7a476bb0f2cff81443f4a072c90c1cb127e2924933daa3e8c64

RUN apt-get update \
    && apt-get install -y --no-install-recommends bash git procps util-linux tar gzip \
       libgl1 libglu1-mesa libxcursor1 libxinerama1 libxft2 libxrender1 libxext6 libgomp1 \
    && rm -rf /var/lib/apt/lists/*
RUN python -m pip install --no-cache-dir gmsh==4.15.2 numpy==2.2.6 scipy==1.15.3
RUN useradd -u 61873 -m -s /bin/bash runner

ENV PAGER=cat GIT_PAGER=cat GIT_TERMINAL_PROMPT=0 PYTHONDONTWRITEBYTECODE=1
COPY README.md airmesh.py selfcheck.py /app/
COPY example /app/example
COPY selfcheck_lib /app/selfcheck_lib
RUN chmod 755 /app/airmesh.py /app/selfcheck.py
WORKDIR /app
