# syntax=docker/dockerfile:1

############################
# Runtime stage
############################
FROM python:3.12-slim AS runtime

# MALLOC_ARENA_MAX: fewer glibc malloc arenas keeps a threaded app's memory
# from growing per thread (the server allows 512 Mi).
# PYTHONMALLOC=malloc: Python's small objects use glibc malloc too, so the
# app's periodic malloc_trim (memory_release.py) can return freed memory;
# Python's own allocator keeps partly used blocks after big jobs.
ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    MALLOC_ARENA_MAX=2 \
    PYTHONMALLOC=malloc \
    M5_HOST=0.0.0.0 \
    M5_PORT=8080

WORKDIR /app

RUN apt-get update \
    && apt-get install -y --no-install-recommends netcat-openbsd \
    && rm -rf /var/lib/apt/lists/* \
    && useradd --create-home --shell /bin/bash appuser

COPY requirements.txt /app/
RUN pip install --no-cache-dir -r requirements.txt

COPY --chown=appuser:appuser . /app

# Prepare reference data now, so the running app stays within its memory limit:
# the on-disk HMDB lookup (instead of loading the ~350 MB CSV), and the parsed
# pathway memberships and WikiPathways dropdown rows (instead of parsing the
# large pathway index files).
RUN python -m MapKinase_WebApp.hmdb_lookup \
    && python -c "from MapKinase_WebApp.enrichment.pathways import prebuild; prebuild()" \
    && python -m MapKinase_WebApp.wikipathways_catalog

RUN mkdir -p /app/cache \
    && chgrp -R 0 /app \
    && chmod -R g=u /app

USER appuser

EXPOSE 8080


CMD ["python", "-m", "uvicorn", "MapKinase_WebApp.m5_main_ui:app", \
     "--host", "0.0.0.0", \
     "--port", "8080", \
     "--log-level", "info"]