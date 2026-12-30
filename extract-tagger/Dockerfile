# JensenLab's tagger (the engine behind EXTRACT) with an EXTRACT-compatible /GetEntities endpoint.
#   docker build -t nde-extract-tagger extract-tagger
#   docker run -d --name nde-extract-tagger -p 8020:8020 nde-extract-tagger
ARG PYTHON_IMAGE=python:3.12-slim-trixie


FROM ${PYTHON_IMAGE} AS build
RUN apt-get update && \
    apt-get install -y --no-install-recommends ca-certificates git g++ make swig libboost-regex-dev && \
    rm -rf /var/lib/apt/lists/*
ARG TAGGER_GIT=https://github.com/larsjuhljensen/tagger.git
# The last upstream commit (2022-07-20).
ARG TAGGER_COMMIT=3773f7835d431ca0a3ccfeab545952a8f4c258e0
WORKDIR /build/tagger
RUN git init -q . && \
    git remote add origin ${TAGGER_GIT} && \
    git fetch -q --depth 1 origin ${TAGGER_COMMIT} && \
    git checkout -q FETCH_HEAD
# Two fixes to the SWIG wrapper, both needed by a threaded, long-running service:
# - get_matches writes into the document it is given (temporary NULs), and SWIG 4 hands it the
#   Python str's own buffer: two threads tagging one str crash. It gets a copy instead.
# - The matches were never freed once copied into Python objects (upstream's batch tagger deletes
#   them the same way), which leaked on every call.
COPY tagger_swig.patch /build/
RUN git apply /build/tagger_swig.patch
# The makefile hard-codes Python 2.7 headers: PYTHON on the command line replaces them.
RUN make PYTHON="$(python3-config --includes)" _tagger_swig.so && \
    python -c "import tagger"


FROM ${PYTHON_IMAGE} AS dictionary
# "The reduced tagger dictionary … used by the Tagger web service" (jensenlab.org/resources/textmining).
# The URL has no version in it: the checksum makes a build fail when the file is replaced, so that a
# new dictionary is a decision and not a side effect of a rebuild. This one is dated 2024-09-13.
ARG DICTIONARY_URL=https://download.jensenlab.org/tagger_dictionary.tar.gz
ARG DICTIONARY_SHA256=d9cccca4a6f0deab66e7014529b1eed3f154391bb3a1f7da72a206806cc75670
ADD --checksum=sha256:${DICTIONARY_SHA256} ${DICTIONARY_URL} /tmp/dictionary.tar.gz
# The tarball's groups, preferred names and texts (0.9 GB) aren't read by GetEntities.
RUN mkdir /dictionary && \
    tar -xzf /tmp/dictionary.tar.gz -C /dictionary tagger_entities.tsv tagger_names.tsv tagger_global.tsv


FROM ${PYTHON_IMAGE}
RUN pip install --no-cache-dir gunicorn==27.0.1
WORKDIR /opt/tagger
COPY --from=build /build/tagger/LICENSE /build/tagger/tagger.py /build/tagger/tagger_swig.py /build/tagger/_tagger_swig.so ./
COPY --from=dictionary /dictionary dictionary
COPY server.py extra_stop.tsv ./
USER nobody
# --preload loads the dictionary once, before the workers fork: they share its memory.
# -e GUNICORN_CMD_ARGS=... on `docker run` replaces all of these.
ENV GUNICORN_CMD_ARGS="--preload --bind 0.0.0.0:8020 --workers 4 --threads 4 --worker-tmp-dir /dev/shm --no-control-socket"
EXPOSE 8020
# Unhealthy until the dictionary is loaded.
HEALTHCHECK --start-period=5m --start-interval=10s --interval=1m --timeout=10s \
    CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8020/GetEntities?document=mouse&entity_types=-2', timeout=5)"
CMD ["gunicorn", "server:app"]
