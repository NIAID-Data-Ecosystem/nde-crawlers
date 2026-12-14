"""EXTRACT's GetEntities endpoint, served from a local copy of JensenLab's tagger.

`POST` or `GET /GetEntities` with `document`, `entity_types` (space-separated type codes, e.g.
`-2 -26`) and `format=tsv` answers one `matched text<TAB>entity type<TAB>identifier` line per
distinct match, like tagger.jensenlab.org, with two differences: only rows of the requested types
are returned (EXTRACT adds the proteins of the organisms it detects), and whitespace inside a
matched text is collapsed to one space (EXTRACT breaks the line when a match spans a newline).
"""

import os
from urllib.parse import parse_qs

from tagger import Tagger

_DICTIONARY = os.environ.get("TAGGER_DICTIONARY", "/opt/tagger/dictionary")

# Loaded once, in gunicorn's master (--preload). Concurrent get_matches calls are safe: they only
# read the dictionary, and the wrapper releases the GIL while the C++ runs.
_TAGGER = Tagger()
_TAGGER.load_names(f"{_DICTIONARY}/tagger_entities.tsv", f"{_DICTIONARY}/tagger_names.tsv")
_TAGGER.load_global(f"{_DICTIONARY}/tagger_global.tsv")


def get_entities(document, entity_types):
    """The TSV rows of `entity_types` (a set of ints) found in `document`."""
    # The C++ reads a NUL-terminated string.
    document = document.replace("\x00", " ")
    # Offsets are bytes of the UTF-8 text, and the end is inclusive.
    encoded = document.encode("utf-8")
    rows = {}
    # get_matches' defaults are the web service's: organisms are detected and their proteins
    # tagged too (auto_detect), which decides the winner where names overlap.
    for start, end, entities in _TAGGER.get_matches(document, None, entity_types):
        if not entities:
            continue
        text = " ".join(encoded[start : end + 1].decode("utf-8", "replace").split())
        for entity_type, identifier in entities:
            if entity_type in entity_types:
                rows[f"{text}\t{entity_type}\t{identifier}"] = None
    return "\n".join(rows)


def _form(environ):
    """The request's fields: the query string, then a URL-encoded body."""
    encoded = [environ.get("QUERY_STRING", "").encode("latin-1")]
    if environ["REQUEST_METHOD"] == "POST":
        encoded.append(environ["wsgi.input"].read(int(environ.get("CONTENT_LENGTH") or 0)))
    fields = {}
    for part in encoded:
        parsed = parse_qs(part.decode("utf-8", "replace"), keep_blank_values=True, errors="replace")
        fields.update((name, values[-1]) for name, values in parsed.items())
    return fields


def app(environ, start_response):
    def respond(status, body):
        body = body.encode("utf-8")
        headers = [("Content-Type", "text/plain; charset=utf-8"), ("Content-Length", str(len(body)))]
        start_response(status, headers)
        return [body]

    if environ.get("PATH_INFO") != "/GetEntities":
        return respond("404 Not Found", "Only /GetEntities is served.\n")
    if environ["REQUEST_METHOD"] not in ("GET", "POST"):
        return respond("405 Method Not Allowed", "Use GET or POST.\n")
    if environ.get("CONTENT_TYPE", "").lower().startswith("multipart/"):
        return respond("415 Unsupported Media Type", "Send the fields URL-encoded, not as multipart/form-data.\n")

    fields = _form(environ)
    if "document" not in fields:
        return respond("400 Bad Request", 'Required parameter "document" is missing.\n')
    if fields.get("format", "tsv").lower() != "tsv":
        return respond("400 Bad Request", 'Only "format=tsv" is supported.\n')
    try:
        entity_types = {int(entity_type) for entity_type in fields.get("entity_types", "").split()}
    except ValueError:
        entity_types = set()
    if not entity_types:
        return respond("400 Bad Request", 'Parameter "entity_types" needs integer type codes, e.g. "-2 -26".\n')

    return respond("200 OK", get_entities(fields["document"], entity_types))
