"""EXTRACT's GetEntities endpoint, served from a local copy of JensenLab's tagger.

`POST` or `GET /GetEntities` with `document`, `entity_types` (space-separated type codes, e.g.
`-2 -26`) and `format=tsv` answers one `matched text<TAB>entity type<TAB>identifier` line per
distinct match, like tagger.jensenlab.org, with two differences: only rows of the requested types
are returned (EXTRACT adds the proteins of the organisms it detects), and whitespace inside a
matched text is collapsed to one space (EXTRACT breaks the line when a match spans a newline).
"""

import os
import re
from urllib.parse import parse_qs

from tagger import Tagger

_DICTIONARY = os.environ.get("TAGGER_DICTIONARY", "/opt/tagger/dictionary")

# Loaded once, in gunicorn's master (--preload). Concurrent get_matches calls are safe: they only
# read the dictionary, and the wrapper releases the GIL while the C++ runs.
_TAGGER = Tagger()
_TAGGER.load_names(f"{_DICTIONARY}/tagger_entities.tsv", f"{_DICTIONARY}/tagger_names.tsv")
_TAGGER.load_global(f"{_DICTIONARY}/tagger_global.tsv")


def _load_extra_stop(path):
    """Block the names listed in `path` and return a pattern for its phrases, or None.

    tagger.jensenlab.org leaves these untagged, and the published dictionary's stop list doesn't
    have them. A name (`t`) is blocked in the tagger itself, spelled exactly so, like the entries
    of tagger_global.tsv: a shorter name inside it is still found. A phrase (`p`) stops the name it
    starts with ("mouse" in "mouse model"), however the phrase is spelled or separated.
    """
    phrases = []
    with open(path, encoding="utf-8") as lines:
        for line in lines:
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(fields) < 2 or not fields[0].strip():
                continue
            if fields[1] == "p":
                phrases.append(r"[\W_]+".join(re.escape(word) for word in fields[0].split()))
            else:
                _TAGGER.cpp_tagger.allow_block_name(fields[0], None, True)
    if not phrases:
        return None
    # Longest first, so that a phrase wins over one it starts with. [^\W_] is a letter or a digit.
    alternatives = "|".join(sorted(phrases, key=len, reverse=True))
    return re.compile(rf"(?<![^\W_])(?:{alternatives})(?![^\W_])", re.IGNORECASE)


_STOP_PHRASES = _load_extra_stop(os.environ.get("TAGGER_EXTRA_STOP", "/opt/tagger/extra_stop.tsv"))


def get_entities(document, entity_types):
    """The TSV rows of `entity_types` (a set of ints) found in `document`."""
    # The C++ reads a NUL-terminated string.
    document = document.replace("\x00", " ")
    # Offsets are bytes of the UTF-8 text, and the end is inclusive.
    encoded = document.encode("utf-8")
    # Where each stop phrase starts and ends, as byte offsets like the matches'.
    stopped = {}
    if _STOP_PHRASES is not None:
        offset = position = 0
        for phrase in _STOP_PHRASES.finditer(document):
            offset += len(document[position : phrase.start()].encode("utf-8"))
            position = phrase.start()
            stopped[offset] = offset + len(phrase.group().encode("utf-8")) - 1
    rows = {}
    # get_matches' defaults are the web service's: organisms are detected and their proteins
    # tagged too (auto_detect), which decides the winner where names overlap.
    for start, end, entities in _TAGGER.get_matches(document, None, entity_types):
        # A name is left out where a stop phrase starts with it and goes on past it.
        if not entities or stopped.get(start, -1) > end:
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
