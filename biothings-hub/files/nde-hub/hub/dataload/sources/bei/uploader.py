import re

from hub.dataload.nde import NDESourceSampleUploader

AMBIGUOUS_TAXON_RE = re.compile(r"\b(?:unknown|unidentified)\b", re.IGNORECASE)
TAXON_LABEL_FIELDS = ("name", "commonName", "displayName", "originalName")


def _iter_taxon_labels(entry):
    if isinstance(entry, str):
        yield entry
        return

    if not isinstance(entry, dict):
        return

    for field in TAXON_LABEL_FIELDS:
        value = entry.get(field)
        if isinstance(value, str):
            yield value

    alternate_names = entry.get("alternateName")
    if isinstance(alternate_names, str):
        yield alternate_names
    elif isinstance(alternate_names, list):
        for alternate_name in alternate_names:
            if isinstance(alternate_name, str):
                yield alternate_name


def _is_ambiguous_taxon(entry):
    return any(AMBIGUOUS_TAXON_RE.search(label) for label in _iter_taxon_labels(entry))


def _is_myeloma_cell_line(entry):
    """True for the disease EXTRACT reads in "myeloma cells", the cells BEI's antibodies are made with."""
    return isinstance(entry, dict) and entry.get("fromEXTRACT") and entry.get("originalName", "").lower() == "myeloma"


UNWANTED = {
    "species": _is_ambiguous_taxon,
    "infectiousAgent": _is_ambiguous_taxon,
    "healthCondition": _is_myeloma_cell_line,
}


def _filter_entries(value, is_unwanted):
    entries = value if isinstance(value, list) else [value]
    filtered = [entry for entry in entries if not is_unwanted(entry)]
    if not filtered:
        return None
    return filtered if isinstance(value, list) else filtered[0]


class BeiUploader(NDESourceSampleUploader):
    name = "bei"

    def post_process(self, doc):
        """Drop unknown or unidentified taxa, and the myeloma of antibody production."""
        if doc.get("@type") != "Sample":
            return doc

        for field, is_unwanted in UNWANTED.items():
            if field not in doc:
                continue
            filtered = _filter_entries(doc[field], is_unwanted)
            if filtered is None:
                doc.pop(field, None)
            else:
                doc[field] = filtered

        return doc
