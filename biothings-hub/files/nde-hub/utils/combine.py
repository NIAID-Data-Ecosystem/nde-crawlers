"""Combining two records' entries of a field instead of letting one record win.

The build's identifier_deduplication calls it for `combine_fields`: when Vivli's and RADx's records of a study
merge, the authors and funding of both are kept.
"""

import re

from .common import as_list

# An NIH project number, with or without its application type and support year
# ("1U01HL150852-01" and "U01HL150852" are one grant).
NIH_PROJECT_NUMBER = re.compile(r"[1-9]?([A-Z][0-9A-Z]{2}[A-Z]{2}\d{6})(?:-\d{2}[0-9A-Z]*)?")
DEGREES = re.compile(r",\s*(?:ph\.?\s?d|m\.?d|m\.?p\.?h|m\.?sc?|dr\.?\s?p\.?h|sc\.?d|r\.?n|dvm|pharm\.?d)\b.*$", re.I)


def _name_key(name):
    """A person or organization name without degrees, case or punctuation."""
    name = DEGREES.sub("", str(name or "")).replace("&", "and")
    return re.sub(r"[^a-z0-9]+", " ", name.casefold()).strip()


def _author_key(author):
    if not isinstance(author, dict):
        return ("value", str(author))
    name = author.get("name") or " ".join(str(author.get(part) or "") for part in ("givenName", "familyName"))
    if key := _name_key(name):
        return ("name", key)
    return ("identifier", str(author.get("identifier") or ""))


def _funding_key(grant):
    if not isinstance(grant, dict):
        return ("value", str(grant))
    if identifier := re.sub(r"\s", "", str(grant.get("identifier") or "")).upper():
        match = NIH_PROJECT_NUMBER.fullmatch(identifier)
        return ("grant", match.group(1) if match else identifier)
    funders = as_list(grant.get("funder"))
    return ("funder", tuple(sorted(_name_key(f.get("name")) for f in funders if isinstance(f, dict))))


# People match on their name without degrees; grants on their NIH core project number.
KEYS = {"author": _author_key, "funding": _funding_key}


def combine_fields(doc, other, fields):
    """Add `other`'s entries of each field to `doc`'s, one per key, keeping the fuller of two that match."""
    for field in fields:
        kept = {}
        for entry in as_list(doc.get(field)) + as_list(other.get(field)):
            entry_key = KEYS[field](entry)
            if entry_key not in kept or (isinstance(entry, dict) and len(entry) > len(kept[entry_key])):
                kept[entry_key] = entry
        if kept:
            doc[field] = list(kept.values())
