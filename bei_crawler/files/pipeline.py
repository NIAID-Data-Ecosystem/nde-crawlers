# Define your item pipelines here
#
# Don't forget to add your pipeline to the ITEM_PIPELINES setting
# See: https://docs.scrapy.org/en/latest/topics/item-pipeline.html


# useful for handling different item types with a single interface
# mapping https://docs.google.com/spreadsheets/d/19hQf4sQ6ZLwvt8ADYyvooYrqmQCsxh386kYnycX3xmg/edit#gid=0

import datetime
import json
import logging
import re

logger = logging.getLogger("nde-logger")


__all__ = [
    "BeiItemProcessorPipeline",
]


def insert_value(d, key, value, extend=False):
    """ Insert a value into a dictionary, handling existing keys by converting to lists or extending strings as needed.
    """

    if key in d and not extend:
        if isinstance(d[key], list) and value not in d[key]:
            d[key].append(value)
        if not isinstance(d[key], list) and d[key] != value:
            d[key] = [d[key], value]
    elif d.get(key) and extend:
        d[key] = (d.get(key) + " " + value).strip()
    else:
        d[key] = value


PMID_RE = re.compile(r"PubMed:\s*(\d+)")
DOI_RE = re.compile(r"\b10\.\d{4,9}/\S+")
# NCBI record pages linked from the item tables; a BioSample link is the sample itself.
NCBI_RECORD_RE = re.compile(r"ncbi\.nlm\.nih\.gov/(?:(biosample)|nuccore|nucleotide|bioproject|sra|Traces/sra)\b", re.I)
ACCESSION_RE = re.compile(r"[A-Z]+_?\d+(?:\.\d+)?")


def storage_temperature(text):
    """QuantitativeValue for "Store at:"; numbers only for "N°C", "N°C or colder..." and "N°C to M°C"."""
    temperature = {"@type": "QuantitativeValue", "name": text}
    if match := re.fullmatch(r"(-?\d+)\s*°C", text):
        temperature.update(value=int(match[1]), unitText="°C")
    elif match := re.match(r"(-?\d+)\s*°C or colder\b", text):
        temperature.update(maxValue=int(match[1]), unitText="°C")
    elif match := re.fullmatch(r"(-?\d+)\s*°C to (-?\d+)\s*°C", text):
        low, high = sorted((int(match[1]), int(match[2])))
        temperature.update(minValue=low, maxValue=high, unitText="°C")
    return temperature


def publication(text):
    """Citation object for one reference or citing publication."""
    entry = {"@type": "CreativeWork", "citation": text}
    if match := PMID_RE.search(text):
        entry["pmid"] = match[1]
    if match := DOI_RE.search(text):
        entry["doi"] = match[0].rstrip(".,;")
    if "pmid" in entry or "doi" in entry:
        entry["@type"] = "ScholarlyArticle"
    return entry


class BeiItemProcessorPipeline:

    def process_item(self, item):
        _id = item.get("_id")
        url = item.get("url")
        output = {
            "@context": "http://schema.org/",
            "@type": "Sample",
            "_id": "bei_" + _id.casefold(),
            "identifier": _id,
            "url": url,
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "Biological and Emerging Infections Research Resources (BEIResources)",
                "url": "https://www.beiresources.org/Home.aspx",
                "versionDate": datetime.date.today().isoformat(),
                "archivedAt": url,
            },
            "conditionsOfAccess": "Restricted",
            "isAccessibleForFree": True,
            "additionalType": "BioSample"
        }

        if name := item.get("Organism:"):
            insert_value(output, "species", {"@type": "DefinedTerm", "name": name})

        # Page title is "<catalog number> <organism>, <product name>".
        if name := re.sub(rf"^{re.escape(_id)}\s*", "", item.get("title", ""), flags=re.I):
            insert_value(output, "name", name)
        elif name := item.get("Product Name:") or item.get("Designations:"):
            insert_value(output, "name", name)

        if category := item.get("category"):
            insert_value(output, "sampleType", {"@type": "DefinedTerm", "name": category.strip("() ")})

        if keywords := item.get("Biosafety Level:"):
            try:
                keywords = int(keywords[0])
                insert_value(output, "keywords", f"Biosafety Level {keywords}")
            except (ValueError, TypeError):
                pass

        if sample_availability := item.get("Availability Status:"):
            if "in stock" in sample_availability.strip().casefold():
                insert_value(output, "creativeWorkStatus", "Available")
                insert_value(output, "sampleAvailability", True)
            elif "made to order" in sample_availability.strip().casefold():
                insert_value(output, "creativeWorkStatus", "Bespoke")
                insert_value(output, "sampleAvailability", True)
            elif "out of stock" in sample_availability.strip().casefold():
                insert_value(output, "creativeWorkStatus", "Backordered")
                insert_value(output, "sampleAvailability", False)
            elif "discontinued" in sample_availability.strip().casefold():
                insert_value(output, "creativeWorkStatus", "Retired")
                insert_value(output, "sampleAvailability", False)


        if name := item.get("Store at:") or item.get("Storage Temperature:"):
            insert_value(output, "sampleStorageTemperature", storage_temperature(name))

        if name := item.get("Contributor:"):
            insert_value(output, "contributor", {"@type": "Person", "name": name})

        if description := item.get("Comments:"):
            insert_value(output, "description", description, extend=True)

        if credit_text := item.get("Citations:"):
            insert_value(output, "creditText", credit_text, extend=True)

        for text in item.get("publications", []):
            insert_value(output, "citedBy", publication(text))

        if license := item.get("Restrictions On Use:"):
            insert_value(output, "license", license)

        # References with a PubMed id go to `pmids`; the hub's citations stage builds those citations.
        pmids = []
        for text in item.get("references", []):
            if text := re.sub(r"^\d+\.\s*", "", text):
                if found := PMID_RE.findall(text):
                    pmids += [pmid for pmid in found if pmid not in pmids]
                else:
                    insert_value(output, "citation", publication(text))
        if pmids:
            output["pmids"] = ",".join(pmids)

        for link in item.get("links", []):
            if not (match := NCBI_RECORD_RE.search(link["url"])):
                continue
            link_url = re.sub(r"^http://", "https://", link["url"])
            if match[1]:
                insert_value(output, "sameAs", link_url)
            else:
                related = {"@type": "CreativeWork", "url": link_url}
                if ACCESSION_RE.fullmatch(link["text"]):
                    related["identifier"] = link["text"]
                insert_value(output, "isRelatedTo", related)

        if description := item.get("Description:"):
            insert_value(output, "description", description, extend=True)

        if sample_state := item.get("Material Provided:"):
            insert_value(output, "sampleState", sample_state, extend=True)

        if name := item.get("Manufacturer:"):
            insert_value(output, "author", {"@type": "Organization", "name": name})

        if description := item.get("Product Description:"):
            insert_value(output, "description", description, extend=True)

        if sample_process := item.get("Packing/Storage:"):
            insert_value(output, "sampleProcess", sample_process)

        if experimental_purpose := item.get("Functional Activity:"):
            insert_value(output, "experimentalPurpose", experimental_purpose)

        if identifiers := item.get("Components:"):
            identifiers = identifiers.split(",")
            identifiers = [id.strip() for id in identifiers if id.strip()]
            output["hasPart"] = [{"@type": "CreativeWork", "identifier": id} for id in identifiers]

        if description := item.get("Additional Information:"):
            insert_value(output, "description", description, extend=True)

        if description := item.get("Ownership statement:"):
            usage_info = output.setdefault("usageInfo", {"@type": "CreativeWork"})
            insert_value(usage_info, "description", description, extend=True)

        if additional_property := item.get("Insert Size:"):
            insert_value(output, "additionalProperty", {"@type": "PropertyValue", "name": "Insert Size", "value": additional_property})

        if not "Organism:" in item and "Taxonomy:" in item:
            name = item.get("Taxonomy:")
            insert_value(output, "species", {"@type": "DefinedTerm", "name": name})

        if additional_property := item.get("Growth Conditions:"):
            insert_value(output, "additionalProperty", {"@type": "PropertyValue", "name": "Growth Conditions", "value": additional_property})

        if additional_property := item.get("Safety Precautions:"):
            insert_value(output, "additionalProperty", {"@type": "PropertyValue", "name": "Safety Precautions", "value": additional_property})

        if additional_property := item.get("Thawing and Growth:"):
            insert_value(output, "additionalProperty", {"@type": "PropertyValue", "name": "Thawing and Growth", "value": additional_property})

        if description := item.get("Patents or other restrictions:"):
            usage_info = output.setdefault("usageInfo", {"@type": "CreativeWork"})
            insert_value(usage_info, "description", description, extend=True)

        if description := item.get("Disclaimers:"):
            usage_info = output.setdefault("usageInfo", {"@type": "CreativeWork"})
            insert_value(usage_info, "description", description, extend=True)

        if additional_property := item.get("SubTaxon:"):
            insert_value(output.setdefault("species", {}), "additionalProperty", {"@type": "PropertyValue", "name": "SubTaxon", "value": additional_property})

        if description := item.get("Additional Notes:"):
            insert_value(output, "description", description, extend=True)

        if additional_property := item.get("Reconstitution:"):
            insert_value(output, "additionalProperty", {"@type": "PropertyValue", "name": "Reconstitution", "value": additional_property})

        if sample_state := item.get("Solubility:"):
            insert_value(output, "sampleState", sample_state, extend=True)

        if sample_state := item.get("Storage of Reconstituted Peptides:"):
            insert_value(output, "sampleState", sample_state, extend=True)

        if additional_property := item.get("Sequence:"):
            insert_value(output, "additionalProperty", {"@type": "PropertyValue", "name": "Sequence", "value": additional_property})

        return output

