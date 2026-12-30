# Define your item pipelines here
#
# Don't forget to add your pipeline to the ITEM_PIPELINES setting
# See: https://docs.scrapy.org/en/latest/topics/item-pipeline.html


# useful for handling different item types with a single interface
# mapping https://docs.google.com/spreadsheets/d/19hQf4sQ6ZLwvt8ADYyvooYrqmQCsxh386kYnycX3xmg/edit#gid=0

import datetime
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

# NCBI taxon ids for organism names the hub would resolve to another taxon:
# "SARS-Related Coronavirus 2" is SARS-CoV-2, but the hub reads it as NCBI's
# "SARS-related coronavirus" species followed by a qualifier, "2".
ORGANISM_TAXA = {
    "sars-related coronavirus 2": "2697049",
}

# "Organism:" values that name no organism. MPN is the compound NR-4016.
NOT_ORGANISMS = {"chemical", "mpn"}


def species_term(name):
    """DefinedTerm for an "Organism:" or "Taxonomy:" name, with its taxon id when ORGANISM_TAXA has one."""
    term = {"@type": "DefinedTerm", "name": name}
    if taxon_id := ORGANISM_TAXA.get(name.strip().casefold()):
        term["identifier"] = taxon_id
    return term


def is_chemical(organism, title):
    """True when "Organism:" holds a compound: BEI titles these "Chemical, Maraviroc" or "Ritonavir, Chemical"."""
    return organism.strip().casefold() in NOT_ORGANISMS or title.strip().casefold().endswith(", chemical")


def storage_temperature(text):
    """QuantitativeValue for "Store at:"; numbers only for "N°C" and "N°C or colder"."""
    temperature = {"@type": "QuantitativeValue", "name": text}
    if match := re.fullmatch(r"(-?\d+)\s*°C( or colder)?", text):
        temperature.update({"maxValue" if match[2] else "value": int(match[1]), "unitText": "°C"})
    return temperature


def sample_quantity(text):
    """QuantitativeValue for "contains [approximately] N mL/µL" in "Material Provided:"."""
    if match := re.search(r"contains ((?:approximately )?(\d+(?:\.\d+)?) ?(mL|[µμ]L))", text):
        return {"@type": "QuantitativeValue", "name": match[1], "value": float(match[2]), "unitText": match[3]}


def publication(text):
    """Citation object for one citing publication."""
    if match := PMID_RE.search(text):
        return {"@type": "ScholarlyArticle", "citation": text, "pmid": match[1]}
    return {"@type": "CreativeWork", "citation": text}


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
            "additionalType": "BioSample",
            "usageInfo": {
                "@type": "CreativeWork",
                "name": "BEI Resources Material Transfer Agreement",
                "url": "https://www.beiresources.org/Register/RegistrationForms.aspx",
            },
        }

        if name := item.get("category"):
            insert_value(output, "sampleType", {"@type": "DefinedTerm", "name": name})

        if links := item.get("ncbi_links"):
            output["isRelatedTo"] = [
                {"@type": "CreativeWork", "identifier": accession, "url": url} for url, accession in links.items()
            ]

        if (name := item.get("Organism:")) and not is_chemical(name, item.get("title", "")):
            insert_value(output, "species", species_term(name))

        # Page title is the catalog number followed by the product title.
        if name := re.sub(rf"^{re.escape(_id)}\s*", "", item.get("title", ""), flags=re.I):
            insert_value(output, "name", name)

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


        if name := item.get("Store at:"):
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

        if credit_text := item.get("References:"):
            insert_value(output, "creditText", credit_text, extend=True)

        if description := item.get("Description:"):
            insert_value(output, "description", description, extend=True)

        if sample_state := item.get("Material Provided:"):
            insert_value(output, "sampleState", sample_state, extend=True)
            if quantity := sample_quantity(sample_state):
                insert_value(output, "sampleQuantity", quantity)

        if name := item.get("Manufacturer:"):
            insert_value(output, "author", {"@type": "Organization", "name": name})

        if description := item.get("Product Description:"):
            insert_value(output, "description", description, extend=True)

        if sample_process := item.get("Packing/Storage:"):
            insert_value(output, "sampleProcess", sample_process)

        if experimental_purpose := item.get("Functional Activity:"):
            insert_value(output, "experimentalPurpose", experimental_purpose)

        if citation := item.get("References:"):
            insert_value(output, "isBasedOn", {"@type": "CreativeWork", "citation": citation})

        if identifiers := item.get("Components:"):
            identifiers = identifiers.split(",")
            identifiers = [id.strip() for id in identifiers if id.strip()]
            output["hasPart"] = [{"@type": "CreativeWork", "identifier": id} for id in identifiers]

        if description := item.get("Additional Information:"):
            insert_value(output, "description", description, extend=True)

        for label in ("Ownership statement:", "Patents or other restrictions:", "Disclaimers:"):
            if description := item.get(label):
                insert_value(output["usageInfo"], "description", description, extend=True)

        if additional_property := item.get("Insert Size:"):
            insert_value(output, "additionalProperty", {"@type": "PropertyValue", "name": "Insert Size", "value": additional_property})

        if not "Organism:" in item and "Taxonomy:" in item:
            name = item.get("Taxonomy:")
            insert_value(output, "species", species_term(name))

        if additional_property := item.get("Growth Conditions:"):
            insert_value(output, "additionalProperty", {"@type": "PropertyValue", "name": "Growth Conditions", "value": additional_property})

        if additional_property := item.get("Safety Precautions:"):
            insert_value(output, "additionalProperty", {"@type": "PropertyValue", "name": "Safety Precautions", "value": additional_property})

        if additional_property := item.get("Thawing and Growth:"):
            insert_value(output, "additionalProperty", {"@type": "PropertyValue", "name": "Thawing and Growth", "value": additional_property})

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

