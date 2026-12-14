import datetime
import json
import logging
import re

import requests
import xmltodict

logger = logging.getLogger("clinepidb-logger")

STUDY_URL = "https://clinepidb.org/ce/app/record/dataset/"
WDK_ATTRIBUTES = [
    "dataset_id",
    "eda_study_id",
    "study_access",
    "disease",
    "sex",
    "Sample_Type",
    "Study_Type",
    "Study_Design",
    "HH_count",
    "Variable_count",
    "approved",
    "Part_count",
    "percent_approved",
    "total",
    "total_number",
    "Obser_count",
    "Samp_count",
    "Country",
    "Years",
    "AdditionalData",
    "WHO",
    "ProjectName",
    "contact",
    "institution",
    "description",
    "eupath_release",
    "summary",
    "Age",
    "short_attribution",
    "policy_url",
]
WDK_TABLES = [
    "StudyCharacteristicTable",
    "Publications",
    "DownloadVersion",
    "Contacts",
    "AccessRequestStats",
    "HyperLinks",
    "AssociatedDatasets",
]
# "Reproductive, maternal, newborn, child and adolescent health" is one WHO subdomain.
_WHO_SEPARATOR = re.compile(r",\s*(?=[A-Z])")
# Age ranges such as "0 - 18 months", "0-28 days", "0 - 2,680 days", "0.5 - 72 years".
_AGE_RANGE = re.compile(r"^\s*(\d[\d,]*(?:\.\d+)?)\s*-\s*(\d[\d,]*(?:\.\d+)?)\s*([A-Za-z]+)\s*$")
_TAG = re.compile(r"<[^>]+>")


def _strip_tags(value):
    return _TAG.sub("", value).strip() if isinstance(value, str) else value


def _coerce_number(text):
    number = float(text.replace(",", ""))
    return int(number) if number.is_integer() else number


def _developmental_stage(age):
    match = _AGE_RANGE.match(age)
    if not match:
        return {"@type": "DefinedTerm", "name": age}
    low, high, unit = match.groups()
    return {
        "@type": "QuantitativeValue",
        "name": age,
        "minValue": _coerce_number(low),
        "maxValue": _coerce_number(high),
        "unitText": unit,
    }


def _looks_like_url(value):
    return isinstance(value, str) and value.startswith(("http://", "https://"))


def _split_csv(value):
    if value in (None, ""):
        return []
    if isinstance(value, (list, tuple, set)):
        parts = []
        for entry in value:
            parts.extend(_split_csv(entry))
        return parts
    if not isinstance(value, str):
        value = str(value)
    return [part.strip().removeprefix("and ") for part in value.split(",") if part and part.strip()]


def _coerce_int(value):
    if value in (None, ""):
        return None
    if isinstance(value, bool):
        return None
    if isinstance(value, int):
        return value
    if isinstance(value, float):
        return int(value)
    if not isinstance(value, str):
        value = str(value)
    text = value.strip()
    if not text or text.upper() in {"N/A", "NA", "NONE", "NULL"}:
        return None
    text = text.replace(",", "")
    try:
        return int(float(text))
    except Exception:
        return None


def _add_sample_quantity(sample, raw_value, unit_text, unit_code=None):
    value = _coerce_int(raw_value)
    if value is None:
        return
    entry = {"@type": "QuantitativeValue", "value": value, "unitText": unit_text}
    if unit_code:
        entry["unitCode"] = unit_code
    sample.setdefault("sampleQuantity", []).append(entry)


def get_variableMeasured(entity):
    variableMeasured = []
    # Skip entities with displayName "Sample"
    if entity.get("displayName") == "Sample":
        return variableMeasured

    # Collect variables; "category" entries are grouping nodes in the variable tree
    variables = entity.get("variables", [])
    for variable in variables:
        displayName = variable.get("displayName")
        if displayName and variable.get("type") != "category":
            term = {"@type": "DefinedTerm", "name": displayName}
            if variable.get("id"):
                term["identifier"] = variable["id"]
            if variable.get("definition"):
                term["description"] = variable["definition"]
            variableMeasured.append(term)

    # Recursively traverse child entities
    children = entity.get("children", [])
    for child in children:
        variableMeasured.extend(get_variableMeasured(child))

    return variableMeasured


def record_generator():
    logger.info("record generator function started")
    xml_url = "https://clinepidb.org/ce/sitemap-SitemapDatasets.xml"
    sitemap_request = requests.get(xml_url)
    dict_data = xmltodict.parse(sitemap_request.content)
    data_urls = [hit["loc"] for hit in dict_data["urlset"]["url"]]
    study_ids = {url.split("/")[-1] for url in data_urls}
    logger.info("%s datasets found" % len(data_urls))
    cond_acc_dict = {
        "public": "Open",
        "protected": "Restricted",
        "controlled": "Closed",
        "prerelease": "Embargoed",
    }

    for url in data_urls:
        dataset_id = url.split("/")[-1]

        headers = {
            "Accept": "*/*",
            "Accept-Language": "en-US,en;q=0.9",
            "Cache-Control": "no-cache",
            "Connection": "keep-alive",
            "Origin": "https://clinepidb.org",
            "Pragma": "no-cache",
            "Referer": "https://clinepidb.org/ce/app/workspace/analyses/%s/new/details" % dataset_id,
            "content-type": "application/json",
        }

        data = json.dumps(
            {
                "attributes": WDK_ATTRIBUTES,
                "primaryKey": [{"name": "dataset_id", "value": dataset_id}],
                "tables": WDK_TABLES,
            }
        )

        response = requests.post(
            "https://clinepidb.org/ce/service/record-types/dataset/records", headers=headers, data=data
        )
        record = response.json()

        # set initial available values
        record["identifier"] = record["id"][0].pop("value")
        record["name"] = _strip_tags(record.pop("displayName"))

        url = "https://clinepidb.org/ce/app/record/dataset/" + record["identifier"]

        # add keys
        record.update(
            {
                "_id": "clinepidb_" + record["identifier"],
                "@type": "Dataset",
                "includedInDataCatalog": {
                    "@type": "DataCatalog",
                    "name": "Clinical Epidemiology Database (ClinEpiDB)",
                    "url": "https://clinepidb.org/ce/app/",
                    "versionDate": datetime.date.today().isoformat(),
                    "archivedAt": url,
                },
                "url": url,
            }
        )

        try:
            # attributes
            measurement_technique = record["attributes"].pop("Study_Design")
            if measurement_technique:
                record["measurementTechnique"] = {"@type": "DefinedTerm", "name": measurement_technique}
            description_parts = [record["attributes"].pop("description"), record["attributes"].pop("summary")]
            record["description"] = "\n".join(part for part in description_parts if part)
            keywords = []
            if record["attributes"].get("WHO"):
                keywords += _WHO_SEPARATOR.split(record["attributes"].pop("WHO"))
            if record["attributes"].get("Study_Type"):
                keywords += record["attributes"].pop("Study_Type").split(",")
            keywords = [keyword.strip() for keyword in keywords if keyword.strip()]
            if keywords:
                record["keywords"] = keywords
            if countries := _split_csv(record["attributes"].pop("Country")):
                record["spatialCoverage"] = [{"@type": "AdministrativeArea", "name": country} for country in countries]

            record["conditionsOfAccess"] = cond_acc_dict[record["attributes"]["study_access"].lower()]

            # "2011, 2012, 2013" or a range, "2021 - 2022"
            years = [
                year
                for part in _split_csv(record["attributes"].pop("Years"))
                for year in re.split(r"\s*[-–]\s*", part)
                if year
            ]
            if years:
                record["temporalCoverage"] = {"@type": "TemporalInterval", "startDate": years[0], "endDate": years[-1]}

            if diseases := _split_csv(record["attributes"].pop("disease")):
                record["healthCondition"] = [{"@type": "DefinedTerm", "name": disease} for disease in diseases]

            if credit_text := record["attributes"].get("short_attribution"):
                record["creditText"] = credit_text
            if policy_url := record["attributes"].get("policy_url"):
                if not _looks_like_url(policy_url):
                    # "/static-content/…", or on one study "app/static-content/…"
                    policy_url = "https://clinepidb.org/ce/app/" + policy_url.lstrip("/").removeprefix("app/")
                record["usageInfo"] = {"@type": "CreativeWork", "url": policy_url}

            sample = {"@type": "Sample", "sampleType": []}

            # Sample_Type is often a comma-separated list (e.g. "Blood sample, Urine sample")
            sample_type_parts = _split_csv(record["attributes"].get("Sample_Type"))
            if sample_type_parts:
                normalized = []
                seen = set()
                for part in sample_type_parts:
                    key = part.casefold()
                    if key in seen:
                        continue
                    seen.add(key)
                    normalized.append({"@type": "DefinedTerm", "name": part})
                # Skip sentinel values like "No samples" while still keeping the base Study Subject term
                normalized = [
                    hit
                    for hit in normalized
                    if hit.get("name", "").casefold() not in {"no samples", "no sample"}
                ]
                if normalized:
                    sample["sampleType"].extend(normalized)

            sex_parts = _split_csv(record["attributes"].get("sex"))
            if sex_parts:
                sample["sex"] = sex_parts[0] if len(sex_parts) == 1 else sorted(set(sex_parts))

            if age := record["attributes"].get("Age"):
                sample["developmentalStage"] = _developmental_stage(age)

            # If participant metadata exists, tag sampleType with Clinical Study Participants.
            part_count = record["attributes"].get("Part_count")
            if part_count not in (None, ""):
                sample["sampleType"].append(
                    {
                        "@type": "DefinedTerm",
                        "name": "Study Subject",
                        "url": "http://purl.obolibrary.org/obo/NCIT_C41189",
                        "inDefinedTermSet": "NCIT",
                        "termCode": "NCIT_C41189",
                    }
                )

            hh_count = record["attributes"].get("HH_count")
            obser_count = record["attributes"].get("Obser_count")
            samp_count = record["attributes"].get("Samp_count")

            _add_sample_quantity(
                sample,
                hh_count,
                unit_text="Households",
                unit_code="http://purl.obolibrary.org/obo/NCIT_C41194",
            )
            _add_sample_quantity(
                sample,
                obser_count,
                unit_text="Observations",
                unit_code="http://purl.obolibrary.org/obo/NCIT_C93430",
            )
            _add_sample_quantity(sample, samp_count, unit_text="Samples")
            _add_sample_quantity(
                sample,
                part_count,
                unit_text="Study Subjects",
                unit_code="http://purl.obolibrary.org/obo/NCIT_C41189",
            )
            # if sampleType is empty pop it
            if not sample["sampleType"]:
                sample.pop("sampleType")
            record["sample"] = sample

            # tables.Publications -- helper function to create citations
            pmid_list = [hit.pop("pmid") for hit in record["tables"]["Publications"]]

            if pmid_list:
                if len(pmid_list) == 1:
                    record["pmids"] = pmid_list[0]
                else:
                    record["pmids"] = ",".join(pmid_list)

            # tables.DownloadVersion; release_date is like "2023-MAR-15"
            distr_dic = {
                datetime.datetime.strptime(hit["release_date"], "%Y-%b-%d").date().isoformat(): hit
                for hit in record["tables"]["DownloadVersion"]
            }
            release_dates = sorted(distr_dic)
            if release_dates:
                # Version 1 is the first site release listing the study; Prerelease data are still unreleased
                if record["attributes"]["study_access"].lower() != "prerelease":
                    record["datePublished"] = release_dates[0]
                recent_date = release_dates[-1]
                record["distribution"] = {
                    "@type": "DataDownload",
                    "dateModified": recent_date,
                    "name": distr_dic[recent_date].pop("dataset_name"),
                }

            # tables.Contacts -- multiple
            record["author"] = [
                {
                    "@type": "Person",
                    "name": hit["contact_name"],
                    "affiliation": {"@type": "Organization", "name": hit["affiliation"]},
                }
                for hit in record["tables"]["Contacts"]
            ]

            # tables.HyperLinks
            hl_list = []
            for dict_ in record["tables"]["HyperLinks"]:
                hl_url = dict_["hyper_link"].pop("url")
                if "NCT" in hl_url:
                    hl = {"@type": "CreativeWork", "identifier": hl_url.split("/")[-1], "url": hl_url}
                else:
                    hl = {"@type": "CreativeWork", "url": hl_url}
                if dict_.get("text"):
                    hl["name"] = dict_["text"]
                hl_list.append(hl)

            if hl_list:
                record["isBasedOn"] = hl_list

            # tables.AssociatedDatasets: other ClinEpiDB studies sharing a publication; keep current, distinct ones
            related = {}
            for hit in record["tables"]["AssociatedDatasets"]:
                related_id = hit.get("associated_dataset_id")
                if related_id in study_ids and related_id not in related:
                    related[related_id] = {"@type": "Dataset", "identifier": related_id, "url": STUDY_URL + related_id}
                    if hit.get("display_name"):
                        related[related_id]["name"] = _strip_tags(hit["display_name"])
            if related:
                record["isRelatedTo"] = list(related.values())

            # Get variableMeasured
            eda_study_id = record["attributes"]["eda_study_id"]
            study_url = "https://clinepidb.org/eda/studies/%s" % eda_study_id
            cookies = {
                "Authorization": "eyJhbGciOiJFUzUxMiJ9.eyJzdWIiOiIxMTY1MjQyMjIzIiwiaXNfZ3Vlc3QiOnRydWUsImlzcyI6Imh0dHBzOi8vZXVwYXRoZGIub3JnL29hdXRoIiwiYXVkIjoiYXBpQ29tcG9uZW50U2l0ZSIsImF6cCI6ImFwaUNvbXBvbmVudFNpdGUiLCJhdXRoX3RpbWUiOjE3MzI1NTUyOTksImlhdCI6MTczMjU1NTI5OSwiZXhwIjoxODI3MTYzMjk5fQ.AVyvEqT-DWNiMlsjyRZ1KsG3KXELjc6y3PGMpRVJdre0ODsI9tVRn6UEzT2MKhJjKzo1FHYADVDe-SJUc-T6vmy6APn-1JsAitDe0MvbgenWwBoGYgXNx7T8pQ9uosJmyGBE9-yDq4Jmrk87WEsYUylQ2nHQD6fM022jRXVMG_GS7Hk1"
            }
            study_response = requests.get(study_url, headers=headers, cookies=cookies)
            study_data = study_response.json()
            variableMeasured = get_variableMeasured(study_data["study"]["rootEntity"])
            record["variableMeasured"] = variableMeasured

        except Exception as e:
            logger.error("identifier:" + record["identifier"] + ": " + str(e))

        # Remove excess data
        record.pop("attributes")
        record.pop("tables")
        record.pop("id")
        record.pop("recordClassName")
        record.pop("tableErrors")

        yield record
