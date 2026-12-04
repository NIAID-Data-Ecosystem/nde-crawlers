import contextlib
import datetime
import json
import logging
import re

import requests
import xmltodict

logger = logging.getLogger("clinepidb-logger")


_NCIT_LABEL_CACHE = {}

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
    "email",
    "summary",
    "Age",
    "short_attribution",
    "policy_url",
    "bulk_download_url",
]
WDK_TABLES = [
    "StudyCharacteristicTable",
    "Publications",
    "DownloadVersion",
    "Contacts",
    "AccessRequestStats",
    "AccessRequest",
    "HyperLinks",
    "AssociatedDatasets",
]
# "Reproductive, maternal, newborn, child and adolescent health" is one WHO subdomain.
_WHO_SEPARATOR = re.compile(r",\s*(?=[A-Z])")
# Age ranges such as "0 - 18 months", "0-28 days", "0 - 2,680 days", "0.5 - 72 years".
_AGE_RANGE = re.compile(r"^\s*(\d[\d,]*(?:\.\d+)?)\s*-\s*(\d[\d,]*(?:\.\d+)?)\s*([A-Za-z]+)\s*$")
_NCT_ID = re.compile(r"NCT\d{8}")
_ANCHOR = re.compile(r"""<a\s[^>]*href=['"]([^'"]+)['"][^>]*>(.*?)</a>""", re.IGNORECASE | re.DOTALL)
_TAG = re.compile(r"<[^>]+>")


@contextlib.contextmanager
def _logged(identifier, section):
    """Log and swallow an exception so one failing section leaves the rest of the record intact."""
    try:
        yield
    except Exception as e:
        logger.error("identifier:%s: %s: %s", identifier, section, e)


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


def _ncit_code_from_obo_purl(url):
    if not _looks_like_url(url):
        return None
    token = url.strip().rstrip("/").split("/")[-1]
    match = re.search(r"NCIT_C(\d+)$", token, flags=re.IGNORECASE)
    if not match:
        return None
    return "C" + match.group(1)


def _resolve_ncit_label_from_obo_purl(url):
    if not _looks_like_url(url):
        return None
    if url in _NCIT_LABEL_CACHE:
        return _NCIT_LABEL_CACHE[url]

    code = _ncit_code_from_obo_purl(url)
    if not code:
        _NCIT_LABEL_CACHE[url] = None
        return None

    try:
        resp = requests.get(
            f"https://api-evsrest.nci.nih.gov/api/v1/concept/ncit/{code}",
            timeout=10,
        )
        if resp.status_code != 200:
            _NCIT_LABEL_CACHE[url] = None
            return None
        payload = resp.json() if resp.content else {}
        label = payload.get("name")
        if isinstance(label, str) and label.strip():
            _NCIT_LABEL_CACHE[url] = label.strip()
            return _NCIT_LABEL_CACHE[url]
    except Exception:
        pass

    _NCIT_LABEL_CACHE[url] = None
    return None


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
    return [part.strip() for part in value.split(",") if part and part.strip()]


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


def _get_study_characteristic_value(record, key):
    try:
        table = record.get("tables", {}).get("StudyCharacteristicTable")
        if isinstance(table, list) and table:
            return table[0].get(key)
    except Exception:
        return None
    return None


def _add_sample_quantity(sample, raw_value, unit_text, unit_code=None):
    value = _coerce_int(raw_value)
    if value is None:
        return

    resolved_unit_text = unit_text
    # If unitText is actually an NCIT URL, resolve it to the preferred label.
    if _looks_like_url(unit_text):
        resolved = _resolve_ncit_label_from_obo_purl(unit_text)
        if resolved:
            resolved_unit_text = resolved
        if unit_code is None:
            unit_code = unit_text
    # Fallback: if unitCode is an NCIT URL and unitText is missing/URL-like, resolve from unitCode.
    elif _looks_like_url(unit_code) and (unit_text in (None, "") or _looks_like_url(unit_text)):
        resolved = _resolve_ncit_label_from_obo_purl(unit_code)
        if resolved:
            resolved_unit_text = resolved

    if unit_text == "Clinical Study Participants":
        entry = {"@type": "QuantitativeValue", "value": value, "unitText": "Study Subjects", "unitCode": "http://purl.obolibrary.org/obo/NCIT_C41189"}
    else:
        entry = {"@type": "QuantitativeValue", "value": value, "unitText": resolved_unit_text}
        if unit_code:
            entry["unitCode"] = unit_code

    existing = sample.get("sampleQuantity")
    if existing is None:
        sample["sampleQuantity"] = [entry]
        return
    if isinstance(existing, dict):
        sample["sampleQuantity"] = [existing]
        existing = sample["sampleQuantity"]
    if isinstance(existing, list) and entry not in existing:
        existing.append(entry)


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

        with _logged(record["identifier"], "attributes"):
            # attributes
            measurement_technique = record["attributes"].pop("Study_Design")
            if measurement_technique:
                record["measurementTechnique"] = {"@type": "DefinedTerm", "name": measurement_technique}
            description_parts = [record["attributes"].pop("description"), record["attributes"].pop("summary")]
            record["description"] = "\n".join(part for part in description_parts if part)
            keywords = []
            if record["attributes"].get("WHO"):
                keywords += _WHO_SEPARATOR.split(record["attributes"].pop("WHO"))
            # clinepidb removed Participant_Type from attributes
            # record["keywords"] += record["attributes"].pop("Participant_Type")
            # record["keywords"] += record["attributes"].pop("Study_Type")
            if record["attributes"].get("Study_Type"):
                keywords += record["attributes"].pop("Study_Type").split(",")
            keywords = [keyword.strip() for keyword in keywords if keyword.strip()]
            if keywords:
                record["keywords"] = keywords
            countries = [re.sub(r"^and\s+", "", country) for country in _split_csv(record["attributes"].pop("Country"))]
            if countries:
                record["spatialCoverage"] = [
                    {"@type": "AdministrativeArea", "name": country, "administrativeType": "country"}
                    for country in countries
                ]

            ##version_date =  record['attributes'].pop('eupath_release').split(",")[0]
            # iso_version_date = datetime.datetime.strptime(version_date, "%Y-%m-%d").date().isoformat()
            # record['version'] = {str( record['attributes'].pop('eupath_release'))}

            study_access = record["attributes"]["study_access"]
            if cond_acc := cond_acc_dict.get((study_access or "").lower()):
                record["conditionsOfAccess"] = cond_acc
            else:
                logger.warning("identifier:%s: unmapped study_access %r", record["identifier"], study_access)

            years = _split_csv(record["attributes"].pop("Years") or _get_study_characteristic_value(record, "Years"))
            if years:
                record["temporalCoverage"] = {"@type": "TemporalInterval", "startDate": years[0], "endDate": years[-1]}

            # tables.StudyCharacteriticTable -- get these variables if the variables above are missing
            health_cond = record["attributes"].pop("disease") or _get_study_characteristic_value(record, "disease")
            if diseases := _split_csv(health_cond):
                record["healthCondition"] = [{"@type": "DefinedTerm", "name": disease} for disease in diseases]

            if credit_text := record["attributes"].get("short_attribution"):
                record["creditText"] = credit_text
            if policy_url := record["attributes"].get("policy_url"):
                if not _looks_like_url(policy_url):
                    policy_url = "https://clinepidb.org/ce/app" + policy_url
                record["usageInfo"] = {"@type": "CreativeWork", "url": policy_url}

        with _logged(record["identifier"], "sample"):
            # # Sample metadata (minimal Sample object inside Dataset)
            # base_sample_type = {
            #     "@type": "DefinedTerm",
            #     "name": "Study Subject",
            #     "url": "http://purl.obolibrary.org/obo/NCIT_C41189",
            #     "inDefinedTermSet": "NCIT",
            #     "termCode": "NCIT_C41189",
            # }
            sample = {"@type": "Sample", "sampleType": []}

            # Sample_Type is often a comma-separated list (e.g. "Blood sample, Urine sample")
            sample_type_raw = _get_study_characteristic_value(record, "Sample_Type") or record.get("attributes", {}).get(
                "Sample_Type"
            )
            sample_type_parts = _split_csv(sample_type_raw)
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

            sex_value = record.get("attributes", {}).get("sex") or _get_study_characteristic_value(record, "sex")
            sex_parts = _split_csv(sex_value)
            if sex_parts:
                sample["sex"] = sex_parts[0] if len(sex_parts) == 1 else sorted(set(sex_parts))

            age = record.get("attributes", {}).get("Age") or _get_study_characteristic_value(record, "Age")
            if age:
                sample["developmentalStage"] = _developmental_stage(age)

            # If participant metadata exists, tag sampleType with Clinical Study Participants.
            table_part_count = _get_study_characteristic_value(record, "Part_count")
            if table_part_count not in (None, ""):
                clinical_participants_term = {
                    "@type": "DefinedTerm",
                    "name": "Study Subject",
                    "url": "http://purl.obolibrary.org/obo/NCIT_C41189",
                    "inDefinedTermSet": "NCIT",
                    "termCode": "NCIT_C41189",
                }
                existing_types = sample.get("sampleType")
                if isinstance(existing_types, list):
                    existing_keys = {
                        (t.get("name", "").casefold(), t.get("termCode"), t.get("url"))
                        for t in existing_types
                        if isinstance(t, dict)
                    }
                    key = (
                        clinical_participants_term.get("name", "").casefold(),
                        clinical_participants_term.get("termCode"),
                        clinical_participants_term.get("url"),
                    )
                    if key not in existing_keys:
                        existing_types.append(clinical_participants_term)

            hh_count = record.get("attributes", {}).get("HH_count") or _get_study_characteristic_value(record, "HH_count")
            obser_count = record.get("attributes", {}).get("Obser_count") or _get_study_characteristic_value(record, "Obser_count")
            samp_count = record.get("attributes", {}).get("Samp_count") or _get_study_characteristic_value(record, "Samp_count")
            part_count = record.get("attributes", {}).get("Part_count") or table_part_count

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
                unit_text="Clinical Study Participants",
                unit_code="http://purl.obolibrary.org/obo/NCIT_C70668",
            )
            # if sampleType is empty pop it
            if not sample["sampleType"]:
                sample.pop("sampleType")
            record["sample"] = sample

        with _logged(record["identifier"], "Publications"):
            # tables.Publications -- helper function to create citations
            pmid_list = [hit.pop("pmid") for hit in record["tables"]["Publications"]]

            if pmid_list:
                if len(pmid_list) == 1:
                    record["pmids"] = pmid_list[0]
                else:
                    record["pmids"] = ",".join(pmid_list)

        with _logged(record["identifier"], "DownloadVersion"):
            # tables.DowloadVersion
            date_dict = {
                "JAN": "01",
                "FEB": "02",
                "MAR": "03",
                "APR": "04",
                "MAY": "05",
                "JUN": "06",
                "JUL": "07",
                "AUG": "08",
                "SEP": "09",
                "OCT": "10",
                "NOV": "11",
                "DEC": "12",
            }
            distr_dic = {}
            recent_date = None
            for hit in record["tables"]["DownloadVersion"]:
                date = hit["release_date"]
                month = date.split("-")[1]
                if month in date_dict.keys():
                    new_date = date.split("-")[0] + "-" + date_dict[month] + "-" + date.split("-")[2]
                    distr_dic[new_date] = hit
            release_dates = sorted(
                [datetime.datetime.strptime(date, "%Y-%m-%d").date().isoformat() for date in distr_dic]
            )
            if release_dates:
                # first release (Version 1) and latest release
                record["datePublished"] = release_dates[0]
                recent_date = release_dates[-1]
                record["distribution"] = {
                    "@type": "DataDownload",
                    "dateModified": recent_date,
                    "name": distr_dic[recent_date].pop("dataset_name"),
                }
                if download_url := (record["attributes"].get("bulk_download_url") or {}).get("url"):
                    record["distribution"]["contentUrl"] = "https://clinepidb.org" + download_url

        with _logged(record["identifier"], "Contacts"):
            # tables.Contacts -- multiple
            record["author"] = [
                {
                    "@type": "Person",
                    "name": hit["contact_name"],
                    "affiliation": {"@type": "Organization", "name": hit["affiliation"]},
                }
                for hit in record["tables"]["Contacts"]
            ]

        with _logged(record["identifier"], "HyperLinks"):
            # tables.HyperLinks
            hl_list = []
            nct_ids = []
            for dict_ in record["tables"]["HyperLinks"]:
                # TODO DO WE NEED TO CAPTURE THE URL?
                # url_ = dict_.pop("url")
                dict_.pop("url")
                hl_url = dict_["hyper_link"].pop("url")
                if "NCT" in hl_url:
                    hl = {"@type": "CreativeWork", "identifier": hl_url.split("/")[-1], "url": hl_url}
                else:
                    hl = {"@type": "CreativeWork", "url": hl_url}
                if dict_.get("text"):
                    hl["name"] = dict_["text"]
                hl_list.append(hl)
                nct_ids += _NCT_ID.findall(hl_url)

            if hl_list:
                record["isBasedOn"] = hl_list
            nct_ids = list(dict.fromkeys(nct_ids))
            if nct_ids:
                record["nctid"] = nct_ids[0] if len(nct_ids) == 1 else nct_ids

        with _logged(record["identifier"], "isRelatedTo"):
            # tables.AssociatedDatasets: other ClinEpiDB studies sharing a publication; keep current, distinct ones
            related = {}
            for hit in record["tables"]["AssociatedDatasets"]:
                related_id = hit.get("associated_dataset_id")
                if related_id in study_ids and related_id != record["identifier"] and related_id not in related:
                    related[related_id] = {"@type": "Dataset", "identifier": related_id, "url": STUDY_URL + related_id}
                    if hit.get("display_name"):
                        related[related_id]["name"] = _strip_tags(hit["display_name"])
            # attributes.AdditionalData: HTML links to related data on other sites
            for href, text in _ANCHOR.findall(record["attributes"].get("AdditionalData") or ""):
                if href not in related:
                    related[href] = {"@type": "CreativeWork", "url": href}
                    if _strip_tags(text):
                        related[href]["name"] = _strip_tags(text)
            if related:
                record["isRelatedTo"] = list(related.values())

        with _logged(record["identifier"], "variableMeasured"):
            # Get variableMeasured
            eda_study_id = record["attributes"]["eda_study_id"]
            study_url = "https://clinepidb.org/eda/studies/%s" % eda_study_id
            cookies = {
                "Authorization": "eyJhbGciOiJFUzUxMiJ9.eyJzdWIiOiIxMTY1MjQyMjIzIiwiaXNfZ3Vlc3QiOnRydWUsImlzcyI6Imh0dHBzOi8vZXVwYXRoZGIub3JnL29hdXRoIiwiYXVkIjoiYXBpQ29tcG9uZW50U2l0ZSIsImF6cCI6ImFwaUNvbXBvbmVudFNpdGUiLCJhdXRoX3RpbWUiOjE3MzI1NTUyOTksImlhdCI6MTczMjU1NTI5OSwiZXhwIjoxODI3MTYzMjk5fQ.AVyvEqT-DWNiMlsjyRZ1KsG3KXELjc6y3PGMpRVJdre0ODsI9tVRn6UEzT2MKhJjKzo1FHYADVDe-SJUc-T6vmy6APn-1JsAitDe0MvbgenWwBoGYgXNx7T8pQ9uosJmyGBE9-yDq4Jmrk87WEsYUylQ2nHQD6fM022jRXVMG_GS7Hk1"
            }
            study_response = requests.get(study_url, headers=headers, cookies=cookies)
            study_data = study_response.json()
            variableMeasured = get_variableMeasured(study_data["study"]["rootEntity"])
            # the same variable can be listed under more than one entity
            variableMeasured = {(term.get("identifier"), term["name"]): term for term in variableMeasured}
            record["variableMeasured"] = list(variableMeasured.values())

        # Remove excess data
        record.pop("attributes")
        record.pop("tables")
        record.pop("id")
        record.pop("recordClassName")
        record.pop("tableErrors")

        yield record
