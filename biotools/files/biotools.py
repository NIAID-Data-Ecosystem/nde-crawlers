import datetime
import logging
import re
import time

import requests

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")


def download_jsondocs():
    logger.info("Retrieving Metadata From API")

    biotoolsapiurl = "https://bio.tools/api/t"
    jsondoclist = []
    payloads = {"format": "json", "page": 1}

    while True:
        response = requests.get(biotoolsapiurl, params=payloads, timeout=20)
        response.raise_for_status()
        data = response.json()

        jsondoclist.extend(data["list"])
        logger.info("Retrieved %d records so far", len(jsondoclist))

        # Get the 'next' page value from the response and update 'payloads'
        biotoolsapipage = data.get("next")
        if not biotoolsapipage:
            break
        else:
            # Extract the next page number from the 'next' query parameter
            next_page = biotoolsapipage.split("=")[-1]
            payloads["page"] = next_page  # Update the page in the payloads

    logger.info("Finished retrieving all records. Total: %d", len(jsondoclist))
    return jsondoclist


# bio.tools types a credit as one of Person, Project, Division, Consortium,
# Institute or Funding agency; everything that is not a Person maps onto
# schema.org Organization.
CREDIT_ENTITY_TYPES = {
    "Person": "Person",
    "Project": "Organization",
    "Division": "Organization",
    "Consortium": "Organization",
    "Institute": "Organization",
    "Organization": "Organization",
    "Funding agency": "Organization",
}
AUTHOR_ROLES = {"Developer", "Primary contact"}
CONTRIBUTOR_ROLES = {"Maintainer", "Provider", "Contributor", "Support", "Documentor"}
ORCID = re.compile(r"\d{4}-\d{4}-\d{4}-\d{3}[\dX]")

DISCUSSION_LINK_TYPES = {"Issue tracker", "Mailing list", "Discussion forum"}

# bio.tools licenses are SPDX identifiers, apart from these terms.
NON_SPDX_LICENSES = {"Proprietary", "Freeware", "Not licensed", "Other"}

# bio.tools maturity → the schema's creativeWorkStatus. An emerging tool is an
# early release, but it is available; a legacy tool is deprecated or superseded.
MATURITY_STATUS = {"Emerging": "Active", "Mature": "Active", "Legacy": "Retired"}


def _as_list(value):
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def _credit_type(credit):
    """Return Person or Organization for a bio.tools credit entry.

    `typeEntity` is optional and bio.tools has entries that omit it, so fall
    back to the identifier that was supplied: an ORCID belongs to a person,
    while GRID, ROR and FundRef only ever identify an organization.
    """
    if entity_type := CREDIT_ENTITY_TYPES.get(credit.get("typeEntity")):
        return entity_type
    if credit.get("orcidid"):
        return "Person"
    if credit.get("gridid") or credit.get("rorid") or credit.get("fundrefid"):
        return "Organization"
    return "Person"


def _credit_identifier(credit):
    """A credit's ORCID iD, or its ROR or GRID id, as one identifier."""
    if orcid := str(credit.get("orcidid") or "").strip():
        match = ORCID.search(orcid)
        return f"https://orcid.org/{match.group()}" if match else orcid
    if rorid := str(credit.get("rorid") or "").strip():
        return rorid if rorid.startswith("http") else f"https://ror.org/{rorid}"
    if gridid := str(credit.get("gridid") or "").strip():
        return gridid
    return None


def _credit_entry(credit):
    """A bio.tools credit as a schema.org Person or Organization."""
    # Credit e-mails are left out, as for the other sources.
    entry = {"@type": _credit_type(credit), "name": credit["name"]}
    if identifier := _credit_identifier(credit):
        entry["identifier"] = identifier
    if url := credit.get("url"):
        entry["url"] = url
    if roles := [role for role in _as_list(credit.get("typeRole")) if role]:
        entry["role"] = ", ".join(dict.fromkeys(roles))
    return entry


def parse():
    count = 0
    logger.info("Parsing biotools metadata")

    jsondoclist = download_jsondocs()
    for tool in jsondoclist:
        count += 1
        logger.info(f"Parsing tool {count} of {len(jsondoclist)}")
        if count % 50 == 0:
            logger.info("Parsed %s tools", count)

        # Initialize the output structure
        output = {
            "@type": "ComputationalTool",
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "bio.tools",
                "url": "https://bio.tools/",
                "versionDate": datetime.date.today().isoformat(),
            },
        }

        # Direct mappings
        if tool_name := tool.get("name"):
            output["name"] = tool_name

        if description := tool.get("description"):
            output["description"] = description

        if homepage := tool.get("homepage"):
            output["mainEntityOfPage"] = homepage

        # Biotools ID needs to be split into identifier and URL
        if biotools_id := tool.get("biotoolsID"):
            if biotools_id.strip():  # Check that biotoolsID is not empty or whitespace
                output["identifier"] = biotools_id
                url = f"https://bio.tools/{biotools_id}"
                output["url"] = url
                output["includedInDataCatalog"]["archivedAt"] = url
                output["_id"] = f"biotools_{biotools_id}"
            else:
                logger.warning("Skipping tool with empty biotoolsID")
                continue
        else:
            logger.warning("Skipping tool without biotoolsID")
            continue

        # Conditional mappings for date fields with formatting
        if addition_date := tool.get("additionDate"):
            output["datePublished"] = addition_date.split("T")[0]
        if last_update := tool.get("lastUpdate"):
            output["dateModified"] = last_update.split("T")[0]

        # Topic and Function mappings
        if topics := tool.get("topic"):
            output["topicCategory"] = [
                {
                    "@type": "DefinedTerm",
                    "url": topic.get("uri"),
                    "identifier": topic.get("uri").split("/")[-1],
                    "name": topic.get("term"),
                    "inDefinedTermSet": "EDAM",
                }
                for topic in topics
                if topic.get("uri") and topic.get("term")
            ]

        if functions := tool.get("function"):
            seen_uris = set()
            output["featureList"] = []
            for func in functions:
                for op in func.get("operation", []):
                    uri = op.get("uri")
                    term = op.get("term")
                    if uri and term and uri not in seen_uris:
                        seen_uris.add(uri)
                        feature = {
                            "@type": "DefinedTerm",
                            "url": uri,
                            "name": term,
                        }
                        if "edamontology" in uri:
                            feature["inDefinedTermSet"] = "EDAM"
                        output["featureList"].append(feature)

        # Credits: funding agencies fund the tool; developers and primary
        # contacts author it; maintainers, providers and the like contribute.
        if credits := tool.get("credit"):
            authors = {}
            contributors = {}
            funders = {}

            for credit in credits:
                if not credit.get("name"):
                    logger.warning(f"Skipping incomplete credit entry without a name: {credit}")
                    continue

                if credit.get("typeEntity") == "Funding agency":
                    # Only the name and links describe the agency; its bio.tools
                    # role ("Contributor") is not a role in the tool.
                    funder = {"@type": "Organization", "name": credit["name"]}
                    if identifier := _credit_identifier(credit):
                        funder["identifier"] = identifier
                    if url := credit.get("url"):
                        funder["url"] = url
                    funders.setdefault(credit["name"], funder)
                    continue

                # A credit without a role is the tool's developer.
                roles = set(_as_list(credit.get("typeRole"))) or {"Developer"}
                if roles & AUTHOR_ROLES:
                    authors.setdefault(credit["name"], _credit_entry(credit))
                elif roles & CONTRIBUTOR_ROLES:
                    contributors.setdefault(credit["name"], _credit_entry(credit))

            if authors:
                output["author"] = list(authors.values())
            if contributors := [entry for name, entry in contributors.items() if name not in authors]:
                output["contributor"] = contributors
            if funders:
                output["funding"] = [{"@type": "MonetaryGrant", "funder": funder} for funder in funders.values()]

        # Publication handling based on type
        if publications := tool.get("publication"):
            for pub in publications:
                # A bio.tools publication is an article whether or not the
                # metadata lookup returns a journal, and it ends up in citation,
                # isBasedOn, citedBy or isBasisFor -- all of which are validated.
                pub_entry = {"@type": "ScholarlyArticle"}

                if doi := pub.get("doi"):
                    pub_entry["doi"] = doi

                if metadata := pub.get("metadata"):
                    if title := metadata.get("title"):
                        pub_entry["name"] = title

                    if date := metadata.get("date"):
                        pub_entry["datePublished"] = date.split("T")[0]

                    if journal := metadata.get("journal"):
                        pub_entry["journalName"] = journal

                    authors = []
                    if metadata.get("authors"):
                        for author in metadata.get("authors", []):
                            if author_name := author.get("name"):
                                authors.append({"@type": "Person", "name": author_name})
                        if authors:
                            pub_entry["author"] = authors

                    if abstract := metadata.get("abstract"):
                        pub_entry["abstract"] = abstract

                if pmid := pub.get("pmid"):
                    pub_entry["pmid"] = pmid

                if pmcid := pub.get("pmcid"):
                    pub_entry["pmcid"] = pmcid

                if version := pub.get("version"):
                    pub_entry["version"] = version

                pub_type = pub.get("type")
                if isinstance(pub_type, list) and len(pub_type) == 1:
                    pub_type = pub_type[0]
                if pub_type == "Primary":
                    output.setdefault("citation", []).append(pub_entry)
                elif pub_type == "Method":
                    output.setdefault("isBasedOn", []).append(pub_entry)
                elif pub_type == "Usage":
                    output.setdefault("citedBy", []).append(pub_entry)
                elif pub_type == "Benchmarking study":
                    output.setdefault("isBasisFor", []).append(pub_entry)
                elif pub_type in ["Review", "Other"]:
                    output.setdefault("citedBy", []).append(pub_entry)
                else:
                    logger.warning("Unknown publication type: %s", pub_type)
                    if pub_entry:
                        logger.warning("Adding publication entry to 'citedBy' by default")
                        logger.warning(pub_entry)
                        output.setdefault("citedBy", []).append(pub_entry)

            # Without a Primary publication, a tool's other papers are its own: an
            # audit of 10,931 such tools found 91% share an author with the tool.
            if "citation" not in output and "citedBy" in output:
                output["citation"] = output.pop("citedBy")

        # Relations
        if relations := tool.get("relation"):
            for relation in relations:
                relation_entry = relation.get("biotoolsID")
                relation_type = relation.get("type")
                if not relation_entry:
                    continue

                related_tool = {
                    "@type": "ComputationalTool",
                    "identifier": relation_entry,
                    "url": f"https://bio.tools/{relation_entry}",
                }
                if relation_type == "uses":
                    output.setdefault("isBasedOn", []).append(related_tool)
                    # A tool this one uses is one of its software requirements.
                    output.setdefault("softwareRequirements", []).append(related_tool["url"])
                elif relation_type == "usedBy":
                    output.setdefault("isBasisFor", []).append(related_tool)
                elif relation_type == "includes":
                    output.setdefault("hasPart", []).append(related_tool)
                elif relation_type == "includedIn":
                    output.setdefault("isPartOf", []).append(related_tool)
                else:
                    # isNewVersionOf and hasNewVersion name another version of
                    # the tool, which is related to it but not the same tool.
                    if relation_type not in ["isNewVersionOf", "hasNewVersion"]:
                        logger.warning("Unknown relation type: %s", relation_type)
                    if relation_type:
                        related_tool["relationship"] = relation_type
                    output.setdefault("isRelatedTo", []).append(related_tool)

        # Software-specific fields
        if version := tool.get("version"):
            output["softwareVersion"] = version

        if license := tool.get("license"):
            # The schema wants the license as a URL. bio.tools' own JSON-LD
            # export links an SPDX license the same way.
            if license in NON_SPDX_LICENSES or not re.fullmatch(r"[\w.+-]+", license):
                output["license"] = license
            else:
                output["license"] = f"https://spdx.org/licenses/{license}"

        if programming_language := tool.get("language"):
            output["programmingLanguage"] = programming_language

        if os := tool.get("operatingSystem"):
            output["operatingSystem"] = os

        # Repository links and source code downloads, as URL strings.
        code_repositories = []

        if links := tool.get("link"):
            for link in links:
                # bio.tools gives each link a list of types.
                link_types = set(_as_list(link.get("type")))
                link_url = link.get("url")
                if not link_url:
                    continue
                if "Repository" in link_types:
                    code_repositories.append(link_url)
                elif link_types & DISCUSSION_LINK_TYPES:
                    output.setdefault("discussionUrl", []).append(link_url)
                else:
                    # "Software catalogue" links stay here rather than in
                    # sdPublisher: most point at the tool's WorkflowHub or
                    # mybiosoftware.com entry, not at where its metadata came from.
                    output.setdefault("isRelatedTo", []).append({"@type": "CreativeWork", "url": link_url})

        # Download URLs. bio.tools capitalizes some download types differently
        # from its documentation ("Tool wrapper (Galaxy)").
        if downloads := tool.get("download"):
            for download in downloads:
                download_url = download.get("url")
                download_type = str(download.get("type") or "").casefold()

                if not download_url:
                    continue  # Skip if either URL or type is missing

                if download_type == "api specification":
                    output.setdefault("softwareHelp", []).append({"@type": "CreativeWork", "url": download_url})
                elif download_type == "biological data":
                    output.setdefault("softwareAddOn", []).append({"@type": "CreativeWork", "url": download_url})
                elif download_type == "binaries":
                    output.setdefault("downloadUrl", []).append(download_url)
                elif download_type == "command-line specification":
                    output.setdefault("softwareHelp", []).append({"@type": "CreativeWork", "url": download_url})
                elif download_type == "container file":
                    output.setdefault("downloadUrl", []).append(download_url)
                elif download_type == "icon":
                    output.setdefault("thumbnailUrl", []).append(download_url)
                elif download_type == "screenshot":
                    output.setdefault("thumbnailUrl", []).append(download_url)
                elif download_type == "source code":
                    code_repositories.append(download_url)
                elif download_type == "software package":
                    output.setdefault("downloadUrl", []).append(download_url)
                elif download_type == "test data":
                    output.setdefault("softwareAddOn", []).append({"@type": "CreativeWork", "url": download_url})
                elif download_type == "test script":
                    output.setdefault("softwareAddOn", []).append({"@type": "CreativeWork", "url": download_url})
                elif download_type == "tool wrapper (galaxy)":
                    output["availableOnDevice"] = "Galaxy"
                elif download_type == "tool wrapper (taverna)":
                    output["applicationSuite"] = "Taverna"
                elif download_type in [
                    "tool wrapper (cwl)",
                    "tool wrapper (other)",
                    "vm image",
                    "downloads page",
                    "other",
                ]:
                    # A CWL wrapper is a download, not the tool's programming language.
                    output.setdefault("downloadUrl", []).append(download_url)
                else:
                    output.setdefault("downloadUrl", []).append(download_url)
                    logger.warning("Unknown download type: %s", download.get("type"))

        # downloadUrl is a list of URLs, as in schema.org.
        if output.get("downloadUrl"):
            output["downloadUrl"] = list(dict.fromkeys(output["downloadUrl"]))

        if code_repositories:
            unique_repositories = {}
            for url in code_repositories:
                unique_repositories.setdefault(url.rstrip("/").casefold(), url)
            output["codeRepository"] = list(unique_repositories.values())

        # Cost and accessibility
        if cost := tool.get("cost"):
            if cost.lower() == "free of charge":
                output["isAccessibleForFree"] = True
            elif cost.lower() == "commercial":
                output["isAccessibleForFree"] = False
            elif cost.lower() == "free of charge (with restrictions)":
                output["isAccessibleForFree"] = True
            else:
                logger.warning("Unknown cost value: %s", cost)

        if accessibility := tool.get("accessibility"):
            if accessibility.lower() == "open access":
                output["conditionsOfAccess"] = "Open"
            elif accessibility.lower() == "restricted access":
                output["conditionsOfAccess"] = "Closed"
            elif accessibility.lower() == "open access (with restrictions)":
                output["conditionsOfAccess"] = "Restricted"
            else:
                logger.warning("Unknown accessibility value: %s", accessibility)

        if documentation := tool.get("documentation"):
            software_help = []
            for doc in documentation:
                software_help_entry = {"@type": "CreativeWork"}
                if url := doc.get("url"):
                    software_help_entry["url"] = url
                # bio.tools gives each documentation link a list of types.
                if doc_types := [doc_type for doc_type in _as_list(doc.get("type")) if doc_type]:
                    software_help_entry["name"] = ", ".join(doc_types)
                if software_help_entry:
                    software_help.append(software_help_entry)
            if software_help:
                if "softwareHelp" in output:
                    output["softwareHelp"].extend(software_help)
                else:
                    output["softwareHelp"] = software_help

        if other_ids := tool.get("otherID"):
            dois = []
            rrids = []
            for oid in other_ids:
                value = str(oid.get("value") or "").strip()
                if oid.get("type") == "doi":
                    # bio.tools writes DOIs as "doi:10.5281/zenodo.24516953".
                    doi = re.sub(r"^(doi:|https?://(dx\.)?doi\.org/)", "", value, flags=re.IGNORECASE).strip()
                    if not doi.startswith("10."):
                        continue
                    # The DOI for "all versions" (Zenodo's concept DOI) names the tool itself.
                    if oid.get("version") == "all versions":
                        dois.insert(0, doi)
                    else:
                        dois.append(doi)
                elif oid.get("type") == "rrid":
                    if rrid := re.sub(r"^rrid:", "", value, flags=re.IGNORECASE).strip():
                        rrids.append(f"RRID:{rrid}")
            if dois:
                output["doi"] = dois[0]
            if rrids:
                output["identifier"] = [output["identifier"], *dict.fromkeys(rrids)]

        if tool_type := tool.get("toolType"):
            output["applicationCategory"] = tool_type

        if collection_id := tool.get("collectionID"):
            output["keywords"] = collection_id

        if maturity := tool.get("maturity"):
            if status := MATURITY_STATUS.get(maturity):
                output["creativeWorkStatus"] = status
            else:
                logger.warning("Unknown maturity: %s", maturity)

        # Initialize lists to gather all inputs and outputs
        all_inputs = []
        all_outputs = []

        if functions := tool.get("function"):
            for func in functions:
                # Process inputs for each function
                if inputs := func.get("input"):
                    for i in inputs:
                        input_entry = {"@type": "FormalParameter"}

                        if url := i.get("data", {}).get("uri"):
                            input_entry["url"] = url
                            if "edamontology" in url:
                                input_entry["inDefinedTermSet"] = "EDAM"

                        if name := i.get("data", {}).get("term"):
                            input_entry["name"] = name

                        if formats := i.get("format"):
                            encoding_formats = []
                            for f in formats:
                                encoding_format = {"@type": "DefinedTerm"}
                                if encoding_format_url := f.get("uri"):
                                    encoding_format["url"] = encoding_format_url
                                if encoding_format_name := f.get("term"):
                                    encoding_format["name"] = encoding_format_name
                                if encoding_format:
                                    encoding_formats.append(encoding_format)
                            if encoding_formats:
                                input_entry["encodingFormat"] = encoding_formats

                        if input_entry:
                            all_inputs.append(input_entry)

                # Process outputs for each function
                if outputs := func.get("output"):
                    for o in outputs:
                        output_entry = {"@type": "FormalParameter"}

                        if url := o.get("data", {}).get("uri"):
                            output_entry["url"] = url
                            if "edamontology" in url:
                                output_entry["inDefinedTermSet"] = "EDAM"

                        if name := o.get("data", {}).get("term"):
                            output_entry["name"] = name

                        if formats := o.get("format"):
                            encoding_formats = []
                            for f in formats:
                                encoding_format = {"@type": "DefinedTerm"}
                                if encoding_format_url := f.get("uri"):
                                    encoding_format["url"] = encoding_format_url
                                if encoding_format_name := f.get("term"):
                                    encoding_format["name"] = encoding_format_name
                                if encoding_format:
                                    encoding_formats.append(encoding_format)
                            if encoding_formats:
                                output_entry["encodingFormat"] = encoding_formats

                        if output_entry:
                            all_outputs.append(output_entry)

        # Function to merge entries with the same key
        def merge_entries(entries):
            merged_entries = {}
            for entry in entries:
                key = (entry.get("name"), entry.get("url"), entry.get("inDefinedTermSet"))
                if key in merged_entries:
                    # Merge encodingFormats
                    existing_formats = merged_entries[key].get("encodingFormat", [])
                    new_formats = entry.get("encodingFormat", [])
                    # Combine lists and remove duplicates
                    combined_formats = existing_formats + new_formats
                    # Remove duplicates based on 'url' and 'name'
                    unique_formats = {(f["url"], f["name"]): f for f in combined_formats}.values()
                    merged_formats = list(unique_formats)
                    if merged_formats:
                        merged_entries[key]["encodingFormat"] = merged_formats
                    elif "encodingFormat" in merged_entries[key]:
                        # Remove encodingFormat if the merged list is empty
                        del merged_entries[key]["encodingFormat"]
                else:
                    merged_entries[key] = entry
            return list(merged_entries.values())

        # Merge inputs and outputs with the same 'name', 'url', and 'inDefinedTermSet'
        merged_inputs = merge_entries(all_inputs)
        merged_outputs = merge_entries(all_outputs)

        if merged_inputs:
            output["input"] = merged_inputs

        if merged_outputs:
            output["output"] = merged_outputs

        if "isBasedOn" in output:
            for item in output["isBasedOn"]:
                if "identifier" in item and "url" not in item:
                    item["url"] = f"https://bio.tools/{item['identifier']}"
                    item["@type"] = "ComputationalTool"

        yield output

    logger.info("Finished parsing all tools.")
