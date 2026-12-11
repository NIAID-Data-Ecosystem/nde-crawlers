# -*- coding: utf-8 -*-
# need to specify pythonpath because scrapy expects you to have the standard scrapy project structure
# need to specify settings because there is no scrapy.cfg file
# PYTHONPATH="$PYTHONPATH:." SCRAPY_SETTINGS_MODULE="settings" scrapy runspider spider.py
# If you are using the Dockerfile, runspider does this for you: /home/biothings/run-spider.sh


import html
import json
import logging

import scrapy

logger = logging.getLogger("nde-logger")


# may take some time to start up as getting the ids takes a while
class TychoSpider(scrapy.Spider):
    name = "tycho"

    custom_settings = {
        "ITEM_PIPELINES": {
            "pipeline.TychoItemProcessorPipeline": 100,
            "ndjson.NDJsonWriterPipeline": 999,
        }
    }

    start_urls = ["https://www.tycho.pitt.edu/data/#datasets"]

    def parse(self, response):

        base_url = "https://www.tycho.pitt.edu"
        # Extract dataset links
        covid_table = response.xpath('//*[@id="covid_dataset-table"]/tbody/tr')
        us_table = response.xpath('//*[@id="us_dataset-table"]/tbody/tr')
        dengue_table = response.xpath('//*[@id="dengue_dataset-table"]/tbody/tr')

        for table in [covid_table, us_table, dengue_table]:
            for row in table:
                dataset_link = row.xpath("@data-href").get()
                if dataset_link:
                    yield response.follow(base_url + dataset_link, self.parse_dataset)

    def parse_dataset(self, response):
        logger.info(f"Processing dataset: {response.url}")
        zenodo_link = response.xpath('//a[contains(text(), "Download data and metadata from Zenodo")]/@href').get()
        # Recommended citation: the second paragraph under the "Citation" heading
        credit_text = response.xpath(
            'normalize-space(//h4[normalize-space()="Citation"]/following-sibling::p[2])'
        ).get()

        # DataCite awardNumber by awardTitle, Created date and contributors; the XML is HTML-escaped inside
        # <script id="download-datacite-xml">
        award_numbers = {}
        date_created = None
        contributors = []
        if datacite_xml := response.xpath('//script[@id="download-datacite-xml"]/text()').get():
            datacite = scrapy.Selector(text=html.unescape(datacite_xml).strip(), type="xml")
            datacite.remove_namespaces()
            for reference in datacite.xpath("//fundingReference"):
                title = reference.xpath("normalize-space(awardTitle)").get()
                number = reference.xpath("normalize-space(awardNumber)").get()
                if title and number:
                    award_numbers[title] = number
            date_created = datacite.xpath('normalize-space(//dates/date[@dateType="Created"])').get() or None
            # Dataset has no contributor property; contributors go to author
            for contributor in datacite.xpath("//contributor"):
                given = contributor.xpath("normalize-space(givenName)").get()
                family = contributor.xpath("normalize-space(familyName)").get()
                person = {
                    "@type": "Person",
                    "name": f"{given} {family}",
                    "givenName": given,
                    "familyName": family,
                    "role": ["contributor", contributor.attrib.get("contributorType")],
                }
                if orcid := contributor.xpath("normalize-space(nameIdentifier)").get():
                    person["identifier"] = f"https://orcid.org/{orcid}"
                if affiliation := contributor.xpath("normalize-space(affiliation)").get():
                    person["affiliation"] = [{"@type": "Organization", "name": affiliation}]
                contributors.append(person)

        # DATS metadata in <script id="download-dats-json">
        metadata_script = response.xpath('//script[@id="download-dats-json"]/text()').get()
        if not metadata_script:
            logger.warning(f"No DATS metadata found for {response.url}, skipping.")
            return
        metadata = json.loads(metadata_script.strip())
        if isinstance(metadata, str):
            metadata = json.loads(metadata)

        logger.info(f"Identifier: {metadata.get('identifier')}")
        logger.info(f"Zenodo link: {zenodo_link}")
        yield {
            "zenodo_url": zenodo_link,
            "credit_text": credit_text,
            "award_numbers": award_numbers,
            "date_created": date_created,
            "contributors": contributors,
            "metadata": metadata,
        }
