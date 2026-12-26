# -*- coding: utf-8 -*-
# need to specify pythonpath because scrapy expects you to have the standard scrapy project structure
# need to specify settings because there is no scrapy.cfg file
# PYTHONPATH="$PYTHONPATH:." SCRAPY_SETTINGS_MODULE="settings" scrapy runspider spider.py
# If you are using the Dockerfile, runspider does this for you: /home/biothings/run-spider.sh


import html
import logging
import os
import re
from urllib.parse import urlencode

import scrapy

logger = logging.getLogger("nde-logger")


# may take some time to start up as getting the ids takes a while
class BeiSpider(scrapy.Spider):
    name = "bei"
    custom_settings = {
        "ITEM_PIPELINES": {
            "pipeline.BeiItemProcessorPipeline": 100,
            "ndjson.NDJsonWriterPipeline": 999,
        }
    }

    start_urls = ["https://www.beiresources.org/Catalog.aspx?f_instockflag=In+Stock%23%7e%23Temporarily+Out+of+Stock%23%7e%23Made%2bto%2bOrder%23%7e%23Discontinued&pagesize=100"]

    # Share of the catalog's product count a crawl may miss and still be saved.
    MAX_MISSING_SHARE = 0.005

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.catalog_total = None  # "Showing 1 to 100 of N Results" on the first results page
        self.listed = set()
        self.failed = 0
        self.saved = 0

    def crawl_problem(self):
        """Why the crawl's file must not be saved, or None."""
        if not self.catalog_total:
            return "Found no product count on the first catalog results page"
        if self.saved < self.catalog_total * (1 - self.MAX_MISSING_SHARE):
            return (
                f"Saved {self.saved} of the catalog's {self.catalog_total} products "
                f"({len(self.listed)} listed, {self.failed} product pages failed)"
            )

    def build_form_payload(self, response):
        form = response.xpath("//form[@id='Form']")
        if not form:
            raise RuntimeError("Could not find the BEI search form needed for pagination.")

        payload = {}
        for inp in form.xpath(".//input[@name]"):
            input_type = (inp.xpath("./@type").get() or "").lower()
            if input_type in {"submit", "button", "image", "file"}:
                continue
            name = inp.xpath("./@name").get()
            value = inp.xpath("./@value").get() or ""
            payload[name] = value

        action = form.xpath("./@action").get() or response.url
        action_url = response.urljoin(action)
        return action_url, payload

    def parse(self, response):
        count = response.meta.get("count", 2)
        # BEI's error page has no result count.
        if not (showing := re.search(r"Showing \d+ to (\d+) of (\d+) Results", response.text)):
            logger.error(f"Results page {count - 1} has no result count ({response.url}); the listing stops here.")
            return
        if self.catalog_total is None:
            self.catalog_total = int(showing[2])

        base_url = "https://www.beiresources.org"

        for link in response.xpath('//*[@class="resultsproductname"]/div[1]/a/@href'):
            _id = os.path.splitext(os.path.basename(link.get()))[0]
            self.listed.add(_id)
            yield scrapy.Request(
                url=base_url + link.get(), callback=self.parse_dataset, errback=self.fetch_failed, meta={"id": _id}
            )

        if int(showing[1]) >= int(showing[2]):
            logger.info(f"Listed {len(self.listed)} products; the catalog says {self.catalog_total}.")
            return

        logger.info(f"Querying page {count} of BEI search results.")

        action_url, payload = self.build_form_payload(response)
        payload["__EVENTTARGET"] = "dnn$ctr14176$XPNBEI_SearchResults$rptResults"
        payload["__EVENTARGUMENT"] = f"Page${count}"
        logger.info(f"Submitting form to {action_url} with event argument {payload['__EVENTARGUMENT']}")

        yield scrapy.Request(
            url=action_url,
            method="POST",
            body=urlencode(payload),
            headers={"Content-Type": "application/x-www-form-urlencoded"},
            callback=self.parse,
            meta={"count": count + 1},
        )

    def clean_texts(self, texts):
        out = []
        for t in texts:
            t = html.unescape(t).replace("\xa0", " ")
            t = re.sub(r"\s+", " ", t).strip()
            if not t:
                continue
            if "{" in t and "}" in t:   # drop CSS blocks
                continue
            out.append(t)
        return out

    def populate_output(self, keys, texts, output):
        key_set = set(keys)
        current_key = None

        for text in texts:
            if text in key_set:
                current_key = text
            elif current_key:
                output[current_key] = (output[current_key] + " " + text) if current_key in output else text

    def cell_blocks(self, cell):
        """Cleaned text of a table cell, split at <br> and <p>."""
        blocks, current = [], []
        for node in cell.xpath(".//text() | .//br | .//p"):
            if isinstance(node.root, str):
                current.append(node.root)
            elif current:
                blocks.append("".join(current))
                current = []
        if current:
            blocks.append("".join(current))
        return self.clean_texts(blocks)

    def fetch_failed(self, failure):
        self.failed += 1
        logger.error(f"Failed to fetch {failure.request.url}: {failure.value!r}")

    def parse_dataset(self, response):
        # An error page has no title.
        if not (
            title := self.clean_texts(
                [response.xpath('string(//*[@id="dnn_ctr8620_CTiBEI_PopulateTemplates_ctl10_lblTitle"])').get()]
            )
        ):
            self.failed += 1
            logger.error(f"No product title for {response.meta['id']} at {response.url}")
            return

        table1_keys = response.xpath(
            '//*[@id="dnn_ctr8620_CTiBEI_PopulateTemplates_ctl10_tblItemDetails"]'
            '//*[contains(@style, "float: right")]//text()[normalize-space()]'
        ).getall()
        table1_keys = [k.strip() for k in table1_keys if k.strip()]
        table1 = response.xpath('//*[@id="dnn_ctr8620_CTiBEI_PopulateTemplates_ctl10_tblItemDetails"]//text()[normalize-space()]').getall()
        table2_keys = response.xpath(
            '//*[@id="dnn_ctr8620_CTiBEI_PopulateTemplates_ctl10_tblPSItemDetails"]'
            '//*[contains(@style, "float: right")]//text()[normalize-space()]'
        ).getall()
        table2_keys = [k.strip() for k in table2_keys if k.strip()]
        table2 = response.xpath('//*[@id="dnn_ctr8620_CTiBEI_PopulateTemplates_ctl10_tblPSItemDetails"]//text()[normalize-space()]').getall()
        table1 = self.clean_texts(table1)
        table2 = self.clean_texts(table2)

        output = {}
        output["_id"] = response.meta["id"]
        output["url"] = response.url
        self.populate_output(table1_keys, table1, output)
        table2_output = {}
        self.populate_output(table2_keys, table2, table2_output)
        # Some labels are in both tables with the same text, e.g. "Material Provided:".
        for key, value in table2_output.items():
            if key not in output:
                output[key] = value
            elif output[key] != value:
                output[key] += " " + value

        output["title"] = title[0]

        # Catalog section, shown as "(Bacteria)".
        if category := self.clean_texts(
            [response.xpath('string(//*[@id="dnn_ctr8620_CTiBEI_PopulateTemplates_ctl10_lblTemplateName"])').get()]
        ):
            output["category"] = category[0].strip("() ")

        # NCBI record links (GenBank, BioProject, BioSample, SRA); PubMed links are in publications.
        links = {}
        for a in response.xpath('//*[contains(@id, "ctl10_")]//a[contains(@href, "ncbi.nlm.nih.gov")]'):
            url = a.xpath("@href").get().strip().rstrip("?").replace("http://", "https://", 1)
            if "pubmed" not in url and (accession := a.xpath("normalize-space(.)").get()):
                links.setdefault(url, accession)
        if links:
            output["ncbi_links"] = links

        cells = response.xpath('//*[@id="dnn_ctr8620_CTiBEI_PopulateTemplates_ctl10_lblPublicationsValue"]')
        if publications := [block for cell in cells for block in self.cell_blocks(cell)]:
            output["publications"] = publications
        self.saved += 1
        yield output
