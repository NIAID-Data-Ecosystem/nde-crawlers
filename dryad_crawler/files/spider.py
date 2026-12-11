# need to specify pythonpath because scrapy expects you to have the standard scrapy project structure
# need to specify settings because there is no scrapy.cfg file
# PYTHONPATH="$PYTHONPATH:." SCRAPY_SETTINGS_MODULE="settings" scrapy runspider spider.py
# If you are using the Dockerfile, runspider does this for you: /home/biothings/run-spider.sh

import json

import scrapy
from extruct import JsonLdExtractor
from scrapy.spiders import SitemapSpider


class DryadSpider(SitemapSpider):

    name = "dryad"
    custom_settings = {
        "ITEM_PIPELINES": {
            "pipeline.DryadItemProcessorPipeline": 100,
            "ndjson.NDJsonWriterPipeline": 999,
        }
    }

    # parsing huge XMLs is slow
    # expect a very slow start
    sitemap_urls = ["https://datadryad.org/sitemap.xml"]
    sitemap_rules = [("/dataset/", "extract_from_jsonld")]

    # for testing purposes limit requests to urls
    # limit = 70  # Limit entries
    # count = 0  # Entries counter
    #
    # def sitemap_filter(self, entries):
    #     for entry in entries:
    #         if self.count >= self.limit:
    #             continue
    #         self.count += 1
    #         yield entry

    def extract_from_jsonld(self, response, **kwargs):
        jslds = JsonLdExtractor().extract(response.body)

        callback_url = "https://datadryad.org/api/v2/datasets/doi%3A" + response.url.split(":")[3].replace("/", "%2F")

        # the current version's files as the page lists them; a retracted dataset lists none
        files = [
            {"name": box.attrib["name"], "size": int(box.attrib.get("data-size") or 0)}
            for box in response.css("#download_resource input.select-file-download")
            if box.attrib.get("name") and (box.attrib.get("data-size") or "0").isdigit()
        ]

        for jsld in jslds:
            out = jsld
            if files:
                out["files"] = files
            request = scrapy.Request(callback_url, callback=self.parse_api)
            request.meta["item"] = out
            # paced by the "dryad-api" entry of DOWNLOAD_SLOTS in settings.py, without blocking the crawl
            request.meta["download_slot"] = "dryad-api"
            request.meta["autothrottle_dont_adjust_delay"] = True
            yield request

    def parse_api(self, response):
        item = response.meta["item"]
        item["callback_url"] = response.url
        item.update(json.loads(response.body.decode("utf-8")))
        yield item
