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

        for jsld in jslds:
            out = jsld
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
        # the version's files; per_page 100 is the API maximum (default 20)
        if version := item.get("_links", {}).get("stash:version", {}).get("href"):
            yield self.files_request(response.urljoin(version + "/files?per_page=100"), item)
        else:
            yield item

    def files_request(self, url, item):
        request = scrapy.Request(url, callback=self.parse_files, errback=self.files_failed)
        request.meta["item"] = item
        request.meta["download_slot"] = "dryad-api"
        request.meta["autothrottle_dont_adjust_delay"] = True
        return request

    def parse_files(self, response):
        item = response.meta["item"]
        try:
            page = json.loads(response.body)
            files = page["_embedded"]["stash:files"]
            next_page = page["_links"].get("next")
        except (ValueError, KeyError, TypeError) as error:
            yield self.without_files(item, response.url, error)
            return
        item.setdefault("files", []).extend(files)
        if next_page:
            yield self.files_request(response.urljoin(next_page["href"]), item)
        else:
            yield item

    def files_failed(self, failure):
        # non-2xx responses (HttpError) and download errors
        yield self.without_files(failure.request.meta["item"], failure.request.url, failure.value)

    def without_files(self, item, url, error):
        self.logger.warning("Files request %s failed (%r); item kept without files", url, error)
        item.pop("files", None)
        return item
