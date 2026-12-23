"""Run a source's crawler on Docker or on Kubernetes, chosen by the scheme of its SRC_URLS.

A dumper subclasses the runtime-neutral `CrawlerDumper` and keeps its connection string in SRC_URLS:

    class ARK_Dumper(CrawlerDumper):
        SRC_NAME = "ark"
        SRC_URLS = ["k8s://in-cluster?namespace=nde-hub-nonprod&podtemplate=ark-crawler-template&path=/data/..."]

When the class is defined, the scheme of SRC_URLS names the real base class that replaces `CrawlerDumper`:

    docker://  ->  DockerContainerDumper
    k8s://     ->  KubernetesJobDumper

So the result is an ordinary dumper subclass: the Hub, its scheduler and pickling cannot tell the difference, and the
Hub's source info lists the real runtime class as the base.

Moving a source to the other runtime means rewriting its string with the parameters of that runtime. The docstrings of
DockerContainerDumper and KubernetesJobDumper in biothings.hub.dataload.dumper list them.

The runtime class is imported only when a source of that scheme is defined. A biothings release that predates
KubernetesJobDumper still runs every docker:// source.

A Kubernetes source builds its string with `kubernetes_crawler_url`, which needs nothing per source outside this repo:

    SRC_URLS = [kubernetes_crawler_url(SRC_NAME)]                         # crawler run by ndjson.py
    SRC_URLS = [kubernetes_crawler_url(SRC_NAME, command=SPIDER_COMMAND)]  # scrapy crawler run by spider.py
    SRC_URLS = [kubernetes_crawler_url(SRC_NAME, memory="4Gi")]            # crawler that needs more memory

The Job runs the source's own image, CRAWLER_IMAGE_REPOSITORY:<SRC_NAME>-CRAWLER_IMAGE_TAG, from the PodTemplate
<SRC_NAME>-crawler-template if the cluster has one, otherwise from the shared CRAWLER_POD_TEMPLATE.
"""

import importlib
import json
from urllib.parse import urlparse

# URL scheme -> name of the dumper class in biothings.hub.dataload.dumper that runs the crawler.
RUNTIMES = {"docker": "DockerContainerDumper", "k8s": "KubernetesJobDumper"}

# What runs a crawler in its image: the same programs as run-api-crawler.sh and run-spider.sh, which the Docker setup
# execs. Those wrappers exist for a long-running cron container (a lock, su to biothings, output sent to PID 1); a
# Kubernetes Job runs the crawler as its only process, so it runs the program itself.
API_COMMAND = ["/home/biothings/venv/bin/python3.10", "ndjson.py"]
SPIDER_COMMAND = ["/home/biothings/venv/bin/scrapy", "runspider", "spider.py"]


def kubernetes_name(src_name):
    """Return SRC_NAME as Kubernetes writes it in object names: "_" is not allowed there (ncbi_sra -> ncbi-sra)."""
    return src_name.lower().replace("_", "-")


def kubernetes_crawler_url(src_name, command=API_COMMAND, memory=None):
    """
    Return the k8s:// string of a source whose crawler runs on Kubernetes.

    The cluster, namespace, image and shared PodTemplate come from config.py, so no source names them. The source's
    own PodTemplate is listed first: KubernetesJobDumper uses the first that exists, so a source gets its own settings
    once the cluster has a <source>-crawler-template, and the shared one until then.

    `memory`, like "4Gi" or "512Mi", is reserved for the crawl and is also its limit. It replaces the memory of the
    PodTemplate. Without it, the crawl gets what the PodTemplate says.
    """
    import config

    templates = f"{kubernetes_name(src_name)}-crawler-template,{config.CRAWLER_POD_TEMPLATE}"
    url = f"k8s://{config.KUBERNETES_CONNECTION}?namespace={config.KUBERNETES_NAMESPACE}&podtemplate={templates}"
    if config.CRAWLER_IMAGE_REPOSITORY and config.CRAWLER_IMAGE_TAG:
        url += (
            f"&image={config.CRAWLER_IMAGE_REPOSITORY}&tag={src_name}-{config.CRAWLER_IMAGE_TAG}"
            f"&command={json.dumps(command, separators=(',', ':'))}"
        )
    if memory:
        url += f"&memory={memory}"
    return url + f"&path=/data/{src_name}_crawled/data.ndjson"


def _runtime_base(name, urls):
    """Return the dumper class that the scheme of `urls` names."""
    if not isinstance(urls, (list, tuple)) or not urls:
        raise TypeError(f"{name}: SRC_URLS must be a non-empty list")
    schemes = {urlparse(url).scheme for url in urls}
    if len(schemes) != 1:
        raise TypeError(f"{name}: SRC_URLS mixes the schemes {sorted(schemes)}, use one runtime per source")
    scheme = schemes.pop()
    if scheme not in RUNTIMES:
        raise TypeError(f'{name}: SRC_URLS scheme "{scheme}" must be one of {sorted(RUNTIMES)}')
    try:
        return getattr(importlib.import_module("biothings.hub.dataload.dumper"), RUNTIMES[scheme])
    except AttributeError:
        raise ImportError(f"{name}: a {scheme}:// URL needs a biothings release with {RUNTIMES[scheme]}") from None


class _RuntimeFromUrl(type):
    """Replace the `CrawlerDumper` placeholder base by the dumper class that the SRC_URLS scheme names."""

    def __new__(mcs, name, bases, namespace, **kwargs):
        has_placeholder = any(getattr(base, "_crawler_placeholder", False) for base in bases)
        urls = namespace.get("SRC_URLS")
        if urls is None:
            if has_placeholder:
                raise TypeError(f"{name}: SRC_URLS is required, its scheme picks the runtime of the crawler")
            return super().__new__(mcs, name, bases, namespace, **kwargs)

        runtime_base = _runtime_base(name, urls)
        if has_placeholder:
            bases = tuple(runtime_base if getattr(base, "_crawler_placeholder", False) else base for base in bases)
        elif not any(isinstance(base, type) and issubclass(base, runtime_base) for base in bases):
            # A subclass that sets SRC_URLS with another scheme than the class it extends.
            raise TypeError(
                f"{name}: SRC_URLS needs a {runtime_base.__name__} base, found {[b.__name__ for b in bases]}"
            )
        return super().__new__(mcs, name, bases, namespace, **kwargs)


class CrawlerDumper(metaclass=_RuntimeFromUrl):
    """Placeholder base of a crawler dumper. Never instantiated: see the module docstring."""

    _crawler_placeholder = True

    def __init__(self, *args, **kwargs):
        raise TypeError("CrawlerDumper is a placeholder, subclass it and set SRC_URLS")
