import json
import re
from pathlib import Path
from urllib.parse import parse_qsl, urlparse

import pytest

DOCKER_URL = (
    "docker://su07?image=nde-crawlers-bei-crawler&tag=latest&path=/data/bei_crawled/data.ndjson"
    '&dump_command="/home/biothings/run-spider.sh"&container_name=bei_dumper&keep_container=false'
)
K8S_URL = (
    "k8s://in-cluster?namespace=nde-hub-nonprod&podtemplate=bei-crawler-template&path=/data/bei_crawled/data.ndjson"
)


class TestBaseSelection:
    def test_docker_scheme_gives_a_docker_dumper(self, world):
        assert world.define(DOCKER_URL).__bases__ == (world.docker,)

    def test_k8s_scheme_gives_a_kubernetes_dumper(self, world):
        assert world.define(K8S_URL).__bases__ == (world.k8s,)

    def test_a_subclass_keeps_the_runtime_of_its_parent(self, world):
        parent = world.define(K8S_URL)
        child = type(parent)("Child", (parent,), {"SCHEDULE": "0 0 * * *"})
        assert issubclass(child, world.k8s)

    def test_the_placeholder_is_replaced_in_a_multiple_inheritance_list(self, world):
        class Mixin:
            pass

        cls = type(world.module.CrawlerDumper)("Demo", (world.module.CrawlerDumper, Mixin), {"SRC_URLS": [DOCKER_URL]})
        assert cls.__bases__ == (world.docker, Mixin)

    def test_the_class_keeps_its_own_attributes(self, world):
        cls = world.define(DOCKER_URL, SRC_NAME="bei", SCHEDULE="0 12 * * 6")
        assert (cls.SRC_NAME, cls.SCHEDULE, cls.SRC_URLS) == ("bei", "0 12 * * 6", [DOCKER_URL])

    @pytest.mark.parametrize(
        "urls, message",
        [
            (["ftp://host/file"], 'scheme "ftp"'),
            (["docker://su07?x=1", "k8s://in-cluster?x=1"], "mixes the schemes"),
            ([], "non-empty list"),
            ("docker://su07?x=1", "non-empty list"),
        ],
    )
    def test_a_bad_SRC_URLS_fails_when_the_class_is_defined(self, world, urls, message):
        with pytest.raises(TypeError, match=message):
            type(world.module.CrawlerDumper)("Bad", (world.module.CrawlerDumper,), {"SRC_URLS": urls})

    def test_SRC_URLS_is_required(self, world):
        with pytest.raises(TypeError, match="SRC_URLS is required"):
            type(world.module.CrawlerDumper)("Bad", (world.module.CrawlerDumper,), {"SRC_NAME": "x"})

    def test_a_subclass_cannot_switch_runtime(self, world):
        parent = world.define(K8S_URL)
        with pytest.raises(TypeError, match="needs a FakeDockerContainerDumper base"):
            type(parent)("Bad", (parent,), {"SRC_URLS": [DOCKER_URL]})

    def test_the_placeholder_cannot_be_instantiated(self, world):
        with pytest.raises(TypeError, match="placeholder"):
            world.module.CrawlerDumper()


class TestKubernetesCrawlerUrl:
    def params(self, url):
        return dict(parse_qsl(urlparse(url).query))

    def test_the_source_own_pod_template_comes_before_the_shared_one(self, world):
        url = world.module.kubernetes_crawler_url("ncbi_sra")
        assert self.params(url)["podtemplate"] == "ncbi-sra-crawler-template,nde-crawler-template"

    def test_the_source_runs_its_own_image_at_the_configured_tag(self, world):
        params = self.params(world.module.kubernetes_crawler_url("ncbi_sra"))
        assert params["image"] == world.config.CRAWLER_IMAGE_REPOSITORY
        assert params["tag"] == "ncbi_sra-abc1234"

    def test_the_command_is_a_json_list(self, world):
        params = self.params(world.module.kubernetes_crawler_url("bei", command=world.module.SPIDER_COMMAND))
        assert json.loads(params["command"]) == ["/home/biothings/venv/bin/scrapy", "runspider", "spider.py"]
        params = self.params(world.module.kubernetes_crawler_url("ark"))
        assert json.loads(params["command"]) == ["/home/biothings/venv/bin/python3.10", "ndjson.py"]

    @pytest.mark.parametrize("unset", ["CRAWLER_IMAGE_REPOSITORY", "CRAWLER_IMAGE_TAG"])
    def test_without_an_image_the_pod_template_sets_image_and_command(self, world, unset):
        setattr(world.config, unset, "")
        params = self.params(world.module.kubernetes_crawler_url("ark"))
        assert not {"image", "tag", "command"} & set(params)
        assert params["podtemplate"] == "ark-crawler-template,nde-crawler-template"

    @pytest.mark.parametrize("repository", ["made-up-registry/crawlers", ""])
    def test_the_memory_is_in_the_url_only_when_set(self, world, repository):
        world.config.CRAWLER_IMAGE_REPOSITORY = repository
        assert self.params(world.module.kubernetes_crawler_url("ark", memory="4Gi"))["memory"] == "4Gi"
        assert "memory" not in self.params(world.module.kubernetes_crawler_url("ark"))

    def test_the_url_keeps_the_cluster_namespace_and_path(self, world):
        url = urlparse(world.module.kubernetes_crawler_url("ark"))
        assert (url.scheme, url.netloc) == ("k8s", "in-cluster")
        assert self.params(url.geturl())["namespace"] == "nde-hub-nonprod"
        assert self.params(url.geturl())["path"] == "/data/ark_crawled/data.ndjson"


class TestOlderBiothings:
    """su11 pins a biothings release that has no KubernetesJobDumper."""

    @pytest.fixture(autouse=True)
    def without_kubernetes_class(self, world, monkeypatch):
        monkeypatch.delattr(world.dumper_module, "KubernetesJobDumper")

    def test_docker_sources_still_work(self, world):
        assert world.define(DOCKER_URL).__bases__ == (world.docker,)

    def test_a_k8s_source_says_what_is_missing(self, world):
        with pytest.raises(ImportError, match="Demo: a k8s:// URL needs a biothings release with KubernetesJobDumper"):
            world.define(K8S_URL)


SOURCES_DIR = Path(__file__).resolve().parents[1] / "files" / "nde-hub" / "hub" / "dataload" / "sources"
DOCKER_HEADER = "# Previous Docker setup (DockerContainerDumper):"


def crawler_sources():
    return sorted(p.parent.name for p in SOURCES_DIR.glob("*/dumper.py") if "crawler_dumper" in p.read_text())


def source_class(module, src):
    (cls,) = [v for v in vars(module).values() if isinstance(v, type) and getattr(v, "SRC_NAME", None) == src]
    return cls


def commented_docker_url(src, namespace):
    """Evaluate the commented-out Docker string of a source, the way it reads once uncommented."""
    lines = (SOURCES_DIR / src / "dumper.py").read_text().splitlines()
    (header,) = [i for i, line in enumerate(lines) if line.strip() == DOCKER_HEADER]
    code = []
    for line in lines[header + 1 :]:
        if not line.strip().startswith("# "):
            break
        code.append(line.strip()[2:])
    return eval("(" + "\n".join(code) + ")", {"json": json, "SRC_NAME": src, **namespace})


class TestSourceFiles:
    def test_the_sources_were_found(self):
        assert {"ark", "vdj"} <= set(crawler_sources()) and len(crawler_sources()) >= 50

    @pytest.mark.parametrize("src", crawler_sources())
    def test_a_source_runs_its_crawler_on_kubernetes(self, world, src):
        cls = source_class(world.load_source(src), src)
        (url,) = cls.SRC_URLS
        parsed = urlparse(url)
        params = dict(parse_qsl(parsed.query))
        assert parsed.scheme == "k8s"
        assert cls.__bases__ == (world.k8s,)
        assert parsed.netloc == world.config.KUBERNETES_CONNECTION
        assert params["namespace"] == world.config.KUBERNETES_NAMESPACE
        assert params["podtemplate"] == f"{src.replace('_', '-')}-crawler-template,nde-crawler-template"
        assert params["path"] == f"/data/{src}_crawled/data.ndjson"
        assert params["image"] == world.config.CRAWLER_IMAGE_REPOSITORY
        assert params["tag"] == f"{src}-{world.config.CRAWLER_IMAGE_TAG}"

    @pytest.mark.parametrize("src", crawler_sources())
    def test_a_source_runs_the_program_its_docker_setup_ran(self, world, src):
        """run-spider.sh runs scrapy, run-api-crawler.sh runs ndjson.py: the Kubernetes command must match."""
        cls = source_class(world.load_source(src), src)
        (url,) = cls.SRC_URLS
        command = json.loads(dict(parse_qsl(urlparse(url).query))["command"])
        namespace = {"DOCKER_CONNECTION": "x", "VOLUMES": vars(cls).get("VOLUMES")}
        docker_command = dict(parse_qsl(urlparse(commented_docker_url(src, namespace)).query))["dump_command"]
        expected = {
            '"/home/biothings/run-spider.sh"': world.module.SPIDER_COMMAND,
            '"/home/biothings/run-api-crawler.sh"': world.module.API_COMMAND,
        }[docker_command]
        assert command == expected

    @pytest.mark.parametrize("src", crawler_sources())
    def test_a_source_takes_its_cluster_and_namespace_from_the_config(self, world, src):
        """No file may hard-code the cluster or the namespace: made-up values must reach every URL."""
        world.config.KUBERNETES_CONNECTION = "made-up-cluster"
        world.config.KUBERNETES_NAMESPACE = "made-up-namespace"
        (url,) = source_class(world.load_source(src), src).SRC_URLS
        assert url.startswith("k8s://made-up-cluster?namespace=made-up-namespace&podtemplate=")

    @pytest.mark.parametrize("src", crawler_sources())
    def test_a_source_takes_its_image_from_the_config(self, world, src):
        world.config.CRAWLER_IMAGE_REPOSITORY = "made-up-registry/crawlers"
        world.config.CRAWLER_IMAGE_TAG = "made-up-tag"
        (url,) = source_class(world.load_source(src), src).SRC_URLS
        params = dict(parse_qsl(urlparse(url).query))
        assert (params["image"], params["tag"]) == ("made-up-registry/crawlers", f"{src}-made-up-tag")

    def test_mendeley_reserves_more_memory_than_the_shared_pod_template(self, world):
        (url,) = source_class(world.load_source("mendeley"), "mendeley").SRC_URLS
        assert dict(parse_qsl(urlparse(url).query))["memory"] == "4Gi"

    @pytest.mark.parametrize("src", crawler_sources())
    def test_a_memory_is_written_as_the_dumper_accepts_it(self, world, src):
        """KubernetesJobDumper takes a whole number of Mi or Gi. A wrong value fails here, not at the next dump."""
        (url,) = source_class(world.load_source(src), src).SRC_URLS
        memory = dict(parse_qsl(urlparse(url).query)).get("memory")
        assert memory is None or re.fullmatch(r"[1-9][0-9]*(Mi|Gi)", memory)

    @pytest.mark.parametrize("src", crawler_sources())
    def test_the_docker_setup_is_kept_as_a_comment_that_names_no_server(self, world, src):
        cls = source_class(world.load_source(src), src)
        assert "su07" not in (SOURCES_DIR / src / "dumper.py").read_text()
        namespace = {"DOCKER_CONNECTION": "made-up-docker-server", "VOLUMES": vars(cls).get("VOLUMES")}
        url = urlparse(commented_docker_url(src, namespace))
        params = dict(parse_qsl(url.query))
        assert (url.scheme, url.netloc) == ("docker", "made-up-docker-server")
        assert params["image"] == f"nde-crawlers-{src}-crawler"
        assert params["container_name"] == f"{src}_dumper"
        assert params["path"] == f"/data/{src}_crawled/data.ndjson"
