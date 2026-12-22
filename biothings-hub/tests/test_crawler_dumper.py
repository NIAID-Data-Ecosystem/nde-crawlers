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


def crawler_sources():
    return sorted(p.parent.name for p in SOURCES_DIR.glob("*/dumper.py") if "crawler_dumper" in p.read_text())


K8S_SOURCES = {"ark", "vdj"}  # their dumper files have a k8s:// string, all the others a docker:// one


def source_class(module, src):
    (cls,) = [v for v in vars(module).values() if isinstance(v, type) and getattr(v, "SRC_NAME", None) == src]
    return cls


class TestSourceFiles:
    def test_the_sources_were_found(self):
        assert K8S_SOURCES <= set(crawler_sources()) and len(crawler_sources()) >= 50

    @pytest.mark.parametrize("src", crawler_sources())
    def test_a_source_dumper_gets_the_base_of_its_url(self, world, src):
        cls = source_class(world.load_source(src), src)
        (url,) = cls.SRC_URLS
        parsed = urlparse(url)
        params = dict(parse_qsl(parsed.query))
        assert parsed.scheme == ("k8s" if src in K8S_SOURCES else "docker")
        assert cls.__bases__ == ({"docker": world.docker, "k8s": world.k8s}[parsed.scheme],)
        assert params["path"] == f"/data/{src}_crawled/data.ndjson"
        if parsed.scheme == "docker":
            assert parsed.netloc == world.config.DOCKER_CONNECTION
            assert params["image"] == f"nde-crawlers-{src}-crawler"
            assert params["container_name"] == f"{src}_dumper"
        else:
            assert parsed.netloc == world.config.KUBERNETES_CONNECTION
            assert params["namespace"] == world.config.KUBERNETES_NAMESPACE
            assert params["podtemplate"] == f"{src.replace('_', '-')}-crawler-template"

    @pytest.mark.parametrize("src", [s for s in crawler_sources() if s not in K8S_SOURCES])
    def test_a_docker_source_takes_its_server_from_DOCKER_CONNECTION(self, world, src):
        """No file may hard-code the Docker server: a made-up connection name must reach every URL."""
        world.config.DOCKER_CONNECTION = "made-up-docker-server"
        (url,) = source_class(world.load_source(src), src).SRC_URLS
        assert url.startswith("docker://made-up-docker-server?image=")

    @pytest.mark.parametrize("src", sorted(K8S_SOURCES))
    def test_a_k8s_source_takes_its_cluster_and_namespace_from_the_config(self, world, src):
        """No file may hard-code the cluster or the namespace: made-up values must reach every URL."""
        world.config.KUBERNETES_CONNECTION = "made-up-cluster"
        world.config.KUBERNETES_NAMESPACE = "made-up-namespace"
        (url,) = source_class(world.load_source(src), src).SRC_URLS
        assert url.startswith("k8s://made-up-cluster?namespace=made-up-namespace&podtemplate=")
