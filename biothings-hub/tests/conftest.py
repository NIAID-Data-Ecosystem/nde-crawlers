"""Load hub/dataload/crawler_dumper.py against fake biothings dumper classes and a fake config.

The real ones need a running Hub (importing biothings.hub connects to its database), and these tests only look at
which base class a source ends up with. Nothing here needs more than pytest.
"""

import importlib
import importlib.util
import sys
import types
from pathlib import Path

import pytest

HUB_DIR = Path(__file__).resolve().parents[1] / "files" / "nde-hub"
SOURCES_DIR = HUB_DIR / "hub" / "dataload" / "sources"


class FakeDockerContainerDumper:
    pass


class FakeKubernetesJobDumper:
    pass


class World:
    """What a test gets: the loaded module, the fake biothings dumper module and the fake base classes."""

    def __init__(self, module, dumper_module, config):
        self.module = module
        self.dumper_module = dumper_module
        self.config = config
        self.docker = FakeDockerContainerDumper
        self.k8s = FakeKubernetesJobDumper

    def define(self, url, name="Demo", base=None, **attrs):
        """Define a source class the way a dumper file does."""
        placeholder = base or self.module.CrawlerDumper
        return type(placeholder)(name, (placeholder,), {"SRC_URLS": [url], **attrs})

    def load_source(self, src):
        """Execute sources/<src>/dumper.py (not its package: that would import every uploader)."""
        spec = importlib.util.spec_from_file_location(f"nde_dumper_{src}", SOURCES_DIR / src / "dumper.py")
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        return module


def _stub(name, **attrs):
    module = types.ModuleType(name)
    module.__dict__.update(attrs)
    return module


@pytest.fixture
def world(monkeypatch):
    dumper_module = _stub(
        "biothings.hub.dataload.dumper",
        DockerContainerDumper=FakeDockerContainerDumper,
        KubernetesJobDumper=FakeKubernetesJobDumper,
    )
    config = _stub(
        "config",
        DATA_ARCHIVE_ROOT="/archive",
        DOCKER_CONNECTION="su07",
        KUBERNETES_CONNECTION="in-cluster",
        KUBERNETES_NAMESPACE="nde-hub-nonprod",
        CRAWLER_IMAGE_REPOSITORY="123.dkr.ecr.us-east-2.amazonaws.com/biothings/nde-crawlers",
        CRAWLER_IMAGE_TAG="abc1234",
        CRAWLER_POD_TEMPLATE="nde-crawler-template",
    )
    fakes = {
        "config": config,
        "biothings": _stub("biothings", config_for_app=lambda cfg: None),
        "biothings.hub": _stub("biothings.hub"),
        "biothings.hub.dataload": _stub("biothings.hub.dataload"),
        "biothings.hub.dataload.dumper": dumper_module,
    }
    for name, module in fakes.items():
        monkeypatch.setitem(sys.modules, name, module)
    monkeypatch.syspath_prepend(str(HUB_DIR))

    def own_modules():
        return [m for m in sys.modules if m == "hub" or m.startswith(("hub.", "nde_dumper_"))]

    for name in own_modules():
        monkeypatch.delitem(sys.modules, name)
    yield World(importlib.import_module("hub.dataload.crawler_dumper"), dumper_module, config)
    for name in own_modules():
        del sys.modules[name]
