#!/usr/bin/env python3
"""Install official DeepVariant 1.4.0 prebuilt binaries and WGS model.

bioconda's deepvariant=1.4.0 is unsolvable on the fleet (it requires
tensorflow-estimator 2.0.* from Anaconda's ToS-gated defaults channel) and
only ships dv_* wrappers, not the run_deepvariant CLI. This local installer
fetches the official release artifacts from Google's public GCS bucket at
environment-build time; every URL is pinned to an immutable GCS generation
and verified by size + md5 (see deepvariant_1_4_0/artifacts.json).
"""
import base64
import hashlib
import json
import os
import sys
import time
import urllib.request

from setuptools import setup
from setuptools.command.build_py import build_py

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = "deepvariant_1_4_0"


def _verify(dest, obj):
    if not os.path.exists(dest) or os.path.getsize(dest) != obj["size"]:
        return False
    digest = hashlib.md5()
    with open(dest, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return base64.b64encode(digest.digest()).decode() == obj["md5"]


def _download(obj, dest):
    tmp = dest + ".part"
    req = urllib.request.Request(
        obj["url"], headers={"User-Agent": "oxo-flow-deepvariant-installer/1.4.0"}
    )
    digest = hashlib.md5()
    total = 0
    with urllib.request.urlopen(req, timeout=300) as resp, open(tmp, "wb") as out:
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            digest.update(chunk)
            out.write(chunk)
            total += len(chunk)
    if total != obj["size"]:
        os.remove(tmp)
        raise RuntimeError("%s: size %d != pinned %d" % (obj["path"], total, obj["size"]))
    got = base64.b64encode(digest.digest()).decode()
    if got != obj["md5"]:
        os.remove(tmp)
        raise RuntimeError("%s: md5 %s != pinned %s" % (obj["path"], got, obj["md5"]))
    os.replace(tmp, dest)


class BuildPyWithArtifacts(build_py):
    def run(self):
        super().run()
        data_root = os.path.join(self.build_lib, PKG, "data")
        manifest = json.load(
            open(os.path.join(HERE, PKG, "artifacts.json"), encoding="utf-8")
        )
        for obj in manifest["objects"]:
            dest = os.path.join(data_root, obj["path"])
            os.makedirs(os.path.dirname(dest), exist_ok=True)
            if _verify(dest, obj):
                continue
            last = None
            for attempt in range(1, 4):
                try:
                    sys.stderr.write(
                        "deepvariant %s: fetching %s (%d bytes)\n"
                        % (manifest["version"], obj["path"], obj["size"])
                    )
                    sys.stderr.flush()
                    _download(obj, dest)
                    break
                except Exception as exc:
                    last = exc
                    if attempt == 3:
                        raise
                    time.sleep(2 * attempt)
            if last is not None and not _verify(dest, obj):
                raise last


setup(
    name="oxo-deepvariant-1-4-0",
    version="1.4.0",
    description="DeepVariant 1.4.0 prebuilt binaries/WGS model installer for oxo-flow",
    license="BSD-3-Clause",
    packages=[PKG],
    python_requires=">=3.8,<3.9",
    zip_safe=False,
    cmdclass={"build_py": BuildPyWithArtifacts},
    entry_points={
        "console_scripts": [
            "run_deepvariant = %s.cli:run_deepvariant_main" % PKG,
            "make_examples = %s.cli:make_examples" % PKG,
            "call_variants = %s.cli:call_variants" % PKG,
            "postprocess_variants = %s.cli:postprocess_variants" % PKG,
            "vcf_stats_report = %s.cli:vcf_stats_report" % PKG,
            "runtime_by_region_vis = %s.cli:runtime_by_region_vis" % PKG,
        ]
    },
)
