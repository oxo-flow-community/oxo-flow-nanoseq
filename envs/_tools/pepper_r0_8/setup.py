#!/usr/bin/env python3
"""Build the conda/pixi PEPPER-Margin-DeepVariant r0.8 tool bundle.

The upstream workflow runs four tools that are not all installable as conda
packages on the fleet:
  * PEPPER r0.8 (commit a796f0d) - built from the pinned source tarball with
    CMake + pybind11/htslib (same commit as kishwars/pepper_deepvariant:r0.8);
  * Margin (release_prep commit 69f6fff + pinned htslib/sonLib submodules) -
    built from pinned source tarballs with CMake;
  * DeepVariant 1.3.0 - official prebuilt release zipapps from Google's public
    GCS bucket (pinned generation + md5; the image's DV 1.3.0 runtime);
  * PEPPER V8 / ONT DeepVariant models - extracted from two sha256-pinned
    upstream image layers (the only place upstream distributes them).

Everything is staged at environment-build time; the compute node never needs
outbound access. Licenses are in LICENSES/.
"""
import atexit
import base64
import glob
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.request

from setuptools import setup
from setuptools.command.build_py import build_py

try:
    from setuptools.command.build import build
except ImportError:  # older setuptools
    from distutils.command.build import build
from setuptools.command.egg_info import egg_info

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = "pepper_r0_8"

# Keep all build intermediates out of the repository checkout.
_BUILD_ROOT = tempfile.mkdtemp(prefix="oxo-pepper-r0.8-build-")
atexit.register(shutil.rmtree, _BUILD_ROOT, True)


class _TempEggInfo(egg_info):
    def initialize_options(self):
        super().initialize_options()
        self.egg_base = _BUILD_ROOT


class _TempBuild(build):
    def initialize_options(self):
        super().initialize_options()
        self.build_base = os.path.join(_BUILD_ROOT, "build")

PEPPER_COMMIT = "a796f0db89476b8435e35b1cd1f5011531536a4d"
MARGIN_COMMIT = "69f6fff4bfbbeb441137a06fe9a0fd31543c1d83"
HTSLIB_COMMIT = "1832d3a1b75133e55fb6abffc3f50f8a6ed5ceae"
SONLIB_COMMIT = "9d61ebeaec1aaeb465cb54ef6392b20e3242d945"
CODELOAD = "https://codeload.github.com/%s/tar.gz/%s"


def _prefix():
    for cand in (sys.base_prefix, sys.prefix):
        p = os.path.realpath(cand)
        if os.path.isdir(os.path.join(p, "bin")):
            return p
    return os.path.realpath(sys.base_prefix)


PREFIX = _prefix()
BIN = os.path.join(PREFIX, "bin")


def _find_tool(names):
    for name in names:
        path = os.path.join(BIN, name)
        if os.path.isfile(path) and os.access(path, os.X_OK):
            return path
    for name in names:
        path = shutil.which(name)
        if path:
            return path
    raise RuntimeError("PEPPER env build: required tool not found: %s" % ", ".join(names))


def _tool_env():
    cc = _find_tool(["x86_64-conda-linux-gnu-gcc", "x86_64-conda-linux-gnu-cc", "gcc"])
    cxx = _find_tool(["x86_64-conda-linux-gnu-g++", "x86_64-conda-linux-gnu-c++", "g++"])
    env = os.environ.copy()
    env["PATH"] = BIN + ":" + env.get("PATH", "")
    env["CC"] = cc
    env["CXX"] = cxx
    env["CMAKE_PREFIX_PATH"] = PREFIX
    env["ZLIB_ROOT"] = PREFIX
    env["HDF5_ROOT"] = PREFIX
    env["PKG_CONFIG_PATH"] = os.path.join(PREFIX, "lib", "pkgconfig")
    lib = os.path.join(PREFIX, "lib")
    env["LD_LIBRARY_PATH"] = lib + ((":" + env["LD_LIBRARY_PATH"]) if env.get("LD_LIBRARY_PATH") else "")
    return env, cc, cxx


def _run(cmd, cwd, env, timeout=3600):
    sys.stderr.write("PEPPER env build: %s\n" % " ".join(cmd))
    sys.stderr.flush()
    subprocess.run(cmd, cwd=cwd, env=env, check=True, timeout=timeout)


def _verify(path, size=None, md5=None, sha256=None):
    if not os.path.exists(path):
        return False
    if size is not None and os.path.getsize(path) != size:
        return False
    if md5 is not None:
        h = hashlib.md5()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        if base64.b64encode(h.digest()).decode() != md5:
            return False
    if sha256 is not None:
        h = hashlib.sha256()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        if h.hexdigest() != sha256:
            return False
    return True


def _download(url, dest, size=None, md5=None, sha256=None, headers=None, timeout=300, retries=3):
    if _verify(dest, size, md5, sha256):
        return
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    last = None
    for attempt in range(1, retries + 1):
        tmp = dest + ".part"
        try:
            req = urllib.request.Request(url, headers=headers or {"User-Agent": "oxo-flow-pepper-installer/0.8.0"})
            h_md5, h_sha = hashlib.md5(), hashlib.sha256()
            total, mark = 0, 0
            with urllib.request.urlopen(req, timeout=timeout) as resp, open(tmp, "wb") as out:
                while True:
                    chunk = resp.read(1 << 20)
                    if not chunk:
                        break
                    out.write(chunk)
                    h_md5.update(chunk)
                    h_sha.update(chunk)
                    total += len(chunk)
                    if total - mark >= 256 << 20:
                        mark = total
                        sys.stderr.write("  ... %d MB\n" % (total >> 20))
                        sys.stderr.flush()
            if size is not None and total != size:
                raise RuntimeError("size %d != pinned %d" % (total, size))
            if md5 is not None and base64.b64encode(h_md5.digest()).decode() != md5:
                raise RuntimeError("md5 mismatch")
            if sha256 is not None and h_sha.hexdigest() != sha256:
                raise RuntimeError("sha256 mismatch")
            os.replace(tmp, dest)
            return
        except Exception as exc:
            last = exc
            if os.path.exists(tmp):
                os.remove(tmp)
            if attempt == retries:
                raise last
            time.sleep(2 * attempt)


def _fetch_tree(url, dest):
    """Download a GitHub codeload tar.gz and extract it with the top dir stripped."""
    os.makedirs(dest, exist_ok=True)
    tmp = tempfile.mktemp(suffix=".tar.gz")
    try:
        _download(url, tmp, timeout=300)
        with tarfile.open(tmp, "r:gz") as tf:
            for member in tf.getmembers():
                parts = member.name.split("/", 1)
                if len(parts) < 2 or not parts[1]:
                    continue
                rel = parts[1]
                target = os.path.abspath(os.path.join(dest, rel))
                if not (target == os.path.abspath(dest) or target.startswith(os.path.abspath(dest) + os.sep)):
                    continue
                if member.isdir():
                    os.makedirs(target, exist_ok=True)
                elif member.isfile():
                    os.makedirs(os.path.dirname(target), exist_ok=True)
                    with tf.extractfile(member) as src, open(target, "wb") as out:
                        shutil.copyfileobj(src, out)
                    os.chmod(target, member.mode & 0o777)
                elif member.issym():
                    os.makedirs(os.path.dirname(target), exist_ok=True)
                    if not os.path.lexists(target):
                        os.symlink(member.linkname, target)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def _fetch_dv_binaries(data_root):
    manifest = json.load(open(os.path.join(HERE, PKG, "artifacts.json"), encoding="utf-8"))
    for obj in manifest["objects"]:
        dest = os.path.join(data_root, "dv", obj["path"])
        sys.stderr.write("PEPPER env build: fetching DeepVariant 1.3.0 %s\n" % obj["path"])
        sys.stderr.flush()
        _download(obj["url"], dest, size=obj["size"], md5=obj["md5"], timeout=300)


def _build_margin(data_root, work, env, cc, cxx):
    src = os.path.join(work, "margin")
    _fetch_tree(CODELOAD % ("UCSC-nanopore-cgl/margin", MARGIN_COMMIT), src)
    _fetch_tree(CODELOAD % ("samtools/htslib", HTSLIB_COMMIT), os.path.join(src, "externalTools", "htslib"))
    _fetch_tree(CODELOAD % ("benedictpaten/sonLib", SONLIB_COMMIT), os.path.join(src, "externalTools", "sonLib"))
    bdir = os.path.join(work, "margin-build")
    os.makedirs(bdir)
    cmake = _find_tool(["cmake"])
    _run([cmake, "-DCMAKE_BUILD_TYPE=Release", "-DCMAKE_C_COMPILER=" + cc, "-DCMAKE_CXX_COMPILER=" + cxx,
          "-DCMAKE_PREFIX_PATH=" + PREFIX, "-DZLIB_ROOT=" + PREFIX, "-DHDF5_ROOT=" + PREFIX, src], bdir, env)
    _run([cmake, "--build", ".", "--target", "margin", "--parallel", "2"], bdir, env)
    binary = os.path.join(bdir, "margin")
    if not os.path.isfile(binary):
        raise RuntimeError("margin build did not produce %s" % binary)
    dest = os.path.join(data_root, "margin")
    os.makedirs(dest, exist_ok=True)
    shutil.copy2(binary, os.path.join(dest, "margin"))
    os.chmod(os.path.join(dest, "margin"), 0o755)
    shutil.copytree(os.path.join(src, "params"), os.path.join(dest, "params"), dirs_exist_ok=True)


def _build_pepper(data_root, work, env, cc, cxx):
    src = os.path.join(work, "pepper")
    _fetch_tree(CODELOAD % ("kishwarshafin/pepper", PEPPER_COMMIT), src)
    bdir = os.path.join(work, "pepper-build")
    os.makedirs(bdir)
    cmake = _find_tool(["cmake"])
    args = [cmake, "-DCMAKE_BUILD_TYPE=Release", "-DPYTHON_EXECUTABLE=" + os.path.join(BIN, "python"),
            "-DCMAKE_PREFIX_PATH=" + PREFIX, "-DCMAKE_C_COMPILER=" + cc, "-DCMAKE_CXX_COMPILER=" + cxx]
    includes = sorted(glob.glob(os.path.join(PREFIX, "include", "python3.8*")))
    if includes:
        args.append("-DPYTHON_INCLUDE_DIR=" + includes[0])
    libs = sorted(glob.glob(os.path.join(PREFIX, "lib", "libpython3.8*.so*")) + glob.glob(os.path.join(PREFIX, "lib", "libpython3.8*.a")))
    if libs:
        args.append("-DPYTHON_LIBRARY=" + libs[0])
    _run(args + [src], bdir, env)
    _run([cmake, "--build", ".", "--target", "PEPPER", "PEPPER_VARIANT", "--parallel", "2"], bdir, env)
    site = os.path.join(data_root, "pepper", "site")
    os.makedirs(site, exist_ok=True)
    for pkgname in ("pepper", "pepper_variant"):
        shutil.copytree(os.path.join(src, pkgname), os.path.join(site, pkgname),
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"), dirs_exist_ok=True)
    for mod in ("PEPPER", "PEPPER_VARIANT"):
        matches = [p for p in glob.glob(os.path.join(bdir, "**", "*.so"), recursive=True)
                   if os.path.basename(p).split(".")[0] == mod]
        if not matches:
            raise RuntimeError("pepper build did not produce %s extension module" % mod)
        dest = os.path.join(site, mod.lower(), "build")
        os.makedirs(dest, exist_ok=True)
        shutil.copy2(matches[0], os.path.join(dest, os.path.basename(matches[0])))
        open(os.path.join(dest, "__init__.py"), "w").close()


def _extract_layer(layer, data_root, token):
    digest = layer["digest"]
    url = "https://registry-1.docker.io/v2/kishwars/pepper_deepvariant/blobs/" + digest
    tmp = os.path.join(tempfile.gettempdir(), "oxo-pepper-layer-" + digest.split(":")[-1][:16] + ".tgz")
    sys.stderr.write("PEPPER env build: fetching model layer %s (%d bytes)\n" % (digest[:19], layer["size"]))
    sys.stderr.flush()
    _download(url, tmp, size=layer["size"], sha256=digest.split(":")[-1],
              headers={"Authorization": "Bearer " + token, "User-Agent": "oxo-flow-pepper-installer/0.8.0"},
              timeout=1800, retries=3)
    try:
        with tarfile.open(tmp, "r:gz") as tf:
            for member in tf:
                if not member.isfile():
                    continue
                name = member.name.lstrip("./")
                if not any(name.startswith(prefix) for prefix in layer["prefixes"]):
                    continue
                rel = name[len("opt/"):] if name.startswith("opt/") else name
                target = os.path.abspath(os.path.join(data_root, rel))
                if not target.startswith(os.path.abspath(data_root) + os.sep):
                    continue
                os.makedirs(os.path.dirname(target), exist_ok=True)
                with tf.extractfile(member) as src, open(target, "wb") as out:
                    shutil.copyfileobj(src, out)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def _registry_token():
    url = "https://auth.docker.io/token?service=registry.docker.io&scope=repository:kishwars/pepper_deepvariant:pull"
    req = urllib.request.Request(url, headers={"User-Agent": "oxo-flow-pepper-installer/0.8.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return json.load(resp)["token"]


class BuildPyWithArtifacts(build_py):
    def run(self):
        super().run()
        data_root = os.path.join(self.build_lib, PKG, "data")
        os.makedirs(data_root, exist_ok=True)
        work = tempfile.mkdtemp(prefix="oxo-pepper-build-")
        try:
            env, cc, cxx = _tool_env()
            _fetch_dv_binaries(data_root)
            _build_margin(data_root, work, env, cc, cxx)
            _build_pepper(data_root, work, env, cc, cxx)
            layers = json.load(open(os.path.join(HERE, PKG, "layers.json"), encoding="utf-8"))
            token = _registry_token()
            for layer in layers["layers"]:
                _extract_layer(layer, data_root, token)
            missing = [rel for rel in layers["expected_files"] if not os.path.isfile(os.path.join(data_root, rel))]
            if missing:
                raise RuntimeError("PEPPER model layers did not contain expected files: %s" % ", ".join(missing))
        finally:
            shutil.rmtree(work, ignore_errors=True)


setup(
    name="oxo-pepper-r0-8",
    version="0.8.0",
    description="PEPPER-Margin-DeepVariant r0.8 CPU tool bundle installer for oxo-flow",
    license="MIT",
    packages=[PKG],
    python_requires=">=3.8,<3.9",
    zip_safe=False,
    cmdclass={"build": _TempBuild, "build_py": BuildPyWithArtifacts, "egg_info": _TempEggInfo},
    entry_points={
        "console_scripts": [
            "run_pepper_margin_deepvariant = %s.cli:run_pepper_margin_deepvariant_main" % PKG,
            "pepper_variant = %s.cli:pepper_variant" % PKG,
            "pepper = %s.cli:pepper" % PKG,
            "margin = %s.cli:margin" % PKG,
            "run_deepvariant = %s.cli:run_deepvariant_main" % PKG,
            "make_examples = %s.cli:make_examples" % PKG,
            "call_variants = %s.cli:call_variants" % PKG,
            "postprocess_variants = %s.cli:postprocess_variants" % PKG,
            "vcf_stats_report = %s.cli:vcf_stats_report" % PKG,
            "runtime_by_region_vis = %s.cli:runtime_by_region_vis" % PKG,
        ]
    },
)
