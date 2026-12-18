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
outbound access. Every fetched source archive is pinned by exact size + SHA-256
and the CMake modules are patched to use the verified local copies; the pinned
automake package supplies the autotools auxiliary scripts staged into both
htslib trees (and htslib's configure.ac gets the upstream 1.17 host-alias fix)
so autoconf 2.71-generated configure scripts run cleanly; htslib configure
flags disable optional system libdeflate so the static libhts.a links only
against zlib (matching the upstream container build); Docker model layers
are pinned by digest + size; GCS DeepVariant zipapps are pinned by
generation + md5 + size. Build-time login-side egress is therefore required to
GitHub (codeload/release assets), Google storage.googleapis.com, and
auth.docker.io/registry-1.docker.io, in addition to conda/PyPI. Set
OXO_PEPPER_ARTIFACT_CACHE=<dir> to reuse verified source archives, DeepVariant
zipapps and model layers (keyed by sha256, or dv-<md5hex> for the zipapps).
Download/configure/compile timeouts default to 300/600/1800 s and can be
overridden by OXO_PEPPER_DOWNLOAD_TIMEOUT, OXO_PEPPER_CONFIGURE_TIMEOUT, and
OXO_PEPPER_BUILD_TIMEOUT. Licenses are in LICENSES/.
"""
import atexit
import base64
import glob
import hashlib
import json
import os
import posixpath
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.parse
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

# Every build-time fetched source artifact is pinned by exact size + SHA-256.
PEPPER_TREE = {
    "url": CODELOAD % ("kishwarshafin/pepper", PEPPER_COMMIT),
    "size": 3167714,
    "sha256": "d8bd6e6c1fb88ca4be20d4c8e582bf740609125d25cc869c10e630e7c1fdfa7c",
}
MARGIN_TREE = {
    "url": CODELOAD % ("UCSC-nanopore-cgl/margin", MARGIN_COMMIT),
    "size": 6559144,
    "sha256": "595b2c9850b0bf2f32790f066d91a38289aedaa421ab2c24105ab5f9ac3aed00",
}
HTSLIB_TREE = {
    "url": CODELOAD % ("samtools/htslib", HTSLIB_COMMIT),
    "size": 1285984,
    "sha256": "ce1f330d7ffb5a90005557da54cd9a30cbe5642376e55b95523ae7a49a2db4cd",
}
SONLIB_TREE = {
    "url": CODELOAD % ("benedictpaten/sonLib", SONLIB_COMMIT),
    "size": 278957,
    "sha256": "b9993a19e440eca6fa498c2e0ee0ec466c2a18d651455a39da322eba6b31b7ff",
}
# Source archives used by PEPPER's own CMake modules, staged, verified,
# extracted and patched here so CMake never pulls an unverified remote URL.
HTSLIB_1_9 = {
    "url": "https://github.com/samtools/htslib/releases/download/1.9/htslib-1.9.tar.bz2",
    "size": 1178859,
    "sha256": "e04b877057e8b3b8425d957f057b42f0e8509173621d3eccaedd0da607d9929a",
}
PYBIND11_2_6_2 = {
    "url": "https://github.com/pybind/pybind11/archive/v2.6.2.tar.gz",
    "size": 647954,
    "sha256": "8ff2fff22df038f5cd02cea8af56622bc67f5b64534f1b83b9f133b8366acff2",
}

# htslib's configure.ac uses AC_SYS_LARGEFILE; autoconf 2.71 makes that require
# AC_CANONICAL_HOST, so the generated configure needs config.guess/config.sub.
# Both pinned htslib trees ship configure.ac but omit these generated aux files
# (and the htslib 1.9 release tarball omits them too).  Stage the copies from
# the pinned conda automake package instead of downloading anything at build
# time; fail closed if any file is missing.
HTSLIB_AUX_FILES = (
    "config.guess",
    "config.sub",
    "install-sh",
    "missing",
    "compile",
    "depcomp",
)
# htslib assigned its OS-detection fallback to $host_alias, which autoconf
# 2.71's canonical-host check then tries to canonicalize as "unknown-Linux"
# and rejects.  Upstream htslib 1.17 fixed this by using a separate
# basic_host variable; apply the same fix to both pinned trees.
HTSLIB_HOST_ALIAS_OLD = (
    'test -n "$host_alias" || host_alias=unknown-`uname -s`\n'
    'AC_MSG_CHECKING([shared library type for $host_alias])\n'
    'case $host_alias in\n'
)
HTSLIB_HOST_ALIAS_NEW = (
    'basic_host=${host_alias:-unknown-`uname -s`}\n'
    'AC_MSG_CHECKING([shared library type for $basic_host])\n'
    'case $basic_host in\n'
)
AUX_TIMEOUT = 60

DOWNLOAD_TIMEOUT = int(os.environ.get("OXO_PEPPER_DOWNLOAD_TIMEOUT", "300"))
CONFIGURE_TIMEOUT = int(os.environ.get("OXO_PEPPER_CONFIGURE_TIMEOUT", "600"))
BUILD_TIMEOUT = int(os.environ.get("OXO_PEPPER_BUILD_TIMEOUT", "1800"))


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
    include = os.path.join(PREFIX, "include")
    # The conda compiler does not search $PREFIX/include or $PREFIX/lib by
    # itself (that normally comes from conda activation scripts, which pip's
    # build-isolation subprocess does not source).  CPATH/LIBRARY_PATH make
    # autoconf's zlib checks and CMake's htslib/Margin/PEPPER compiles resolve
    # the env's pinned headers and libraries.
    env["CPATH"] = include + ((":" + env["CPATH"]) if env.get("CPATH") else "")
    env["LIBRARY_PATH"] = lib + ((":" + env["LIBRARY_PATH"]) if env.get("LIBRARY_PATH") else "")
    env["LD_LIBRARY_PATH"] = lib + ((":" + env["LD_LIBRARY_PATH"]) if env.get("LD_LIBRARY_PATH") else "")
    return env, cc, cxx


def _validate_htslib_aux(aux_dir):
    missing, empty = [], []
    for name in HTSLIB_AUX_FILES:
        path = os.path.join(aux_dir, name)
        if not os.path.isfile(path):
            missing.append(name)
        elif os.path.getsize(path) == 0:
            empty.append(name)
    if missing or empty:
        details = []
        if missing:
            details.append("missing: " + ", ".join(missing))
        if empty:
            details.append("empty: " + ", ".join(empty))
        raise RuntimeError(
            "PEPPER env build: required htslib autotools auxiliary files are "
            "unavailable in %s (%s); is the pinned automake package installed?"
            % (aux_dir, "; ".join(details)))


def _automake_aux_dir(env):
    automake = _find_tool(["automake"])
    try:
        proc = subprocess.run(
            [automake, "--print-libdir"], cwd=HERE, env=env,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=AUX_TIMEOUT)
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise RuntimeError("PEPPER env build: could not run %s --print-libdir: %s" % (automake, exc))
    if proc.returncode != 0:
        detail = proc.stderr.decode("utf-8", "replace").strip()
        raise RuntimeError("PEPPER env build: automake --print-libdir failed (rc=%d): %s"
                           % (proc.returncode, detail))
    libdir = proc.stdout.decode("utf-8", "replace").strip()
    if not libdir:
        raise RuntimeError("PEPPER env build: automake --print-libdir returned an empty path")
    aux_dir = os.path.abspath(libdir)
    if not os.path.isdir(aux_dir):
        raise RuntimeError("PEPPER env build: automake libdir does not exist: %s" % aux_dir)
    _validate_htslib_aux(aux_dir)
    return aux_dir


def _stage_htslib_aux(src, aux_dir):
    if not os.path.isdir(src):
        raise RuntimeError("PEPPER env build: htslib source directory missing: %s" % src)
    aux_dir = os.path.abspath(aux_dir)
    _validate_htslib_aux(aux_dir)
    for name in HTSLIB_AUX_FILES:
        source = os.path.join(aux_dir, name)
        target = os.path.join(src, name)
        tmp = target + ".tmp"
        shutil.copyfile(source, tmp)
        os.chmod(tmp, 0o755)
        os.replace(tmp, target)
    for name in HTSLIB_AUX_FILES:
        target = os.path.join(src, name)
        if (not os.path.isfile(target) or os.path.getsize(target) == 0
                or not os.access(target, os.X_OK)):
            raise RuntimeError("PEPPER env build: failed to stage executable htslib "
                               "auxiliary file: %s" % target)


def _patch_htslib_configure_ac(src):
    configure_ac = os.path.join(src, "configure.ac")
    if not os.path.isfile(configure_ac):
        raise RuntimeError("PEPPER env build: htslib source tree is missing configure.ac: %s" % src)
    with open(configure_ac, encoding="utf-8") as fh:
        text = fh.read()
    text = _replace_once(text, HTSLIB_HOST_ALIAS_OLD, HTSLIB_HOST_ALIAS_NEW,
                         "htslib configure.ac host-alias block")
    with open(configure_ac, "w", encoding="utf-8") as fh:
        fh.write(text)


def _prepare_htslib(src, aux_dir):
    if not os.path.isdir(src):
        raise RuntimeError("PEPPER env build: htslib source directory missing: %s" % src)
    _patch_htslib_configure_ac(src)
    _stage_htslib_aux(src, aux_dir)


def _run(cmd, cwd, env, timeout=BUILD_TIMEOUT):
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


def _cache_root():
    root = os.environ.get("OXO_PEPPER_ARTIFACT_CACHE")
    return os.path.abspath(root) if root else None


def _cache_path(cache_root, sha256):
    return os.path.join(cache_root, sha256) if cache_root else None


def _atomic_copy(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=".cache-", suffix=".part", dir=os.path.dirname(dst))
    os.close(fd)
    try:
        shutil.copyfile(src, tmp)
        os.replace(tmp, dst)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def _download(url, dest, size=None, md5=None, sha256=None, headers=None, timeout=DOWNLOAD_TIMEOUT, retries=3):
    if _verify(dest, size, md5, sha256):
        return
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    last = None
    for attempt in range(1, retries + 1):
        fd, tmp = tempfile.mkstemp(prefix=".download-", suffix=".part", dir=os.path.dirname(dest))
        os.close(fd)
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


def _fetch_pinned(url, dest, size, sha256, label, headers=None, timeout=DOWNLOAD_TIMEOUT, retries=3, cache_root=None):
    if not size or not sha256:
        raise RuntimeError("refusing to fetch unpinned artifact: %s" % label)
    if _verify(dest, size=size, sha256=sha256):
        return dest
    cached = _cache_path(cache_root, sha256)
    if cached and _verify(cached, size=size, sha256=sha256):
        sys.stderr.write("PEPPER env build: using cached %s\n" % label)
        sys.stderr.flush()
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        _atomic_copy(cached, dest)
        if not _verify(dest, size=size, sha256=sha256):
            raise RuntimeError("cache copy failed verification: %s" % label)
        return dest
    _download(url, dest, size=size, sha256=sha256, headers=headers, timeout=timeout, retries=retries)
    if not _verify(dest, size=size, sha256=sha256):
        raise RuntimeError("downloaded artifact failed verification: %s" % label)
    if cached:
        try:
            _atomic_copy(dest, cached)
        except OSError as exc:
            sys.stderr.write("PEPPER env build: WARN could not populate artifact cache %s: %s\n" % (cached, exc))
            sys.stderr.flush()
    return dest


def _extract_archive(archive, dest, label):
    """Safely extract a pinned tar archive (any compression) with the top dir stripped."""
    os.makedirs(dest, exist_ok=True)
    dest_abs = os.path.abspath(dest)
    with tarfile.open(archive, "r:*") as tf:
        for member in tf.getmembers():
            raw = member.name
            if not raw or raw.startswith("/") or ".." in raw.split("/"):
                raise RuntimeError("unsafe archive member in %s: %r" % (label, raw))
            parts = raw.split("/", 1)
            if len(parts) < 2 or not parts[1]:
                continue
            rel = posixpath.normpath(parts[1])
            if rel in (".", "..") or rel.startswith("../") or rel.startswith("/"):
                raise RuntimeError("unsafe archive member in %s: %r" % (label, raw))
            target = os.path.abspath(os.path.join(dest, rel))
            if not (target == dest_abs or target.startswith(dest_abs + os.sep)):
                raise RuntimeError("archive member escapes destination in %s: %r" % (label, raw))
            if member.isdir():
                os.makedirs(target, exist_ok=True)
            elif member.isfile():
                os.makedirs(os.path.dirname(target), exist_ok=True)
                with tf.extractfile(member) as src, open(target, "wb") as out:
                    shutil.copyfileobj(src, out)
                os.chmod(target, member.mode & 0o777)
            elif member.issym():
                link = member.linkname
                if link.startswith("/") or ".." in link.split("/"):
                    raise RuntimeError("unsafe symlink in %s: %r" % (label, raw))
                os.makedirs(os.path.dirname(target), exist_ok=True)
                if not os.path.lexists(target):
                    os.symlink(link, target)
            elif member.islnk():
                raise RuntimeError("hard links are not supported in %s: %r" % (label, raw))


def _fetch_tree(artifact, dest, work, cache_root=None):
    """Fetch a pinned GitHub codeload tarball and extract it with the top dir stripped."""
    staging = tempfile.mkdtemp(prefix="fetch-", dir=work)
    try:
        archive = os.path.join(staging, "source.tar.gz")
        _fetch_pinned(artifact["url"], archive, artifact["size"], artifact["sha256"],
                      artifact["url"], cache_root=cache_root)
        _extract_archive(archive, dest, artifact["url"])
    finally:
        shutil.rmtree(staging, ignore_errors=True)


def _dv_cache_name(md5_b64):
    return "dv-" + base64.b64decode(md5_b64).hex()


def _fetch_dv_binaries(data_root, cache_root=None):
    manifest = json.load(open(os.path.join(HERE, PKG, "artifacts.json"), encoding="utf-8"))
    for obj in manifest["objects"]:
        dest = os.path.join(data_root, "dv", obj["path"])
        cached = _cache_path(cache_root, _dv_cache_name(obj["md5"]))
        if cached and _verify(cached, size=obj["size"], md5=obj["md5"]):
            sys.stderr.write("PEPPER env build: using cached DeepVariant 1.3.0 %s\n" % obj["path"])
            sys.stderr.flush()
            os.makedirs(os.path.dirname(dest), exist_ok=True)
            _atomic_copy(cached, dest)
            if not _verify(dest, size=obj["size"], md5=obj["md5"]):
                raise RuntimeError("DeepVariant 1.3.0 cache copy failed verification: %s" % obj["path"])
            continue
        sys.stderr.write("PEPPER env build: fetching DeepVariant 1.3.0 %s\n" % obj["path"])
        sys.stderr.flush()
        _download(obj["url"], dest, size=obj["size"], md5=obj["md5"], timeout=DOWNLOAD_TIMEOUT)
        if not _verify(dest, size=obj["size"], md5=obj["md5"]):
            raise RuntimeError("DeepVariant 1.3.0 artifact failed verification: %s" % obj["path"])
        if cached:
            try:
                _atomic_copy(dest, cached)
            except OSError as exc:
                sys.stderr.write("PEPPER env build: WARN could not populate artifact cache %s: %s\n"
                                 % (cached, exc))
                sys.stderr.flush()


def _replace_once(text, old, new, label):
    if text.count(old) != 1:
        raise RuntimeError("unexpected upstream %s; cannot pin build artifact" % label)
    return text.replace(old, new)


def _file_url(path):
    return "file://" + urllib.parse.quote(os.path.abspath(path))


def _cmake_path(path):
    return os.path.abspath(path).replace("\\", "/").replace('"', '\\"')


def _patch_pepper_cmake(src, staged_htslib, pybind_archive):
    htslib_cmake = os.path.join(src, "pepper", "modules", "htslib.cmake")
    text = open(htslib_cmake, encoding="utf-8").read()
    old = ("URL https://github.com/samtools/htslib/releases/download/1.9/"
           "htslib-1.9.tar.bz2\n")
    new = ('SOURCE_DIR "%s"\n'
           '        DOWNLOAD_COMMAND ""\n' % _cmake_path(staged_htslib))
    text = _replace_once(text, old, new, "htslib.cmake URL")
    old_cfg = ("./configure --prefix=${CMAKE_BINARY_DIR}/htslib --disable-lzma "
               "--disable-s3 --disable-plugins --disable-bz2 --disable-libcurl")
    new_cfg = old_cfg + " --without-libdeflate"
    text = _replace_once(text, old_cfg, new_cfg, "htslib.cmake configure flags")
    open(htslib_cmake, "w", encoding="utf-8").write(text)

    pybind_cmake = os.path.join(src, "pepper", "modules", "pybind11.cmake")
    text = open(pybind_cmake, encoding="utf-8").read()
    old_url = 'set(PYBIND11_URL "https://github.com/pybind/pybind11/archive/v${PYBIND11_VERSION}.tar.gz")'
    new_url = 'set(PYBIND11_URL "%s")\nset(PYBIND11_SHA256 "%s")' % (
        _file_url(pybind_archive), PYBIND11_2_6_2["sha256"])
    text = _replace_once(text, old_url, new_url, "pybind11.cmake URL")
    old_dl = "file(DOWNLOAD ${PYBIND11_URL} ${PYBIND11_DOWNLOAD_PATH})"
    new_dl = ("file(DOWNLOAD ${PYBIND11_URL} ${PYBIND11_DOWNLOAD_PATH}\n"
              "        EXPECTED_HASH SHA256=${PYBIND11_SHA256})")
    text = _replace_once(text, old_dl, new_dl, "pybind11.cmake download")
    old_add = "add_subdirectory(${PYBIND11_EXTRACTED_PATH})"
    new_add = ("add_subdirectory(${PYBIND11_EXTRACTED_PATH} "
               "${CMAKE_BINARY_DIR}/pybind11-build)")
    text = _replace_once(text, old_add, new_add, "pybind11.cmake add_subdirectory")
    open(pybind_cmake, "w", encoding="utf-8").write(text)


def _patch_margin_cmake(src):
    cmake = os.path.join(src, "CMakeLists.txt")
    if not os.path.isfile(cmake):
        raise RuntimeError("margin source tree is missing CMakeLists.txt")
    text = open(cmake, encoding="utf-8").read()
    old = ("COMMAND ./configure --disable-lzma --disable-s3 --disable-plugins "
           "--disable-bz2 --disable-libcurl")
    new = old + " --without-libdeflate"
    open(cmake, "w", encoding="utf-8").write(
        _replace_once(text, old, new, "margin CMakeLists.txt htslib configure flags"))


def _build_margin(data_root, work, env, cc, cxx, aux_dir, cache_root=None):
    src = os.path.join(work, "margin")
    _fetch_tree(MARGIN_TREE, src, work, cache_root=cache_root)
    htslib_src = os.path.join(src, "externalTools", "htslib")
    _fetch_tree(HTSLIB_TREE, htslib_src, work, cache_root=cache_root)
    _fetch_tree(SONLIB_TREE, os.path.join(src, "externalTools", "sonLib"), work, cache_root=cache_root)
    if not os.path.isfile(os.path.join(src, "CMakeLists.txt")):
        raise RuntimeError("margin source tree is missing CMakeLists.txt")
    _patch_margin_cmake(src)
    _prepare_htslib(htslib_src, aux_dir)
    bdir = os.path.join(work, "margin-build")
    os.makedirs(bdir)
    cmake = _find_tool(["cmake"])
    _run([cmake, "-DCMAKE_BUILD_TYPE=Release", "-DCMAKE_C_COMPILER=" + cc, "-DCMAKE_CXX_COMPILER=" + cxx,
          "-DCMAKE_PREFIX_PATH=" + PREFIX, "-DZLIB_ROOT=" + PREFIX, "-DHDF5_ROOT=" + PREFIX, src],
         bdir, env, timeout=CONFIGURE_TIMEOUT)
    _run([cmake, "--build", ".", "--target", "margin", "--parallel", "2"], bdir, env, timeout=BUILD_TIMEOUT)
    binary = os.path.join(bdir, "margin")
    if not os.path.isfile(binary):
        raise RuntimeError("margin build did not produce %s" % binary)
    dest = os.path.join(data_root, "margin")
    os.makedirs(dest, exist_ok=True)
    shutil.copy2(binary, os.path.join(dest, "margin"))
    os.chmod(os.path.join(dest, "margin"), 0o755)
    shutil.copytree(os.path.join(src, "params"), os.path.join(dest, "params"), dirs_exist_ok=True)


def _build_pepper(data_root, work, env, cc, cxx, aux_dir, cache_root=None):
    src = os.path.join(work, "pepper")
    _fetch_tree(PEPPER_TREE, src, work, cache_root=cache_root)
    if not os.path.isfile(os.path.join(src, "CMakeLists.txt")):
        raise RuntimeError("pepper source tree is missing CMakeLists.txt")
    htslib_archive = os.path.join(work, "htslib-1.9.tar.bz2")
    pybind_archive = os.path.join(work, "pybind11-v2.6.2.tar.gz")
    _fetch_pinned(HTSLIB_1_9["url"], htslib_archive, HTSLIB_1_9["size"], HTSLIB_1_9["sha256"],
                  "htslib-1.9.tar.bz2", cache_root=cache_root)
    _fetch_pinned(PYBIND11_2_6_2["url"], pybind_archive, PYBIND11_2_6_2["size"], PYBIND11_2_6_2["sha256"],
                  "pybind11 v2.6.2", cache_root=cache_root)
    staged_htslib = os.path.join(work, "pepper-htslib-1.9")
    _extract_archive(htslib_archive, staged_htslib, "htslib-1.9.tar.bz2")
    for required in ("configure.ac", "Makefile", "htslib/hts.h"):
        if not os.path.isfile(os.path.join(staged_htslib, required)):
            raise RuntimeError("htslib-1.9 source tree is missing %s" % required)
    _prepare_htslib(staged_htslib, aux_dir)
    _patch_pepper_cmake(src, staged_htslib, pybind_archive)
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
    _run(args + [src], bdir, env, timeout=CONFIGURE_TIMEOUT)
    _run([cmake, "--build", ".", "--target", "PEPPER", "PEPPER_VARIANT", "--parallel", "2"],
         bdir, env, timeout=BUILD_TIMEOUT)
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


def _extract_layer(layer, data_root, work, cache_root, token_provider):
    digest = layer["digest"]
    if not digest.startswith("sha256:"):
        raise RuntimeError("unsupported Docker layer digest: %s" % digest)
    sha256 = digest.split(":", 1)[1]
    size = layer["size"]
    url = "https://registry-1.docker.io/v2/kishwars/pepper_deepvariant/blobs/" + digest
    layer_dir = tempfile.mkdtemp(prefix="layer-", dir=work)
    try:
        tmp = os.path.join(layer_dir, "layer.tgz")
        cached = _cache_path(cache_root, sha256)
        headers = {"User-Agent": "oxo-flow-pepper-installer/0.8.0"}
        if not (cached and _verify(cached, size=size, sha256=sha256)):
            headers["Authorization"] = "Bearer " + token_provider()
        sys.stderr.write("PEPPER env build: fetching model layer %s (%d bytes)\n" % (digest[:19], size))
        sys.stderr.flush()
        _fetch_pinned(url, tmp, size, sha256, "model layer " + digest[:19],
                      headers=headers, timeout=DOWNLOAD_TIMEOUT, retries=3, cache_root=cache_root)
        data_abs = os.path.abspath(data_root)
        with tarfile.open(tmp, "r:gz") as tf:
            for member in tf:
                if not member.isfile():
                    continue
                raw = member.name
                if not raw or raw.startswith("/") or ".." in raw.split("/"):
                    raise RuntimeError("unsafe layer member: %r" % member.name)
                name = posixpath.normpath(raw)
                if name in (".", "..") or name.startswith("../") or name.startswith("/") or "/../" in name:
                    raise RuntimeError("unsafe layer member: %r" % member.name)
                if not any(name == prefix or name.startswith(prefix + "/") or name.startswith(prefix + ".")
                           for prefix in layer["prefixes"]):
                    continue
                rel = name[len("opt/"):] if name.startswith("opt/") else name
                rel = posixpath.normpath(rel)
                if rel in (".", "..") or rel.startswith("../") or rel.startswith("/"):
                    raise RuntimeError("unsafe layer member path: %r" % member.name)
                target = os.path.abspath(os.path.join(data_root, rel))
                if not target.startswith(data_abs + os.sep):
                    raise RuntimeError("layer member escapes data dir: %r" % member.name)
                os.makedirs(os.path.dirname(target), exist_ok=True)
                with tf.extractfile(member) as src, open(target, "wb") as out:
                    shutil.copyfileobj(src, out)
                os.chmod(target, member.mode & 0o777)
    finally:
        shutil.rmtree(layer_dir, ignore_errors=True)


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
        cache_root = _cache_root()
        try:
            env, cc, cxx = _tool_env()
            aux_dir = _automake_aux_dir(env)
            _fetch_dv_binaries(data_root, cache_root=cache_root)
            _build_margin(data_root, work, env, cc, cxx, aux_dir, cache_root=cache_root)
            _build_pepper(data_root, work, env, cc, cxx, aux_dir, cache_root=cache_root)
            layers = json.load(open(os.path.join(HERE, PKG, "layers.json"), encoding="utf-8"))
            for layer in layers["layers"]:
                _extract_layer(layer, data_root, work, cache_root, _registry_token)
            missing = [rel for rel in layers["expected_files"]
                       if not os.path.isfile(os.path.join(data_root, rel))
                       or os.path.getsize(os.path.join(data_root, rel)) <= 0]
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
