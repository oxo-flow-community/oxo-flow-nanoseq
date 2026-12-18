#!/usr/bin/env python3
"""Offline tests for the PEPPER installer's pinning/cache/extraction helpers."""
import hashlib
import importlib.util
import io
import os
import sys
import tarfile
import tempfile
import types

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SETUP_PY = os.path.join(ROOT, "envs", "_tools", "pepper_r0_8", "setup.py")


def load_setup_module():
    """Import setup.py with a tiny setuptools stub (no build/install side effects)."""
    class _Cmd(object):
        pass

    class _BuildPy(_Cmd):
        pass

    class _Build(_Cmd):
        pass

    class _EggInfo(_Cmd):
        pass

    modules = {
        "setuptools": {},
        "setuptools.command": {},
        "setuptools.command.build_py": {"build_py": _BuildPy},
        "setuptools.command.build": {"build": _Build},
        "setuptools.command.egg_info": {"egg_info": _EggInfo},
    }
    old = {name: sys.modules.get(name) for name in modules}
    for name, attrs in modules.items():
        mod = types.ModuleType(name)
        mod.__path__ = []
        for key, value in attrs.items():
            setattr(mod, key, value)
        if name == "setuptools":
            mod.setup = lambda *a, **k: None
        sys.modules[name] = mod
    try:
        spec = importlib.util.spec_from_file_location("pepper_setup_under_test", SETUP_PY)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        for name, value in old.items():
            if value is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = value


def make_tar_gz(members):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        for name, data in members:
            info = tarfile.TarInfo(name)
            info.size = len(data)
            info.mode = 0o644
            tf.addfile(info, io.BytesIO(data))
    return buf.getvalue()


def main():
    mod = load_setup_module()
    with tempfile.TemporaryDirectory(prefix="oxo-pepper-setup-test-") as tmp:
        # 1. CMake patching pins both fetches to verified local files.
        src = os.path.join(tmp, "src")
        mod_dir = os.path.join(src, "pepper", "modules")
        os.makedirs(mod_dir)
        with open(os.path.join(mod_dir, "htslib.cmake"), "w") as fh:
            fh.write("ExternalProject_Add(htslib\n"
                     "        URL https://github.com/samtools/htslib/releases/download/1.9/htslib-1.9.tar.bz2\n"
                     "        PREFIX x)\n")
        with open(os.path.join(mod_dir, "pybind11.cmake"), "w") as fh:
            fh.write('set(PYBIND11_URL "https://github.com/pybind/pybind11/archive/v${PYBIND11_VERSION}.tar.gz")\n'
                     "file(DOWNLOAD ${PYBIND11_URL} ${PYBIND11_DOWNLOAD_PATH})\n")
        hts = os.path.join(tmp, "htslib-1.9.tar.bz2")
        pyb = os.path.join(tmp, "pybind11-v2.6.2.tar.gz")
        open(hts, "wb").write(b"h")
        open(pyb, "wb").write(b"p")
        mod._patch_pepper_cmake(src, hts, pyb)
        hts_text = open(os.path.join(mod_dir, "htslib.cmake")).read()
        pyb_text = open(os.path.join(mod_dir, "pybind11.cmake")).read()
        assert "URL_HASH SHA256=" + mod.HTSLIB_1_9["sha256"] in hts_text, hts_text
        assert "https://github.com/samtools/htslib" not in hts_text, hts_text
        assert "EXPECTED_HASH SHA256=${PYBIND11_SHA256}" in pyb_text, pyb_text
        assert "https://github.com/pybind/pybind11" not in pyb_text, pyb_text

        # 2. Pinned archive fetch + safe extraction from a content-addressed cache.
        archive = make_tar_gz([("demo-deadbeef/README", b"hello"), ("demo-deadbeef/sub/a.txt", b"a")])
        sha = hashlib.sha256(archive).hexdigest()
        cache = os.path.join(tmp, "cache")
        os.makedirs(cache)
        with open(os.path.join(cache, sha), "wb") as fh:
            fh.write(archive)
        work = os.path.join(tmp, "work")
        os.makedirs(work)
        dest = os.path.join(tmp, "tree")
        artifact = {"url": "https://invalid.example/unused.tar.gz", "size": len(archive), "sha256": sha}
        mod._fetch_tree(artifact, dest, work, cache_root=cache)
        assert open(os.path.join(dest, "README"), "rb").read() == b"hello"
        assert open(os.path.join(dest, "sub", "a.txt"), "rb").read() == b"a"

        # 3. Layer extraction uses cache without requesting a registry token and
        #    rejects unsafe member paths.
        layer_tar = make_tar_gz([("./opt/pepper_models/demo.txt", b"model"),
                                 ("opt/pepper_models/demo.extra", b"extra")])
        layer_sha = hashlib.sha256(layer_tar).hexdigest()
        with open(os.path.join(cache, layer_sha), "wb") as fh:
            fh.write(layer_tar)
        data_root = os.path.join(tmp, "data")
        layer = {"digest": "sha256:" + layer_sha, "size": len(layer_tar),
                 "prefixes": ["opt/pepper_models/demo"]}
        mod._extract_layer(layer, data_root, work, cache, lambda: (_ for _ in ()).throw(AssertionError("token requested on cache hit")))
        extracted = os.path.join(data_root, "pepper_models", "demo.txt")
        assert open(extracted, "rb").read() == b"model"
        assert open(os.path.join(data_root, "pepper_models", "demo.extra"), "rb").read() == b"extra"

        bad_tar = make_tar_gz([("../opt/pepper_models/escape.txt", b"bad")])
        bad_sha = hashlib.sha256(bad_tar).hexdigest()
        with open(os.path.join(cache, bad_sha), "wb") as fh:
            fh.write(bad_tar)
        bad_layer = {"digest": "sha256:" + bad_sha, "size": len(bad_tar),
                     "prefixes": ["opt/pepper_models/escape.txt"]}
        try:
            mod._extract_layer(bad_layer, data_root, work, cache, lambda: "unused")
        except RuntimeError:
            pass
        else:
            raise AssertionError("unsafe layer member was accepted")
        assert not os.path.exists(os.path.join(data_root, "pepper_models", "escape.txt"))

        # 4. A checksum mismatch fails closed.
        try:
            mod._fetch_pinned("file://" + os.path.join(tmp, "nope"), os.path.join(tmp, "out"),
                              1, "0" * 64, "bad artifact", cache_root=None)
        except Exception:
            pass
        else:
            raise AssertionError("unverifiable artifact did not fail")
    print("PEPPER setup.py helper tests PASS")


if __name__ == "__main__":
    main()
