#!/usr/bin/env python3
"""Offline tests for the PEPPER installer's pinning/cache/extraction helpers."""
import base64
import hashlib
import importlib.util
import io
import json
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


def make_tar_bz2(members):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:bz2") as tf:
        for name, data in members:
            info = tarfile.TarInfo(name)
            info.size = len(data)
            info.mode = 0o644
            tf.addfile(info, io.BytesIO(data))
    return buf.getvalue()


def main():
    mod = load_setup_module()
    with tempfile.TemporaryDirectory(prefix="oxo-pepper-setup-test-") as tmp:
        # 1. CMake patching uses the verified staged htslib tree and pins the
        #    pybind11 fetch to the verified local archive.
        src = os.path.join(tmp, "src")
        mod_dir = os.path.join(src, "pepper", "modules")
        os.makedirs(mod_dir)
        with open(os.path.join(mod_dir, "htslib.cmake"), "w") as fh:
            fh.write("ExternalProject_Add(htslib\n"
                     "        URL https://github.com/samtools/htslib/releases/download/1.9/htslib-1.9.tar.bz2\n"
                     "        CONFIGURE_COMMAND autoconf && ./configure --prefix=${CMAKE_BINARY_DIR}/htslib "
                     "--disable-lzma --disable-s3 --disable-plugins --disable-bz2 --disable-libcurl\n"
                     "        PREFIX x)\n")
        with open(os.path.join(mod_dir, "pybind11.cmake"), "w") as fh:
            fh.write('set(PYBIND11_URL "https://github.com/pybind/pybind11/archive/v${PYBIND11_VERSION}.tar.gz")\n'
                     "file(DOWNLOAD ${PYBIND11_URL} ${PYBIND11_DOWNLOAD_PATH})\n"
                     "add_subdirectory(${PYBIND11_EXTRACTED_PATH})\n")
        staged = os.path.join(tmp, "staged-htslib")
        os.makedirs(staged)
        pyb = os.path.join(tmp, "pybind11-v2.6.2.tar.gz")
        open(pyb, "wb").write(b"p")
        mod._patch_pepper_cmake(src, staged, pyb)
        hts_text = open(os.path.join(mod_dir, "htslib.cmake")).read()
        pyb_text = open(os.path.join(mod_dir, "pybind11.cmake")).read()
        assert 'SOURCE_DIR "%s"' % staged in hts_text, hts_text
        assert 'DOWNLOAD_COMMAND ""' in hts_text, hts_text
        assert "https://github.com/samtools/htslib" not in hts_text, hts_text
        assert "--without-libdeflate" in hts_text, hts_text
        assert "EXPECTED_HASH SHA256=${PYBIND11_SHA256}" in pyb_text, pyb_text
        assert "https://github.com/pybind/pybind11" not in pyb_text, pyb_text
        assert ("add_subdirectory(${PYBIND11_EXTRACTED_PATH} "
                "${CMAKE_BINARY_DIR}/pybind11-build)") in pyb_text, pyb_text

        # 1a. Margin's CMake configure disables optional libdeflate so libhts.a
        #     only requires zlib (matching the upstream container build).
        margin_src = os.path.join(tmp, "margin-src")
        os.makedirs(margin_src)
        with open(os.path.join(margin_src, "CMakeLists.txt"), "w") as fh:
            fh.write("add_custom_command(\n"
                     "        COMMAND ./configure --disable-lzma --disable-s3 "
                     "--disable-plugins --disable-bz2 --disable-libcurl\n"
                     ")\n")
        mod._patch_margin_cmake(margin_src)
        margin_text = open(os.path.join(margin_src, "CMakeLists.txt")).read()
        assert "--without-libdeflate" in margin_text, margin_text

        # 1b. htslib aux staging fails closed and applies the autoconf 2.71
        #     canonical-host fix before CMake runs.
        aux = os.path.join(tmp, "automake-libdir")
        os.makedirs(aux)
        for name in mod.HTSLIB_AUX_FILES:
            path = os.path.join(aux, name)
            with open(path, "w") as fh:
                fh.write("#!/bin/sh\necho " + name + "\n")
            os.chmod(path, 0o755)
        hs = os.path.join(tmp, "htslib-prep")
        os.makedirs(os.path.join(hs, "htslib"))
        with open(os.path.join(hs, "configure.ac"), "w") as fh:
            fh.write("AC_INIT([x], [1])\n" + mod.HTSLIB_HOST_ALIAS_OLD + "  *-linux*) ;;\nesac\n")
        open(os.path.join(hs, "htslib", "hts.h"), "w").write("/* h */\n")
        mod._prepare_htslib(hs, aux)
        ac = open(os.path.join(hs, "configure.ac")).read()
        assert "basic_host=${host_alias:-unknown-`uname -s`}" in ac, ac
        assert "host_alias=unknown-" not in ac, ac
        for name in mod.HTSLIB_AUX_FILES:
            path = os.path.join(hs, name)
            assert os.path.getsize(path) > 0 and os.access(path, os.X_OK), path
        os.remove(os.path.join(aux, "config.sub"))
        try:
            mod._stage_htslib_aux(hs, aux)
        except RuntimeError as exc:
            assert "config.sub" in str(exc), str(exc)
        else:
            raise AssertionError("missing config.sub was accepted")
        open(os.path.join(aux, "config.sub"), "w").close()
        try:
            mod._validate_htslib_aux(aux)
        except RuntimeError as exc:
            assert "config.sub" in str(exc), str(exc)
        else:
            raise AssertionError("empty config.sub was accepted")
        try:
            mod._stage_htslib_aux(os.path.join(tmp, "nope"), aux)
        except RuntimeError:
            pass
        else:
            raise AssertionError("missing htslib source directory was accepted")
        bad = os.path.join(tmp, "bad-htslib")
        os.makedirs(bad)
        open(os.path.join(bad, "configure.ac"), "w").write("AC_INIT([x], [1])\n")
        try:
            mod._patch_htslib_configure_ac(bad)
        except RuntimeError:
            pass
        else:
            raise AssertionError("unexpected htslib configure.ac was accepted")
        with open(os.path.join(aux, "config.sub"), "w") as fh:
            fh.write("#!/bin/sh\n")
        os.chmod(os.path.join(aux, "config.sub"), 0o755)
        class _Proc(object):
            returncode = 0
            stdout = (aux + "\n").encode()
            stderr = b""
        old_find, old_run = mod._find_tool, mod.subprocess.run
        try:
            mod._find_tool = lambda names: "/fake/automake"
            mod.subprocess.run = lambda *a, **k: _Proc()
            assert mod._automake_aux_dir({}) == os.path.abspath(aux)
            os.remove(os.path.join(aux, "missing"))
            try:
                mod._automake_aux_dir({})
            except RuntimeError as exc:
                assert "missing" in str(exc), str(exc)
            else:
                raise AssertionError("automake libdir missing aux file accepted")
        finally:
            mod._find_tool, mod.subprocess.run = old_find, old_run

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
        bz2_archive = make_tar_bz2([("demo-bz2/README", b"bz2")])
        bz2_path = os.path.join(tmp, "demo.tar.bz2")
        open(bz2_path, "wb").write(bz2_archive)
        bz2_dest = os.path.join(tmp, "tree-bz2")
        mod._extract_archive(bz2_path, bz2_dest, "demo.tar.bz2")
        assert open(os.path.join(bz2_dest, "README"), "rb").read() == b"bz2"

        # 2b. Pinned DeepVariant zipapp cache hits avoid a network download.
        dv_bytes = b"fake-zipapp"
        dv_md5 = base64.b64encode(hashlib.md5(dv_bytes).digest()).decode()
        dv_cache = os.path.join(tmp, "dv-cache")
        os.makedirs(dv_cache)
        with open(os.path.join(dv_cache, mod._dv_cache_name(dv_md5)), "wb") as fh:
            fh.write(dv_bytes)
        dv_here = os.path.join(tmp, "dv-site")
        os.makedirs(os.path.join(dv_here, mod.PKG))
        with open(os.path.join(dv_here, mod.PKG, "artifacts.json"), "w") as fh:
            json.dump({"objects": [{"url": "https://invalid.example/unused.zip",
                                    "path": "bin/demo.zip",
                                    "size": len(dv_bytes),
                                    "md5": dv_md5}]}, fh)
        old_here = mod.HERE
        mod.HERE = dv_here
        try:
            mod._fetch_dv_binaries(os.path.join(tmp, "dv-data"), cache_root=dv_cache)
        finally:
            mod.HERE = old_here
        assert open(os.path.join(tmp, "dv-data", "dv", "bin", "demo.zip"), "rb").read() == dv_bytes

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
