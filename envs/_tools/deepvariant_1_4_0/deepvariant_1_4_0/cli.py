"""Console entry points for the conda-installed DeepVariant 1.4.0.

The official release binaries are Bazel Python zipapps whose stub hardcodes
``PYTHON_BINARY`` to an absolute system interpreter path. This launcher
extracts the zipapp itself (preserving symlinks/modes) and runs the real
entry script with the environment's ``sys.executable`` and the Bazel-style
runfiles PYTHONPATH.
"""
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import zipfile

from .glibc_compat import patch_glibc229_libm

_DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

# Python 3.8 ignores PYTHONSAFEPATH; avoid putting the extracted script
# directory (or the caller's cwd) on sys.path by running the entry point via
# runpy after explicitly filtering sys.path.
_BOOTSTRAP = (
    "import os, runpy, sys\n"
    "main = sys.argv[1]\n"
    "extra = sys.argv[2:]\n"
    "script_dir = os.path.dirname(os.path.abspath(main))\n"
    "cwd = os.path.abspath(os.getcwd())\n"
    "sys.path[:] = [p for p in sys.path if p and os.path.abspath(p) not in (script_dir, cwd)]\n"
    "sys.argv = [main] + extra\n"
    "runpy.run_path(main, run_name='__main__')\n"
)


def _set_lib_path(env):
    old = env.get("LD_LIBRARY_PATH", "")
    lib = os.path.join(sys.prefix, "lib")
    env["LD_LIBRARY_PATH"] = lib + ((":" + old) if old else "")


def _extract_zip(zip_path, dest):
    with zipfile.ZipFile(zip_path) as zf:
        for info in zf.infolist():
            rel = info.filename
            if rel.startswith("/") or ".." in rel.split("/"):
                raise RuntimeError("unsafe zip member: %r" % rel)
            target = os.path.join(dest, rel)
            mode = info.external_attr >> 16
            if info.is_dir():
                os.makedirs(target, exist_ok=True)
            elif stat.S_ISLNK(mode):
                os.makedirs(os.path.dirname(target), exist_ok=True)
                link = zf.read(info).decode("utf-8")
                if os.path.lexists(target):
                    os.remove(target)
                os.symlink(link, target)
            else:
                os.makedirs(os.path.dirname(target), exist_ok=True)
                with zf.open(info) as src, open(target, "wb") as out:
                    shutil.copyfileobj(src, out)
                os.chmod(target, ((mode & 0o777) | 0o200) or 0o644)


def _run_zipapp(name):
    zip_path = os.path.join(_DATA_DIR, "bin", name + ".zip")
    if not os.path.exists(zip_path):
        sys.exit("deepvariant 1.4.0: missing bundled binary %s" % zip_path)
    with zipfile.ZipFile(zip_path) as zf:
        stub = zf.read("__main__.py").decode("utf-8", "replace")
    main_m = re.search(r"(?:main_)?rel_path\s*=\s*'([^']+)'", stub)
    imports_m = re.search(r"python_imports\s*=\s*'([^']*)'", stub)
    if not main_m:
        sys.exit("deepvariant 1.4.0: cannot locate entry-point rel_path in %s" % zip_path)
    main_rel = main_m.group(1)
    imports = imports_m.group(1) if imports_m else ""

    tmp = tempfile.mkdtemp(prefix="oxo-deepvariant-")
    try:
        _extract_zip(zip_path, tmp)
        for root, _dirs, files in os.walk(tmp):
            for fname in files:
                if fname.endswith("_message.so"):
                    patch_glibc229_libm(os.path.join(root, fname))
        module_space = os.path.join(tmp, "runfiles")
        main_filename = os.path.join(module_space, main_rel)
        if not os.path.exists(main_filename):
            sys.exit("deepvariant 1.4.0: missing entry point %s" % main_filename)
        entries = [module_space]
        entries += [os.path.join(module_space, p) for p in imports.split(":") if p]
        entries += sorted(
            os.path.join(module_space, d)
            for d in os.listdir(module_space)
            if os.path.isdir(os.path.join(module_space, d))
        )
        old = os.environ.get("PYTHONPATH")
        if old:
            entries += old.split(os.pathsep)
        seen, python_path = set(), []
        for entry in entries:
            if entry not in seen:
                seen.add(entry)
                python_path.append(entry)

        env = os.environ.copy()
        env["PYTHONPATH"] = os.pathsep.join(python_path)
        env["RUNFILES_DIR"] = module_space
        env["PYTHONSAFEPATH"] = "1"
        _set_lib_path(env)
        rc = subprocess.call([sys.executable, "-c", _BOOTSTRAP, main_filename] + sys.argv[1:], env=env)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    sys.exit(rc)


def make_examples():
    _run_zipapp("make_examples")


def call_variants():
    _run_zipapp("call_variants")


def postprocess_variants():
    _run_zipapp("postprocess_variants")


def vcf_stats_report():
    _run_zipapp("vcf_stats_report")


def runtime_by_region_vis():
    _run_zipapp("runtime_by_region_vis")


def run_deepvariant_main():
    _set_lib_path(os.environ)
    from . import run_deepvariant

    run_deepvariant.app.run(run_deepvariant.main)
