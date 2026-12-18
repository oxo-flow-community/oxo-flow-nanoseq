"""Console entry points for the conda-installed DeepVariant 1.4.0.

The official release binaries are Python zipapps installed under ``data/bin``
by ``setup.py`` and run with this environment's Python and TensorFlow.
"""
import os
import sys

_DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def _run_zipapp(name):
    zip_path = os.path.join(_DATA_DIR, "bin", name + ".zip")
    if not os.path.exists(zip_path):
        sys.exit("deepvariant 1.4.0: missing bundled binary %s" % zip_path)
    prefix = sys.prefix
    lib_dir = os.path.join(prefix, "lib")
    old = os.environ.get("LD_LIBRARY_PATH", "")
    os.environ["LD_LIBRARY_PATH"] = lib_dir + ((":" + old) if old else "")
    os.execv(sys.executable, [sys.executable, zip_path] + sys.argv[1:])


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
    from . import run_deepvariant

    run_deepvariant.app.run(run_deepvariant.main)
