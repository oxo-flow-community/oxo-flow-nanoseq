"""Console entry points for the conda-installed PEPPER-Margin-DeepVariant."""
import os
import sys

_DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def _set_lib_path():
    old = os.environ.get("LD_LIBRARY_PATH", "")
    lib = os.path.join(sys.prefix, "lib")
    os.environ["LD_LIBRARY_PATH"] = lib + ((":" + old) if old else "")


def _run_zipapp(name):
    zip_path = os.path.join(_DATA_DIR, "dv", "bin", name + ".zip")
    if not os.path.exists(zip_path):
        sys.exit("PEPPER env: missing DeepVariant 1.3.0 binary %s" % zip_path)
    _set_lib_path()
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


def margin():
    binary = os.path.join(_DATA_DIR, "margin", "margin")
    if not os.path.exists(binary):
        sys.exit("PEPPER env: missing built margin binary %s" % binary)
    _set_lib_path()
    os.execv(binary, [binary] + sys.argv[1:])


def _pepper_entry(module, func):
    site = os.path.join(_DATA_DIR, "pepper", "site")
    if site not in sys.path:
        sys.path.insert(0, site)
    _set_lib_path()
    mod = __import__(module, fromlist=[func])
    getattr(mod, func)()


def pepper_variant():
    _pepper_entry("pepper_variant.pepper_variant", "main")


def pepper():
    _pepper_entry("pepper.pepper", "main")


def run_pepper_margin_deepvariant_main():
    from .run_pepper_margin_deepvariant import main

    _set_lib_path()
    main()
