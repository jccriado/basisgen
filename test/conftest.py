"""Test tiers.

    python -m pytest -q test                # default: the fast set
    python -m pytest -q test --extended     # + the extended suite (test/extended)
    BASISGEN_EXTENDED=1 python -m pytest -q test   # the same

The extended suite (`test/extended`, see its README) covers many more
algebras, irreps, field types and options than the default set. Its cheap
cases run by default; those marked `extended` (most of them) only with
`--extended`. Use `-k` or a path to run a part of it, e.g.

    python -m pytest -q test/extended/test_pipeline_counts.py --extended -k G2

`BASISGEN_SLOW=1` and `BASISGEN_FEYNRULES=...` (opt-in tests) are
independent of this option.
"""

import os

import pytest


def pytest_addoption(parser):
    parser.addoption(
        "--extended", action="store_true", default=False,
        help="also run the extended suite (tests marked 'extended'); "
             "the same as BASISGEN_EXTENDED=1",
    )


def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "extended: part of the extended suite, run only with --extended "
        "(or BASISGEN_EXTENDED=1)",
    )


def extended_enabled(config):
    return bool(config.getoption("--extended")) or os.environ.get("BASISGEN_EXTENDED") == "1"


def pytest_collection_modifyitems(config, items):
    """Without --extended, the tests marked `extended` are deselected."""
    if extended_enabled(config):
        return
    kept, deselected = [], []
    for item in items:
        (deselected if item.get_closest_marker("extended") is not None else kept).append(item)
    if deselected:
        config.hook.pytest_deselected(items=deselected)
        items[:] = kept


def pytest_runtest_logreport(report):
    """With BASISGEN_TIMINGS=<file>, append "<seconds> <outcome> <test id>"
    for every test as it finishes (to find the slow cases of a long run
    without waiting for its end)."""
    path = os.environ.get("BASISGEN_TIMINGS")
    if path and report.when == "call":
        with open(path, "a") as stream:
            stream.write("%8.2f %s %s\n" % (report.duration, report.outcome, report.nodeid))
