"""The version of the package reaches the results."""

import importlib.metadata

from optbench import __version__
from optbench.quadratic import build_smoke
from optbench.statistics import build_statistics


def test_results_state_the_version_of_the_package():
    assert __version__ == importlib.metadata.version("optbench")
    for run in build_smoke()["runs"]:
        assert run["code_version"] == __version__
        assert run["provenance"]["code_version"] == __version__
    statistics = build_statistics(commit="", machine="validation")
    assert statistics["provenance"]["code_version"] == __version__
