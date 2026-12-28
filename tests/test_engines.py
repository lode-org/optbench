"""The saddle-code runner table.

Importing the table does not load libartn or TSASE. pyKMC and OPTIM
refuse with a concrete reason and write no file.
"""

from pathlib import Path

import pytest

from optbench.campaign import _check_stop, list_templates, resolve_problem, run
from optbench.engines import ENGINES, find, reasons
from optbench.engines.optim_search import available as optim_available
from optbench.engines.pykmc_search import available as pykmc_available

ROOT = Path(__file__).resolve().parents[1]


def test_named_engines_are_in_the_table():
    assert list(ENGINES) == [
        "partn",
        "tsase",
        "optim",
        "pykmc",
        "lammps",
        "dlfind",
        "compass",
        "pysisyphus",
        "molecular-gpridge",
        "molecular-catlearn",
        "molecular-optim",
        "molecular-eon-neb",
        "molecular-eon-dimer",
        "molecular-sella",
        "molecular-ase-dimer",
        "molecular-pysis-prfo",
        "molecular-pysis-dimer",
        "molecular-geometric-ts",
        "molecular-geometric-neb",
        "recorded-string-mlfsm",
        "recorded-string-fsm",
        "recorded-string-pygsm-de",
        "recorded-string-pygsm-se",
        "recorded-endpoint-matrix",
        "recorded-native-boards",
        "recorded-public-baselines",
        "recorded-birkholz-dimer",
        "recorded-classical-baselines",
        "recorded-ase-cineb",
        "recorded-hermes-h2h",
        "recorded-hermes-uma",
        "recorded-fsm-guess",
        "recorded-slate-thread-scaling",
        "recorded-t1x-perturb",
        "recorded-band-replay",
    ]
    assert find("eon") is None
    assert find("rgsaddle-band") is None
    found = reasons()
    assert found["pykmc"]
    assert "sourceforge" in found["pykmc"]
    assert "1.3" in found["pykmc"]
    assert "LBOMD" in found["pykmc"]
    assert optim_available() == found["optim"]
    if found["optim"] is None:
        from optbench.engines.optim_search import binary_path

        assert binary_path().is_file()
    else:
        assert "codes/optim/build.sh" in found["optim"]
    assert pykmc_available() == found["pykmc"]
    assert found["partn"] is None or "libartn" in found["partn"]
    assert found["tsase"] is None or "ssneb.py" in found["tsase"]
    assert found["lammps"] is None or "liblammps" in found["lammps"]
    assert found["dlfind"] is None or "libdlfind" in found["dlfind"]
    assert found["compass"] is None or "compass.py" in found["compass"]
    assert found["pysisyphus"] is None or "a4ce10dd" in found["pysisyphus"]


def test_new_templates_match_a_problem_stop():
    expected = {
        "partn/artn",
        "partn/mode-lj38",
        "partn/saddle-pt",
        "partn/ts-lj38",
        "partn/ts-pt",
        "tsase/ci-neb",
        "tsase/htst-pt-quench-stock",
        "tsase/dimer-lj38",
        "tsase/dimer-pt",
        "tsase/lbfgs-lj38",
        "tsase/lbfgs-morse",
        "tsase/mdmin-lj38",
        "tsase/mode-lj38",
        "tsase/neb",
        "pykmc/lattice",
        "optim/unhooked",
        "optim/lbfgs-lj38",
        "optim/lbfgs-morse",
        "lammps/cg-lj38",
        "lammps/cg-morse",
        "lammps/cg-lj38-noise-s0",
        "lammps/cg-lj38-noise-s1em4",
        "lammps/cg-lj38-noise-s1em3",
        "lammps/cg-lj38-noise-s1em2",
        "lammps/sd-lj38",
        "lammps/sd-morse",
        "lammps/sd-lj38-noise-s0",
        "lammps/sd-lj38-noise-s1em4",
        "lammps/sd-lj38-noise-s1em3",
        "lammps/sd-lj38-noise-s1em2",
        "lammps/hftn-lj38",
        "lammps/hftn-morse",
        "lammps/hftn-lj38-noise-s0",
        "lammps/hftn-lj38-noise-s1em4",
        "lammps/hftn-lj38-noise-s1em3",
        "lammps/hftn-lj38-noise-s1em2",
        "lammps/quickmin-lj38",
        "lammps/quickmin-morse",
        "lammps/quickmin-lj38-noise-s0",
        "lammps/quickmin-lj38-noise-s1em4",
        "lammps/quickmin-lj38-noise-s1em3",
        "lammps/quickmin-lj38-noise-s1em2",
        "lammps/fire-lj38",
        "lammps/fire-morse",
        "lammps/fire-lj38-noise-s0",
        "lammps/fire-lj38-noise-s1em4",
        "lammps/fire-lj38-noise-s1em3",
        "lammps/fire-lj38-noise-s1em2",
        "dlfind/lbfgs-lj38",
        "dlfind/lbfgs-morse",
        "dlfind/sd-lj38",
        "dlfind/sd-morse",
        "dlfind/cg-lj38",
        "dlfind/cg-morse",
        "dlfind/lbfgs-lj38-noise-s0",
        "dlfind/lbfgs-lj38-noise-s1em4",
        "dlfind/lbfgs-lj38-noise-s1em3",
        "dlfind/lbfgs-lj38-noise-s1em2",
        "dlfind/sd-lj38-noise-s0",
        "dlfind/sd-lj38-noise-s1em4",
        "dlfind/sd-lj38-noise-s1em3",
        "dlfind/sd-lj38-noise-s1em2",
        "dlfind/cg-lj38-noise-s0",
        "dlfind/cg-lj38-noise-s1em4",
        "dlfind/cg-lj38-noise-s1em3",
        "dlfind/cg-lj38-noise-s1em2",
        "compass/sqnm",
        "pysisyphus/lbfgs-lj38",
        "pysisyphus/cg-lj38",
        "pysisyphus/sd-lj38",
        "pysisyphus/lanczos-lj38",
        "ase/molecular-ase-dimer-baker-chan",
        "ase/molecular-ase-dimer-birkholz-schlegel",
        "catlearn/molecular-catlearn-baker-chan",
        "catlearn/molecular-catlearn-birkholz-schlegel",
        "eon/molecular-eon-dimer-baker-chan",
        "eon/molecular-eon-dimer-birkholz-schlegel",
        "eon/molecular-eon-neb-baker-chan",
        "eon/molecular-eon-neb-birkholz-schlegel",
        "geometric/molecular-geometric-neb-baker-chan",
        "geometric/molecular-geometric-neb-birkholz-schlegel",
        "geometric/molecular-geometric-ts-baker-chan",
        "geometric/molecular-geometric-ts-birkholz-schlegel",
        "gpridge/molecular-gpridge-baker-chan",
        "gpridge/molecular-gpridge-birkholz-schlegel",
        "optim/molecular-optim-baker-chan",
        "optim/molecular-optim-birkholz-schlegel",
        "pysisyphus/molecular-pysis-dimer-baker-chan",
        "pysisyphus/molecular-pysis-dimer-birkholz-schlegel",
        "pysisyphus/molecular-pysis-prfo-baker-chan",
        "pysisyphus/molecular-pysis-prfo-birkholz-schlegel",
        "sella/molecular-sella-baker-chan",
        "sella/molecular-sella-birkholz-schlegel",
        "recorded/ase-cineb-baker",
        "recorded/ase-cineb-heptamer",
        "recorded/birkholz-band",
        "recorded/birkholz-dimer",
        "recorded/classical-baselines",
        "recorded/endpoint-matrix",
        "recorded/fsm-guess",
        "recorded/hermes-h2h-probe",
        "recorded/hermes-h2h-xtb",
        "recorded/hermes-h2h",
        "recorded/hermes-uma",
        "recorded/native-cell",
        "recorded/native-plan",
        "recorded/public-baselines",
        "recorded/slate-thread-scaling",
        "recorded/string-fsm",
        "recorded/string-mlfsm",
        "recorded/string-pygsm-de",
        "recorded/string-pygsm-se",
        "recorded/t1x-reference",
        "recorded/t1x-search",
        "recorded/native-case",
        "recorded/native-launch",
        "recorded/public-mlneb",
        "recorded/public-aenet",
        "recorded/public-gpatom-neb",
        "recorded/public-gpatom-aidts",
        "recorded/public-gpr-calculator",
        "recorded/am1-search",
        "recorded/binary-search",
        "recorded/public-dlfind",
        "recorded/native-band-replay",
        "recorded/native-irc",
        "recorded/reference-refinement",
        "recorded/native-replay",
        "recorded/native-dimer-refinement",
        "recorded/revision-start",
    }
    found = []
    for template in list_templates(ROOT):
        if template["engine"] not in ENGINES:
            continue
        found.append(template["id"])
        problem_name = template.get("problem", "neb/Pt-heptamer")
        _check_stop(resolve_problem(ROOT, problem_name), template)
        assert template["commit"]
        assert template["code"]
    assert set(found) == expected


def test_quench_dimer_is_not_dispatched_as_neb(tmp_path: Path):
    output = tmp_path / "benchmark.dat"
    with pytest.raises(ValueError, match="quench-dimer"):
        run(ROOT, "hTST/Pt", "tsase/htst-pt-quench-stock", output=output, workers=1)
    assert not output.exists()


def test_pykmc_and_optim_write_nothing(tmp_path: Path):
    output = tmp_path / "benchmark.dat"
    with pytest.raises(RuntimeError, match="LBOMD"):
        run(ROOT, "neb/Pt-heptamer", "pykmc/lattice", output=output, workers=1)
    with pytest.raises(RuntimeError, match="writes nothing|codes/optim/build.sh"):
        run(ROOT, "neb/Pt-heptamer", "optim/unhooked", output=output, workers=1)
    assert not output.exists()
    assert not output.with_suffix(".starts.jsonl").exists()


def test_partn_engine_is_dispatched(monkeypatch, tmp_path: Path):
    captured = {}

    def fake(root, problem_name, template_name, *, output, workers):
        captured["problem"] = problem_name
        captured["template"] = template_name
        captured["workers"] = workers
        return {
            "force_calls": 3,
            "nfailed": 0,
            "starts": 1,
            "template": template_name,
            "problem": problem_name,
        }

    monkeypatch.setattr("optbench.engines.partn.run", fake)
    summary = run(
        ROOT,
        "neb/Pt-heptamer",
        "partn/artn",
        output=tmp_path / "benchmark.dat",
        workers=2,
    )
    assert captured == {"problem": "neb/Pt-heptamer", "template": "partn/artn", "workers": 2}
    assert summary["force_calls"] == 3
