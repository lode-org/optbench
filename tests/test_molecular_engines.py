"""Molecular arms run through optbench run on Baker-Chan and Birkholz-Schlegel."""

from __future__ import annotations

import json
import os
import tomllib
from pathlib import Path

import numpy as np
import pytest

from optbench.campaign import list_templates, load_template, resolve_problem, run
from optbench.engines import ENGINES
from optbench.engines.molecular import campaign
from optbench.engines.molecular.inputs import reactions
from optbench.pins import load_registry

ROOT = Path(__file__).resolve().parents[1]
PROBLEMS = (
    "double-ended-saddle-search/baker-chan",
    "double-ended-saddle-search/birkholz-schlegel",
)
RELEASES = {
    "gpridge": ("gpridge-v1.6.0", "aa8b77a609b1e3c67f5877c79307d26897cf6e72"),
    "catlearn": ("catlearn", "9cb27125e7ca7f15c6fbd57f73847314e3cacf87"),
    "optim": (
        "optim-molecular",
        "4903b8ee817716e3d9ceb760fa4a651326e6618f98ae9d5cb5933a3f582d3183",
    ),
    "eon_neb": ("eon-v3.9.0-neb", "05c0205de1918527d72c6ab01142cfbf013a75b1"),
    "eon_dimer": ("eon-v3.9.0-dimer", "05c0205de1918527d72c6ab01142cfbf013a75b1"),
    "sella": ("sella-2.6.0-molecular", "6cfb60cdb100a146c3c6f0587d5308b247aa8010"),
    "ase_dimer": ("ase-3.26.0", "6c965f46a9449cbea275a6cc11fefb82da7df4bf"),
    "pysis_prfo": ("pysisyphus-1.0.0-prfo", "e531f04cd1a53ea9c0432070c543449f8007d6a2"),
    "pysis_dimer": ("pysisyphus-1.0.0-dimer", "e531f04cd1a53ea9c0432070c543449f8007d6a2"),
    "geometric_ts": ("geometric-1.1.1-ts", "f657e69bae9c81bf7a23e7375db98502ca5c8c30"),
    "geometric_neb": ("geometric-1.1.1-neb", "f657e69bae9c81bf7a23e7375db98502ca5c8c30"),
}


def _molecular() -> list[dict]:
    return [
        item
        for item in list_templates(ROOT)
        if str(item.get("engine", "")).startswith("molecular-")
    ]


def test_every_arm_is_a_pin_and_a_template_on_both_problems():
    pins = {row["id"]: row for row in load_registry(ROOT)}
    seen = set()
    for template in _molecular():
        arm = template["molecular"]["arm"]
        code, commit = RELEASES[arm]
        assert template["code"] == code
        assert template["commit"] == commit
        assert pins[code]["commit"] == commit
        assert template["engine"] in ENGINES
        assert ENGINES[template["engine"]].ARM == arm
        problem = resolve_problem(ROOT, template["problem"])
        block = campaign.protocol_of(template, problem)
        assert block["wall_s"] == 600
        assert block["force_stop_eV_A"] == 0.0514
        assert block["threads"] == 1
        assert block["seeds"] == [1, 2, 3, 4, 5, 6]
        assert block["start_displacement_A"] == 0.01
        seen.add((arm, template["problem"]))
    assert seen == {(arm, problem) for arm in RELEASES for problem in PROBLEMS}


def test_every_molecular_and_recorded_template_has_a_registry_row():
    registry = tomllib.loads((ROOT / "codes" / "registry.toml").read_text(encoding="utf-8"))
    rows = {row["id"]: row for row in registry["template"]}
    assert len(rows) == len(registry["template"])
    routed = [
        item
        for item in list_templates(ROOT)
        if str(item.get("engine", "")).startswith(("molecular-", "recorded-"))
    ]
    assert len(routed) == 57
    for template in routed:
        row = rows[template["id"]]
        assert row["code"] == template["code"]
        assert row["problem"] == template["problem"]


def test_reaction_inputs_cover_both_sets():
    baker = reactions(ROOT, resolve_problem(ROOT, PROBLEMS[0]))
    birkholz = reactions(ROOT, resolve_problem(ROOT, PROBLEMS[1]))
    assert len(baker) == 24 and baker[0]["label"] == "01_hcn"
    assert len(birkholz) == 20 and birkholz[0]["label"] == "01_c2no2"


def test_gpridge_command_is_the_published_release_protocol(tmp_path: Path):
    from optbench.engines.molecular.gpridge_arm import band_command

    argv = band_command(
        "gprn", tmp_path / "r.con", tmp_path / "p.con", tmp_path / "m.pt2", 0, 1, 3, tmp_path,
        "baker",
    )
    pairs = set(zip(argv, argv[1:]))
    assert ("--irc-certificate", "false") in pairs
    assert ("--neb-band-engine", "rg-lbfgs") in pairs
    assert ("--convergence-force-norm", "max_force_on_atom") in pairs
    assert ("--converged-force", "0.0514") in pairs
    assert ("--max-wall-seconds", "600") in pairs
    assert ("--seed", "3") in pairs
    assert ("--linalg-threads", "1") in pairs
    assert "dest-lbfgs" not in argv


def test_the_gpridge_recipe_installs_cbindgen_before_it_builds(monkeypatch, tmp_path: Path):
    from molecular_fixture import load_builder

    recipe = load_builder("gpridge-v1.6.0", "build_gpridge.py")
    source = tmp_path / "src"
    source.mkdir()
    (source / "pixi.toml").write_text(
        "[feature.scalapack.tasks.build-scalapack-real]\ncmd = \"meson -Dwith_tests=true\"\n",
        encoding="utf-8",
    )
    tasks = []

    def fake(argv, **_options):
        if argv[1] != "run":
            return
        tasks.append(argv[argv.index("scalapack") + 1])
        if tasks[-1] == "build-scalapack-real":
            engine = source / "build-scalapack-real/subprojects/rgpot/CppCore/rgpot/UmaPot"
            engine.mkdir(parents=True)
            for path in (source / "build-scalapack-real/gprn", source / "build-scalapack-real/gprd"):
                path.write_bytes(b"")
            (engine / "libuma_engine.so").write_bytes(b"")

    monkeypatch.setattr(recipe, "checkout", lambda where: where)
    monkeypatch.setattr(recipe.subprocess, "run", fake)
    recipe.build(tmp_path, 1)
    assert tasks == ["install-cbindgen", "build-scalapack-real"]
    assert "GPR_UMA_ENGINE=" in (tmp_path / "env.sh").read_text(encoding="utf-8")


def test_eon_client_is_serial_on_the_atomic_force():
    from optbench.engines.molecular.eon_arm import eon_ini

    neb = eon_ini("neb", "m.pt2", 0, 1, "libuma_engine.so", 2)
    dimer = eon_ini("dimer", "m.pt2", 0, 1, "libuma_engine.so", 2)
    for text in (neb, dimer):
        assert "convergence_metric = max_atom" in text
        assert "converged_force = 0.0514" in text
        assert "parallel = false" in text
        assert "single_threaded_client = true" in text
        assert "random_seed = 2" in text
    assert "climbing_image_method = true" in neb
    assert "displace_magnitude = 0.01" in dimer


def test_optim_refines_inside_optim(tmp_path: Path):
    from optbench.engines.molecular.optim_arm import odata_text
    from optbench.engines.molecular.optim_pin import SOURCE_BYTES, SOURCE_SHA256

    text = odata_text(
        tmp_path / "a.xyz", Path("/usr/bin/python3"), tmp_path, "uma", "m.pt2", 0, 1, 3, 100, 1
    )
    assert "OPTIMIZETS" in text
    assert "BFGSTS " in text
    assert "RANSEED 1" in text
    assert SOURCE_BYTES == 122840760
    assert SOURCE_SHA256 == RELEASES["optim"][1]


def test_a_crashed_child_keeps_its_calls(monkeypatch, tmp_path: Path):
    work = tmp_path / "cell"
    calls = {"n": 0}

    def fake(argv, cwd, env, seconds):
        calls["n"] += 1
        Path(env["OPTBENCH_FORCE_LEDGER"]).write_text("17\n", encoding="utf-8")
        return -9, "", "killed", False

    monkeypatch.setattr(campaign, "run_bounded", fake)
    reaction = {
        "label": "01_hcn",
        "panel": "baker",
        "charge": 0,
        "spin": 1,
        "folder": str(tmp_path),
    }
    record = campaign.run_cell(
        {
            "name": "01_hcn-seed-1",
            "arm": "sella",
            "reaction": reaction,
            "seed": 1,
            "package": str(tmp_path / "m.pt2"),
            "work": str(work),
        }
    )
    assert calls["n"] == 1
    assert record["failure"] == "crash"
    assert record["success"] is False
    assert record["force_calls"] == 17
    assert record["verify_calls"] == 0


def test_optbench_run_dispatches_one_molecular_cell(monkeypatch, tmp_path: Path):
    launched = []

    def fake_cell(job):
        launched.append(job)
        return campaign.crash_record(job["name"], job["reaction"], job["seed"], 4, 1.0, "stub")

    monkeypatch.setattr(campaign, "run_cell", fake_cell)
    monkeypatch.setattr("optbench.engines.molecular.availability.reason", lambda arm: None)
    monkeypatch.setattr(campaign, "uma_package", lambda reaction: tmp_path / "m.pt2")
    output = tmp_path / "benchmark.dat"
    summary = run(
        ROOT,
        PROBLEMS[0],
        "gpridge/molecular-gpridge-baker-chan",
        output=output,
        workers=1,
        work=tmp_path / "work",
        reaction="01_hcn",
        seed=1,
    )
    assert len(launched) == 1
    assert launched[0]["arm"] == "gpridge"
    assert launched[0]["reaction"]["label"] == "01_hcn"
    assert launched[0]["seed"] == 1
    assert summary["starts"] == 1
    assert output.is_file()
    starts = output.with_suffix(".starts.jsonl").read_text(encoding="utf-8").splitlines()
    assert json.loads(starts[0])["force_calls"] == 4
    score = json.loads(output.with_suffix(".v2.json").read_text(encoding="utf-8"))
    assert score["schema"] == "optbench.score/v2"
    packages = score["provenance"]["parameters"]["packages"]
    assert packages["numpy"] == np.__version__
    assert set(packages) == {"numpy", "scipy", "ase", "torch"}


def test_a_relative_root_gives_each_cell_absolute_inputs(monkeypatch, tmp_path: Path):
    launched = []

    def fake_cell(job):
        launched.append(job)
        return campaign.crash_record(job["name"], job["reaction"], job["seed"], 4, 1.0, "stub")

    monkeypatch.setattr(campaign, "run_cell", fake_cell)
    monkeypatch.setattr("optbench.engines.molecular.availability.reason", lambda arm: None)
    monkeypatch.setattr(campaign, "uma_package", lambda reaction: tmp_path / "m.pt2")
    monkeypatch.chdir(ROOT)
    run(
        Path("."),
        PROBLEMS[0],
        "sella/molecular-sella-baker-chan",
        output=tmp_path / "benchmark.dat",
        workers=1,
        work=tmp_path / "work",
        reaction="01_hcn",
        seed=1,
    )
    folder = Path(launched[0]["reaction"]["folder"])
    assert folder.is_absolute()
    assert folder.is_relative_to(ROOT)


def test_rejected_starts_keep_their_calls_in_the_summary(monkeypatch, tmp_path: Path):
    calls = {1: 40, 2: 62, 3: 50, 4: 7, 5: 11, 6: 13}

    def fake_cell(job):
        seed = job["seed"]
        row = campaign.crash_record(job["name"], job["reaction"], seed, calls[seed], 1.0, "stub")
        if seed in (1, 3):
            row.update(success=True, converged=True, failure=None, reasons=[])
        return row

    monkeypatch.setattr(campaign, "run_cell", fake_cell)
    monkeypatch.setattr("optbench.engines.molecular.availability.reason", lambda arm: None)
    monkeypatch.setattr(campaign, "uma_package", lambda reaction: tmp_path / "m.pt2")
    output = tmp_path / "benchmark.dat"
    summary = run(
        ROOT,
        PROBLEMS[0],
        "sella/molecular-sella-baker-chan",
        output=output,
        workers=1,
        work=tmp_path / "work",
        reaction="01_hcn",
    )
    assert summary["force_calls"] == 45
    assert summary["force_calls_spent"] == sum(calls.values()) == 183
    assert summary["nfailed"] == 4
    fields = dict(
        line.split(" ", 1)
        for line in output.read_text(encoding="utf-8").splitlines()
        if not line.startswith("#")
    )
    assert fields["force_calls"] == "45"
    assert fields["force_calls_spent"] == "183"
    document = json.loads(output.with_suffix(".v2.json").read_text(encoding="utf-8"))
    assert document["force_calls_spent"] == 183


def test_the_printed_summary_names_the_calls_of_rejected_starts():
    from optbench.__main__ import _summary_line

    row = {"problem": "p", "template": "t", "nfailed": 1, "starts": 1, "force_calls_spent": 62}
    assert _summary_line({**row, "force_calls": None}) == (
        "p t force_calls=none-accepted force_calls_spent=62 nfailed=1 starts=1"
    )
    accepted = {**row, "nfailed": 0, "force_calls": 62}
    assert _summary_line(accepted) == "p t force_calls=62 force_calls_spent=62 nfailed=0 starts=1"


def test_child_env_keeps_an_existing_pythonpath(monkeypatch, tmp_path: Path):
    monkeypatch.setenv("PYTHONPATH", "/already")
    env = campaign.child_env(tmp_path)
    root, previous = env["PYTHONPATH"].split(os.pathsep, 1)
    assert Path(root) == ROOT
    assert previous == "/already"


def test_molecular_campaigns_stay_serial(tmp_path: Path):
    with pytest.raises(ValueError, match="serially"):
        run(
            ROOT,
            PROBLEMS[0],
            "sella/molecular-sella-baker-chan",
            output=tmp_path / "benchmark.dat",
            workers=2,
        )


def test_template_protocol_rejects_another_wall():
    template = load_template(ROOT, "ase/molecular-ase-dimer-baker-chan")
    template["molecular"] = dict(template["molecular"], wall_s=900)
    with pytest.raises(ValueError, match="wall_s"):
        campaign.protocol_of(template, resolve_problem(ROOT, PROBLEMS[0]))
