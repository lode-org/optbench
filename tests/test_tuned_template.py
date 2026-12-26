"""A tuned template is registered, and a tuned row keeps the word tuned."""

from pathlib import Path

from optbench.board import omit_retired_tuned_track, retired_track_index
from optbench.check import tuned_row_errors, tuned_template_errors


def _write(root: Path, relative: str, text: str) -> None:
    path = root / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def test_a_tuned_template_is_accepted(tmp_path: Path):
    _write(
        tmp_path,
        "templates/ase/lj38-lbfgs.toml",
        'id = "ase/lj38-lbfgs"\nengine = "ase"\ntuning = "tuned"\n',
    )
    _write(
        tmp_path,
        "templates/ase/lj38-fire-tuned.toml",
        'id = "ase/lj38-fire-tuned"\nengine = "ase"\nprofile = "tuned"\n',
    )
    assert tuned_template_errors(tmp_path) == []
    _write(tmp_path, "templates/kept/broken-tuned.toml", "id = \n")
    errors = tuned_template_errors(tmp_path)
    assert len(errors) == 1
    assert errors[0].startswith("tuned template templates/kept/broken-tuned.toml unreadable")


def test_tuned_rows_keep_their_tuning_and_retired_tracks_are_rows():
    document = {
        "problems": {
            "minimization/lj38": {
                "ranked": [
                    {"template": "rgmin/lj38-dogleg-tuned", "tuning": "tuned"},
                    {"template": "geodesic/ase-de-lj38-tuned", "tuning": "ablation"},
                ],
                "partial": [{"template": "ase/lj38-lbfgs-tuned"}],
                "history": [{"template": "rgmin/lj38-bfgs-tuned", "tuning": "default"}],
            }
        },
        "not_comparable": [{"template": "eon-client/lbfgs-m100", "tuning": "tuned"}],
    }
    assert tuned_row_errors(document) == [
        "tuned row without its tuning minimization/lj38 partial ase/lj38-lbfgs-tuned",
        "tuned row relabelled default minimization/lj38 history rgmin/lj38-bfgs-tuned",
    ]
    assert omit_retired_tuned_track("RgminLj38LbfgsTuned", {}) is False
    assert omit_retired_tuned_track("Lj38EonLbfgsM100", {}) is False
    assert omit_retired_tuned_track("HeptamerRgsaddleCiNebLbfgs", {}) is False


def test_retired_tracks_map_to_registered_templates():
    templates = {
        "rgsaddle/oci-neb-lbfgs": {"id": "rgsaddle/oci-neb-lbfgs"},
        "rgsaddle/lanczos-tuned": {"id": "rgsaddle/lanczos-tuned", "problem": "tsopt/LJ38"},
        "rgmin/lj38-adam-tuned": {"id": "rgmin/lj38-adam-tuned", "problem": "minimization/lj38"},
        "ase/lj38-preconlbfgs-tuned": {
            "id": "ase/lj38-preconlbfgs-tuned",
            "problem": "minimization/lj38",
        },
    }
    index = retired_track_index(templates)
    assert index["bench_rgsaddle.Lj38DeRgsaddleOciNebLbfgs"] == {
        "template": "rgsaddle/oci-neb-lbfgs",
        "problem": "double-ended-saddle-search/lj38",
        "cap": None,
    }
    assert index["bench_rgsaddle.RgsaddleLj38LanczosTuned"]["template"] == "rgsaddle/lanczos-tuned"
    assert index["bench_rgmin.RgminLj38AdamTuned"]["problem"] == "minimization/lj38"
    assert index["bench_ase_sella.AseLj38PreconlbfgsTuned"]["template"] == "ase/lj38-preconlbfgs-tuned"
