import numpy as np
import pytest

from optbench.con_reader import _full_label, read_geometry


def _con(cell="10 11 12", angles="90 90 90"):
    return "\n".join(
        [
            "label",
            '{"con_spec_version": 2}',
            cell,
            angles,
            "",
            "",
            "2",
            "1 1",
            "1.0 12.0",
            "H",
            "Coordinates of Component 1",
            "0 0 0 1 1",
            "C",
            "Coordinates of Component 2",
            "1 2 3 0 0",
            "",
        ]
    )


def test_order_and_held_atoms():
    geometry = read_geometry(_con())
    assert geometry.symbols == ["H", "C"]
    assert geometry.fixed.tolist() == [True, False]
    ordered = read_geometry(_con(), order="id")
    assert ordered.symbols == ["C", "H"]
    assert ordered.fixed.tolist() == [False, True]
    assert ordered.positions.tolist() == [[1.0, 2.0, 3.0], [0.0, 0.0, 0.0]]
    with pytest.raises(ValueError, match="frozen"):
        read_geometry(_con(), fixed="refuse")
    with pytest.raises(ValueError, match="dense"):
        read_geometry(_con().replace("0 0 0 1 1", "0 0 0 1 7"), order="id")


def test_skewed_and_empty_cells():
    skewed = _con(angles="90 90 120")
    with pytest.raises(ValueError, match="orthorhombic"):
        read_geometry(skewed)
    assert read_geometry(skewed, skewed="zero").cell.tolist() == [0.0, 0.0, 0.0]
    assert read_geometry(skewed, skewed="keep").cell.tolist() == [10.0, 11.0, 12.0]
    empty = _con(cell="0 0 0")
    assert read_geometry(empty).cell.tolist() == [0.0, 0.0, 0.0]
    assert read_geometry(empty, empty="none").cell is None


def test_arrays_are_independent_and_errors_are_value_errors():
    first, second = read_geometry(_con()), read_geometry(_con())
    first.positions[0, 0] = 5.0
    first.fixed[0] = False
    assert second.positions[0, 0] == 0.0
    assert second.fixed[0]
    assert first.positions.dtype == np.float64
    no_atoms = "\n\n1 1 1\n90 90 90\n\n\n0\n\n\n"
    for text in ("", "not a geometry\n", no_atoms, _con().replace("1 2 3 0 0\n", "")):
        with pytest.raises(ValueError):
            read_geometry(text)


@pytest.mark.parametrize("end", ["\n", "\r\n"])
def test_bare_first_label_is_read(end):
    full = _con().replace("\n", end)
    bare = full.replace("Coordinates of Component 1", "Coordinates")
    assert bare != full
    expected, geometry = read_geometry(full), read_geometry(bare)
    assert geometry.positions.tobytes() == expected.positions.tobytes()
    assert geometry.fixed.tolist() == expected.fixed.tolist()
    assert geometry.symbols == expected.symbols


def test_the_word_elsewhere_is_left_alone():
    # The header is free text, so readcon must see it as written.
    assert _full_label(_con().replace("label", "Coordinates")) == _con().replace("label", "Coordinates")
    for old, new in [
        ("Coordinates of Component 2", "Coordinates"),
        ("Coordinates of Component 1", "Coordinates of 1"),
        ("H\nCoordinates of Component 1", "Coordinates\nH"),
    ]:
        with pytest.raises(ValueError):
            read_geometry(_con().replace(old, new))


def test_a_midpoint_is_not_written_over_a_second_component():
    from optbench.eon_harness import _replace_coords

    assert _replace_coords(_con(), np.ones((1, 3))).splitlines()[11].split() == ["1.00000000"] * 3 + ["1", "1"]
    with pytest.raises(ValueError, match="atom 2"):
        _replace_coords(_con(), np.ones((2, 3)))
