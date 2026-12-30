"""One damaged number in an input file: an error that names the place, never shapes with a wrong or a zero value."""
from pathlib import Path

import pytest

from flaap.io.abaqus import scan_abaqus_dat
from flaap.io.bad_fields import explain
from flaap.io.modal_import import ImportFormatError
from flaap.io.modal_txt import read_modal_txt
from flaap.io.nastran_aero import AeroDeckError, read_aero_deck
from flaap.io.nastran_fe import NastranCardError, _mat1
from flaap.io.nastran_pch import scan_pch
from flaap.io.unv import scan_unv

EX = Path(__file__).resolve().parents[1] / "examples"


def _damage(tmp_path, name, line, old, new="abc"):
    src = next(EX.rglob(name))
    rows = src.read_text(encoding="utf-8").splitlines()
    assert old in rows[line - 1], rows[line - 1]
    rows[line - 1] = rows[line - 1].replace(old, new.ljust(len(old)), 1)
    out = tmp_path / name
    out.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return str(out)


@pytest.mark.parametrize("read, name, line, old, words", [
    (scan_pch, "plate.pch", 56, "0.000000E+00", "text where a number belongs"),
    (scan_pch, "plate.pch", 322, "8.016706E-02", "text where a number belongs"),
    (scan_abaqus_dat, "plate.dat", 122, "0.000000E+00", "line 122: node 1700 of mode 1"),
    (scan_unv, "plate_mm.unv", 1227, "-1.52332E+00", "node 1670"),
    (read_modal_txt, "modes.txt", 730, "-0.069055676290481566", "table shape.4, row 25 (node 25): uz is 'abc'"),
])
def test_a_damaged_shape_value_stops_the_reader(tmp_path, read, name, line, old, words):
    with pytest.raises(ImportFormatError) as err:
        read(_damage(tmp_path, name, line, old))
    assert words in str(err.value)


def test_a_cut_abaqus_row_stops_the_reader(tmp_path):
    src = next(EX.rglob("plate.dat"))
    row = src.read_text(encoding="utf-8").splitlines()[121]
    with pytest.raises(ImportFormatError, match="line 122: node 1700 of mode 1 has 3 of 6 values"):
        scan_abaqus_dat(_damage(tmp_path, "plate.dat", 122, row, "  ".join(row.split()[:4])))


def test_a_bad_field_of_an_aero_deck_names_its_line(tmp_path):
    f = tmp_path / "wing.bdf"
    f.write_text("$ a wing\nCAERO1  1100    1000            a       4                       1\n"
                 "+       0.      0.      0.      1.      0.      5.      0.      1.\nPAERO1  1000\n", encoding="utf-8")
    with pytest.raises(AeroDeckError) as err:
        read_aero_deck(str(f))
    assert "a is not a number: line 2, 'CAERO1 1100 1000 a 4 1'" in str(err.value)
    assert err.value.field == "aero_deck" if hasattr(err.value, "field") else True


def test_explain_follows_includes_and_leaves_other_errors_alone(tmp_path):
    (tmp_path / "main.bdf").write_text("GRID,1,,0.,0.,0.\nINCLUDE 'part.bdf'\n", encoding="utf-8")
    (tmp_path / "part.bdf").write_text("$ abc in a comment\nGRID,2,,abc,0.,0.\n", encoding="utf-8")
    said = explain(tmp_path / "main.bdf", ValueError("GRID 2: could not convert string to float: 'abc'"))
    assert said == "GRID 2: abc is not a number: line 2 of part.bdf, 'GRID,2,,abc,0.,0.'"
    assert explain(tmp_path / "main.bdf", ValueError("no GRID cards")) is None


@pytest.mark.parametrize("fields, words", [(["1", "0.", "5.4+8"], "E is 0 and NU is blank"),
                                           (["1", "1.44+9", "0."], "G is 0 and NU is blank")])
def test_a_material_with_zero_stiffness_is_an_input_error(fields, words):
    with pytest.raises(NastranCardError, match=words):
        _mat1(fields, "x.bdf")


def test_a_dmi_of_size_zero_and_a_negative_strip_count_are_named(tmp_path):
    f = tmp_path / "w.bdf"
    f.write_text("CAERO1,1100,1000,,4,4,,,1\n+,0.,0.,0.,1.,0.,5.,0.,1.\nPAERO1,1000\n"
                 "DMI,WKK,0,3,1,0,,0,0\n", encoding="utf-8")
    with pytest.raises(AeroDeckError, match="DMI WKK: the header card gives a matrix of 0 x 0"):
        read_aero_deck(str(f))
    f.write_text("CAERO5,401,1,,-6,,,,\n+,0.,0.,0.,1.,0.,5.,0.,1.\nPAERO5,1,1,701\n", encoding="utf-8")
    with pytest.raises(AeroDeckError, match="CAERO5 401: NSPAN is -6"):
        read_aero_deck(str(f), method="piston")


def test_a_damaged_node_number_or_record_key_stops_the_reader(tmp_path):
    with pytest.raises(ImportFormatError, match="'abc' stands where a node number belongs"):
        scan_abaqus_dat(_damage(tmp_path, "plate.dat", 122, "1700"))
    src = next(EX.rglob("plate_mm.unv")).read_text(encoding="utf-8").splitlines()
    first = src.index("  2411") + 2 if "  2411" in src else next(
        i for i, r in enumerate(src) if r.strip() == "2411") + 2
    with pytest.raises(ImportFormatError, match="dataset 2411"):
        scan_unv(_damage(tmp_path, "plate_mm.unv", first, src[first - 1].split()[0]))


def test_a_bad_component_list_is_refused():
    from flaap.io.nastran_fe import _comps
    assert _comps("1356") == [0, 2, 4, 5] and _comps(" 0 ") == [] and _comps("") == []
    with pytest.raises(NastranCardError, match="'abc' is not a list of components"):
        _comps("abc")


def test_text_in_a_gust_table_names_the_row(tmp_path):
    from flaap.gust_shapes import read_profile_file
    f = tmp_path / "g.txt"
    f.write_text("abscissa time\ntable gust\n t w\n 0 0\n 0.1 abc\n 0.2 0\nend\n", encoding="utf-8")
    with pytest.raises(ValueError, match="row 2 of the table has 'abc'"):
        read_profile_file(f)


def test_a_card_given_twice_is_refused():
    from flaap.io.nastran import AERO_ONE_PER_ID, AERO_SAME_PER_ID, repeated_card
    mass = ("CONM2", ["7", "1", "", "2.5"])
    assert repeated_card([mass, ("CONM2", ["8", "1", "", "2.5"])]) is None
    assert "CONM2 7 stands in the deck more than once (it would count twice)" in repeated_card([mass, mass])
    # a grid may stand there twice with the same values, however they are written
    a, b, c = (("GRID", ["1", "", x, "0."]) for x in ("1.5", "1.50", "1.6"))
    assert repeated_card([a, b]) is None
    assert "GRID 1" in repeated_card([a, b, c]) and "different values" in repeated_card([a, c])
    wing = ("CAERO1", ["1100", "1"])
    assert "CAERO1 1100" in repeated_card([wing, wing], AERO_ONE_PER_ID, AERO_SAME_PER_ID)


def test_an_element_entered_twice_stops_the_nastran_deck(tmp_path):
    from flaap.io.nastran_fe import build_nastran_fe
    src = (EX.parent / "configs/flutter/ex36/wing_tiptank.bdf").read_text(encoding="utf-8").splitlines()
    k = next(i for i, r in enumerate(src) if r.startswith("CQUAD4"))
    f = tmp_path / "twice.bdf"
    f.write_text("\n".join(src[:k] + [src[k]] + src[k:]) + "\n", encoding="utf-8")
    with pytest.raises(NastranCardError, match="CQUAD4 .* more than once"):
        build_nastran_fe(str(f))


def test_a_cut_shape_row_names_the_node(tmp_path):
    """A row that lost its last value was dropped (ANSYS, punch) or shifted (.frd) before."""
    from flaap.io.ansys import read_mapdl_modal
    from flaap.io.calculix import read_frd
    from flaap.notices import FlaapWarning
    src = next(EX.rglob("plate.pch")).read_text(encoding="utf-8").splitlines()
    k = next(i for i, r in enumerate(src) if "8.016706E-02" in r)
    src[k] = src[k][:54]
    f = tmp_path / "cut.pch"
    f.write_text("\n".join(src) + "\n", encoding="utf-8")
    with pytest.raises(ImportFormatError, match="has [345] of 6 values"):
        scan_pch(str(f))

    listing = """ PRINT U    NODAL SOLUTION PER NODE
  LOAD STEP=     1  SUBSTEP=     1
   FREQ=    5.0000      LOAD CASE=   0
    NODE       UX           UY           UZ           USUM
       1   0.0000       0.0000      0.10000E+001 0.10000E+001
       2   0.0000       0.0000      0.20000E+001 0.20000E+001
 PRINT U    NODAL SOLUTION PER NODE
  LOAD STEP=     1  SUBSTEP=     2
   FREQ=    9.0000      LOAD CASE=   0
    NODE       UX           UY           UZ           USUM
       1   0.0000       0.0000      0.30000E+001 0.30000E+001
       2   0.0000       0.0000      0.40000E+001 0.40000E+001
"""
    xyz = {1: (0.0, 0.0, 0.0), 2: (1.0, 0.0, 0.0)}
    f = tmp_path / "modes.lis"
    f.write_text(listing, encoding="utf-8")
    assert read_mapdl_modal(str(f), nodes=xyz).shapes[1, 2, 1] == 4.0
    f.write_text(listing.replace("0.40000E+001 0.40000E+001", "0.40000E+001"), encoding="utf-8")
    with pytest.raises(ImportFormatError, match="the row '2 "):
        read_mapdl_modal(str(f), nodes=xyz)
    f.write_text("\n".join(listing.splitlines()[:-1]) + "\n", encoding="utf-8")
    with pytest.warns(FlaapWarning, match="node 2 are listed for other modes but not for mode 2"):
        read_mapdl_modal(str(f), nodes=xyz)

    frd = next(EX.rglob("plate_mm_short.frd")).read_text(encoding="utf-8").splitlines()
    k = next(i for i, r in enumerate(frd) if r.startswith(" -1   46") and "9.05090E+00" in r)
    frd[k] = frd[k][:-12]
    f = tmp_path / "cut.frd"
    f.write_text("\n".join(frd) + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="node 46 of a DISP result block has 2 of 3 values"):
        read_frd(str(f))


def test_a_cut_row_of_a_nastran_listing_stops_or_warns(tmp_path):
    """legacy_fortran/20.f06: a cut value became zero, and a mode without its eigenvalue row was left out."""
    from flaap.io.modal_import import BadRowError
    from flaap.io.nastran import read_f06_modal
    from flaap.notices import FlaapWarning
    src = (EX.parent / "legacy_fortran" / "20.f06").read_text(encoding="latin-1").splitlines()
    row = next(i for i, r in enumerate(src) if r.rstrip().endswith("-3.249239E-02  -4.164131E-19"))
    lam = next(i for i, r in enumerate(src) if r.split()[:2] == ["6", "6"] and len(r.split()) == 7)

    def read(rows):
        f = tmp_path / "20.f06"
        f.write_text("\n".join(rows) + "\n", encoding="latin-1")
        return read_f06_modal(str(f))

    with pytest.raises(BadRowError, match="grid 6 of mode 10 has 5 of 6 values"):
        read(src[:row] + [src[row].rstrip()[:-13]] + src[row + 1:])
    with pytest.raises(BadRowError, match="starts with '6x', not a grid number"):
        read(src[:row] + [src[row].replace(" 6 ", " 6x", 1)] + src[row + 1:])
    with pytest.raises(BadRowError, match="mode 6 has a shape but no readable row"):
        read(src[:lam] + [src[lam].rstrip()[:-20]] + src[lam + 1:])
    with pytest.warns(FlaapWarning, match="grid 6 are listed for other modes but not for mode 10"):
        read(src[:row] + src[row + 1:])


def test_a_negative_section_and_a_missing_frame_are_named(tmp_path):
    from flaap.io.nastran_fe import read_fe_deck
    src = next((EX.parent / "configs/modal/ex20").glob("spar_aset.bdf")).read_text(encoding="utf-8")
    f = tmp_path / "neg.bdf"
    assert "PBAR,1,1,1.5E-3" in src
    f.write_text(src.replace("PBAR,1,1,1.5E-3", "PBAR,1,1,-1.5E-3"), encoding="utf-8")
    with pytest.raises(NastranCardError, match="PBAR 1: the area A is -0.0015; it cannot be negative"):
        read_fe_deck(str(f))
    src = (EX.parent / "configs/trim/ex16/ha144d.bdf").read_text(encoding="utf-8")
    rows = src.splitlines()
    k = next(i for i, r in enumerate(rows) if r.startswith("CORD2R  2 "))
    f.write_text("\n".join(rows[:k] + rows[k + 2:]), encoding="utf-8")              # the card has two lines
    with pytest.raises(AeroDeckError, match="SPLINE2 1601: coordinate system 2 is not in the deck"):
        read_aero_deck(str(f))


def _modes_txt(nodes, shape_nodes):
    row = " ".join(["0"] * 5)
    return "\n".join(["table modes", "mode freq_hz gen_mass", "1 10.0 1.0", "end", "table nodes", "node x y z",
                      *(f"{n} {i} {i % 2} 0" for i, n in enumerate(nodes)), "end", "table shape.1",
                      "node ux uy uz rx ry rz", *(f"{n} {i}.5 {row}" for i, n in enumerate(shape_nodes)), "end"]) + "\n"


@pytest.mark.parametrize("shape_nodes, words", [
    ((11, 12, 15, 14), "row 3 is for node 15, but row 3 of table nodes is node 13"),
    ((11, "abc", 13, 14), "row 2"),
    ((12, 11, 13, 14), "row 1 is for node 12"),
])
def test_a_wrong_node_in_a_modes_table_stops_the_reader(tmp_path, shape_nodes, words):
    from flaap.io.modal_import import BadRowError
    f = tmp_path / "modes.txt"
    f.write_text(_modes_txt((11, 12, 13, 14), shape_nodes), encoding="utf-8")
    with pytest.raises(BadRowError, match=words):
        read_modal_txt(str(f))


@pytest.mark.parametrize("shape_nodes", [(11, 12, 13, 14), (0, 1, 2, 3), (1, 2, 3, 4)])
def test_node_numbers_or_counting_numbers_are_read(tmp_path, shape_nodes):
    f = tmp_path / "modes.txt"
    f.write_text(_modes_txt((11, 12, 13, 14), shape_nodes), encoding="utf-8")
    assert read_modal_txt(str(f)).shapes.shape[0] == 4


def test_a_bad_point_of_a_flow_file_names_its_line(tmp_path):
    from flaap.aero.tsd_background import BackgroundError, read_field
    good = ["% flow", "mach 0.8", "x y z cp"] + [f"{i} {i % 3} 0.1 0.2" for i in range(40)]
    for bad, words in (("7 1 abc 0.2", "line 11: 'abc' is not a number"), ("7 1 0.1", "line 11: 3 values")):
        rows = list(good)
        rows[10] = bad
        f = tmp_path / "flow.txt"
        f.write_text("\n".join(rows) + "\n", encoding="utf-8")
        with pytest.raises(BackgroundError, match=words):
            read_field(f)


def test_a_header_with_other_columns_than_the_rows_is_refused(tmp_path):
    f = tmp_path / "modes.txt"
    f.write_text(_modes_txt((1, 2, 3, 4), (1, 2, 3, 4)).replace("node ux", "columns node ux"), encoding="utf-8")
    with pytest.raises(ImportFormatError, match="row 1 has 7 values, but the first line of the table names 8 columns"):
        read_modal_txt(str(f))


def test_a_broken_element_of_a_calculix_deck_is_left_out_with_a_warning(tmp_path):
    from flaap.io.calculix import read_calculix_inp
    f = tmp_path / "p.inp"
    f.write_text("*NODE\n1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n*ELEMENT,TYPE=S4\n1,1,2,3,4\n2,1,2\n3,1,2,3,44\n",
                 encoding="utf-8")
    with pytest.warns(UserWarning, match=r"element 2 \(S4\) has 2 of 4 nodes \(2 such elements in all\)"):
        assert list(read_calculix_inp(str(f))["elements"]) == [1]


def test_a_lost_or_blank_row_of_a_frd_file_is_noticed(tmp_path):
    from flaap.io.calculix import read_calculix_modal
    rows = next(EX.rglob("plate.frd")).read_text(encoding="utf-8").splitlines()
    disp = [i for i, r in enumerate(rows) if r.startswith(" -4  DISP")]
    at = next(i for i in range(disp[1], len(rows)) if rows[i].startswith(" -1        45"))
    f = tmp_path / "plate.frd"
    f.write_text("\n".join(rows[:at] + rows[at + 1:]) + "\n", encoding="utf-8")
    with pytest.warns(UserWarning, match="displacements of node 45 are listed for other modes but not for mode 2"):
        read_calculix_modal(str(f))
    bad = rows[at][:13] + " " * 12 + rows[at][25:]
    f.write_text("\n".join(rows[:at] + [bad] + rows[at + 1:]) + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match=f"line {at + 1}: a value of node 45 is blank"):
        read_calculix_modal(str(f))


def test_a_bad_row_of_a_spectrum_file_names_its_line(tmp_path):
    from flaap.gust_shapes import read_psd_file
    f = tmp_path / "psd.txt"
    f.write_text("f S\n0 1.0\n1 0.5\n2 abc\n3 0.1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="psd.txt, line 4: '2 abc' is not a pair of numbers"):
        read_psd_file(f)
    f.write_text("table psd\nf S\n0 1.0\n1\n2 0.2\nend\n", encoding="utf-8")
    with pytest.raises(ValueError, match="the first two columns must be numbers"):
        read_psd_file(f)
    f.write_text("f S\n0 1.0\n1 0.5\n", encoding="utf-8")
    assert read_psd_file(f).f.size == 2


def test_a_lost_value_in_a_universal_file_does_not_shift_the_rest(tmp_path):
    src = next(EX.rglob("plate_mm.unv"))
    rows = src.read_text(encoding="utf-8").splitlines()
    assert len(rows[1728].split()) == 6
    rows[1728] = rows[1728].replace("1.40965E+00", " " * 11)
    f = tmp_path / "plate_mm.unv"
    f.write_text("\n".join(rows) + "\n", encoding="utf-8")
    with pytest.raises(ImportFormatError, match="where a node number belongs"):
        scan_unv(str(f))


def test_a_node_without_values_in_one_mode_of_a_universal_file_is_named(tmp_path):
    from flaap.io.unv import read_unv_modal
    rows = next(EX.rglob("plate_mm.unv")).read_text(encoding="utf-8").splitlines()
    assert rows[1701].split() == ["1190"]
    f = tmp_path / "plate_mm.unv"
    f.write_text("\n".join(rows[:1701] + rows[1703:]) + "\n", encoding="utf-8")
    said = []
    read_unv_modal(str(f), log=said.append)
    assert any("node 1190 are listed for other modes but not for mode" in x for x in said), said


@pytest.mark.parametrize("cut", ["0.954 1 4.4188 0.1942", "0.954 1 0.69625 4.4188"])
def test_a_lost_value_in_a_correction_target_is_refused(tmp_path, cut):
    from flaap.aero.aic_correction import read_targets
    text = (EX.parent / "configs/flutter/ex57/strip_loads_cfl3d.txt").read_text(encoding="utf-8")
    row = "0.954  1        0.69625  4.4188    0.1942"
    assert row in text
    f = tmp_path / "t.txt"
    f.write_text(text, encoding="utf-8")
    assert read_targets(str(f))
    f.write_text(text.replace(row, cut), encoding="utf-8")
    with pytest.raises(ValueError, match=r"table strips, row 7 .* has 4 values, .* names 5 columns"):
        read_targets(str(f))


def test_an_rbe2_that_connects_nothing_is_refused_and_empty_cards_are_named(tmp_path):
    from flaap.io.nastran_fe import read_fe_deck
    f = tmp_path / "m.bdf"
    head = "BEGIN BULK\nGRID,1,,0.,0.,0.\nGRID,2,,1.,0.,0.\n"
    for card, words in (("RBE2,5,1,,2\n", r"components \(CM\) are missing"), ("RBE2,5,1,123\n", "grids are missing"),
                        ("RBE2,5,1,123,abc,2\n", "abc")):
        f.write_text(head + card + "ENDDATA\n", encoding="utf-8")
        with pytest.raises(NastranCardError, match=words):
            read_fe_deck(str(f))
    f.write_text(head + "RBE2,5,1,123,2,1.2-5\nCONM2,9,2\nSPC1,3,246\nENDDATA\n", encoding="utf-8")
    with pytest.warns(UserWarning) as w:
        assert read_fe_deck(str(f)).rbe2 == [(5, 1, [0, 1, 2], [2])]
    said = " ".join(str(x.message) for x in w)
    assert "CONM2 9: neither a mass nor an inertia" in said and "SPC1 3: no grids" in said
