import gzip
import pathlib

import numpy as np
import pandas as pd

from cpdb import parse
from cpdb.parser import parse_pdb_bytes, parse_pdb_file, parse_pdb_string

DATA_DIR = pathlib.Path(__file__).parent / "test_data"


def test_entry_points_agree(tmp_path):
    f = DATA_DIR / "1crn.pdb"
    gz = tmp_path / "1crn.pdb.gz"
    gz.write_bytes(gzip.compress(f.read_bytes()))
    expected = parse_pdb_file(str(f))
    for d in (parse_pdb_string(f.read_text()), parse_pdb_bytes(f.read_bytes()), parse(str(gz), df=False)):
        assert all(np.array_equal(expected[k], d[k]) for k in expected)


def test_short_and_crlf_lines():
    d = parse_pdb_string("ATOM      1  N   MET A   1      1.000   2.000   3.000\r\nENDMDL\r\nHETATM")
    assert d["record_name"].tolist() == ["ATOM", "HETATM"]
    assert d["z_coord"].tolist() == [3.0, 0.0]
    assert d["element_symbol"].tolist() == ["", ""]
    assert d["model_idx"].tolist() == [1, 2]


# Columns 1-30, then x (8), y (8), z (8), occupancy (6), b-factor (6), 10 blank, element (2), charge (2)
ATOM_LINE = "HETATM    1 ZN    ZN A 101    " + "{x}" + "  -2.000   3.000  1.00 20.00" + " " * 10 + "ZN2+\n"


def test_two_char_charge():
    assert parse_pdb_string(ATOM_LINE.format(x="   1.000"))["charge"].tolist() == ["2+"]


def test_no_default_atom_limit():
    d = parse_pdb_string(ATOM_LINE.format(x="   1.000") * 1_000_001)
    assert len(d["x_coord"]) == 1_000_001
    assert len(parse_pdb_string(ATOM_LINE.format(x="   1.000") * 10, max_atoms=3)["x_coord"]) == 3


def test_float_fields_match_python_float():
    for x in ("-999.999", "   0.001", "  -0.000", "  12.5  ", "1.5e2   ", "        ", "   -    "):
        got = parse_pdb_string(ATOM_LINE.format(x=x))["x_coord"][0]
        expected = np.float32(float(x) if x.strip() not in ("", "-") else 0.0)
        assert got == expected and np.signbit(got) == np.signbit(expected), x


def test_many_distinct_text_values():
    # Enough distinct atom names to force the text-column hash table to grow several times
    names = [f"{i:04X}" for i in range(5000)]
    pdb = "".join(f"ATOM  {i:5d} {n} ALA A   1       1.000   2.000   3.000  1.00 20.00           C\n" for i, n in enumerate(names))
    d = parse_pdb_string(pdb * 2)
    assert d["atom_name"].tolist() == names * 2
    assert set(d["residue_name"]) == {"ALA"}


def test_dataframe_matches_dict_including_dtypes():
    for text in ("", "ATOM", (DATA_DIR / "2c2f.pdb").read_text()):
        expected = pd.DataFrame(parse(pdb_str=text, df=False))
        pd.testing.assert_frame_equal(parse(pdb_str=text), expected, check_exact=True)


def test_dataframe_atom_limit_across_models(tmp_path):
    path = tmp_path / "models.pdb"
    text = "HEADER\nATOM\nENDMDL\nHETATM\nATOM"
    path.write_bytes(text.encode())
    for limit, prefix in ((0, ""), (2, "ATOM\nENDMDL\nHETATM")):
        reference = pd.DataFrame(parse_pdb_string(prefix))
        for fn, data in (
            (parse_pdb_file, path),
            (parse_pdb_string, text),
            (parse_pdb_bytes, text.encode()),
        ):
            result = fn(data, max_atoms=limit, df=True)
            pd.testing.assert_frame_equal(result, reference, check_exact=True)


def test_numeric_fast_paths_and_fallbacks():
    rows = [
        ("00023", "  -1", "-999.999"),
        ("  +11", "0023", "   1.5e2"),
        (" 12 3", "  42", "  -0.000"),
        ("     ", "    ", "1234.567"),
    ]
    pdb = "".join(
        f"ATOM  {serial}  CA  ALA A{res}    {x}  -1.000   0.000  0.50 -0.00\n"
        for serial, res, x in rows
    )
    d = parse_pdb_string(pdb)
    assert d["atom_number"].tolist() == [23, 11, 12, 0]
    assert d["residue_number"].tolist() == [-1, 23, 42, 0]
    expected = np.array([-999.999, 150, -0.0, 1234.567], dtype=np.float32)
    assert d["x_coord"].tobytes() == expected.tobytes()
    assert (d["occupancy"] == 0.5).all()
    assert np.signbit(d["b_factor"]).all()
