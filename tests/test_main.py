import argparse
import logging

import numpy as np
import pandas as pd
import pytest

import micrompn
from micrompn import (
    myparser,
    split_dataframe,
    count_above_cutoff,
    count_wells,
    trim_counts,
    import_plate,
    process_plate,
    is_file_or_directory,
    main,
)
from micrompn.main import _logger_setup, _normalize_wells


# --- helpers -----------------------------------------------------------------

LAYOUT = """\
[col]
1.dilution = 1e0
2.dilution = 1e-1
3.dilution = 1e-2

[row]
A.replicate = 1
B.replicate = 2
C.replicate = 3
D.replicate = 4

[block.3x4.'A1']
sample = 7
"""


def write_layout(tmp_path, text=LAYOUT, name="layout.toml"):
    path = tmp_path / name
    path.write_text(text)
    return str(path)


def plate_rows(plate, positives=(4, 2, 0), positive_value=100.0, negative_value=1.0):
    """Rows for a 4x3 plate: `positives[c]` wells of column c+1 are above the cutoff."""
    rows = []
    for c, count in enumerate(positives, start=1):
        for r, letter in enumerate("ABCD"):
            rows.append({"plate": plate, "well": f"{letter}{c}",
                         "rfu": positive_value if r < count else negative_value})
    return rows


def write_plate_csv(tmp_path, rows, name="plate.csv"):
    path = tmp_path / name
    pd.DataFrame(rows).to_csv(path, index=False)
    return str(path)


def namespace(cutoff=10.0, trim_positives=False):
    return argparse.Namespace(cutoff=cutoff, trim_positives=trim_positives)


# --- argument parser ---------------------------------------------------------

def test_myparser():
    parser = myparser()

    assert isinstance(parser, argparse.ArgumentParser)
    assert parser.description == 'MicroMPN: Software to estimate Most Probable Number (MPN) bacterial abundance from microplates'
    for option in ("--wellmap", "--data", "--cutoff", "--outfile", "--plate_name", "--value_name", "--well_name",
                   "--col_name", "--row_name", "--zero_padded", "--trim_positives", "--version", "--logfile"):
        assert option in parser._option_string_actions, option
    assert parser._option_string_actions['--version'].dest == 'version'
    assert parser._option_string_actions['--logfile'].dest == 'logfile'


def test_myparser_defaults():
    args = myparser().parse_args(["--wellmap", "w.toml", "--data", "d.csv", "--cutoff", "5", "--outfile", "o.csv"])
    assert args.plate_name == "plate"
    assert args.value_name == "rfu"
    assert args.logfile == "micrompn.log"
    assert args.cutoff == 5.0
    assert not args.zero_padded and not args.trim_positives


# --- split_dataframe / counting ----------------------------------------------

def test_split_dataframe():
    df = pd.DataFrame({
        'plate': ['Plate1', 'Plate1', 'Plate2', 'Plate2'],
        'sample': ['Sample1', 'Sample1', 'Sample2', 'Sample2'],
        'value': [1., 2., 3., 4.]
    })

    result_dfs, result_unique_samples = split_dataframe(df)

    assert isinstance(result_dfs, list)
    assert isinstance(result_unique_samples, np.ndarray)
    assert len(result_dfs) == len(result_unique_samples)

    expected_dfs = [
        df[df['plate_sample'] == 'Plate1_Sample1'],
        df[df['plate_sample'] == 'Plate2_Sample2'],
    ]
    for expected_df, result_df in zip(expected_dfs, result_dfs):
        assert result_df.equals(expected_df)

    assert list(result_unique_samples) == ['Plate1_Sample1', 'Plate2_Sample2']


def test_split_dataframe_keeps_order_of_first_appearance_and_numeric_samples():
    df = pd.DataFrame({'plate': ['b', 'a', 'b', 'a'], 'sample': [2, 1, 2, 1], 'value': [1, 2, 3, 4]})
    groups, names = split_dataframe(df)
    assert list(names) == ['b_2', 'a_1']
    assert [list(g['value']) for g in groups] == [[1, 3], [2, 4]]


def test_split_dataframe_does_not_collide_on_underscores():
    df = pd.DataFrame({
        'plate': ['A_1', 'A_1', 'A', 'A'],
        'sample': ['2', '2', '1_2', '1_2'],
        'value': [1.0, 2.0, 3.0, 4.0],
    })
    groups, names = split_dataframe(df)
    assert len(groups) == 2
    assert len(names) == 2
    assert [(g['plate'].iloc[0], g['sample'].iloc[0]) for g in groups] == [('A_1', '2'), ('A', '1_2')]
    assert [list(g['value']) for g in groups] == [[1.0, 2.0], [3.0, 4.0]]


def test_count_above_cutoff():
    df = pd.DataFrame({
        'dilution': [1.0, 1.0, 1.0, 0.1, 0.1, 0.1],
        'value': [5.5, 4.5, 3.5, 3.5, 2.5, 1.5]
    })

    result = count_above_cutoff(df, 3.0)

    assert isinstance(result, np.ndarray)
    assert len(result) == len(df['dilution'].unique())
    assert np.array_equal(result, np.array([3, 1]))


def test_count_above_cutoff_is_ordered_by_dilution_not_row_order(capsys):
    # most dilute rows first in the input; result is still most concentrated first
    df = pd.DataFrame({'dilution': [0.01, 0.01, 1.0, 1.0, 0.1, 0.1], 'value': [0, 0, 9, 9, 9, 0]})
    assert list(count_above_cutoff(df, 5)) == [2, 1, 0]
    assert capsys.readouterr().out == ""  # no debug printing


def test_count_above_cutoff_is_strictly_greater():
    df = pd.DataFrame({'dilution': [1.0, 1.0], 'value': [5.0, 5.1]})
    assert list(count_above_cutoff(df, 5.0)) == [1]


def test_count_wells_ignores_missing_values():
    df = pd.DataFrame({'dilution': [1.0, 1.0, 0.1, 0.1, 0.1], 'value': [1.0, np.nan, 1.0, 2.0, 3.0]})
    assert list(count_wells(df)) == [1, 3]


# --- trim_counts -------------------------------------------------------------

def test_trim_counts():
    # Test case 1: Trim all positive and negative dilutions exist
    positive = np.array([10, 10, 5, 1, 0, 0])
    tubes = np.array([10, 10, 10, 10, 10, 10])
    dilution = np.array([1., 0.1, 0.01, 0.001, 0.0001, 0.00001])
    expected_result = (
        np.array([10, 5, 1, 0]),
        np.array([10, 10, 10, 10]),
        np.array([0.1, 0.01, 0.001, 0.0001])
    )

    result = trim_counts(positive, tubes, dilution)
    assert isinstance(result, tuple)
    assert len(result) == 3
    for got, expected in zip(result, expected_result):
        assert np.array_equal(got, expected)

    # Test case 2: No all positive or all negative dilutions
    positive = np.array([1, 0, 1, 0])
    tubes = np.array([10, 10, 10, 10])
    dilution = np.array([1, 2, 3, 4])

    result = trim_counts(positive, tubes, dilution)
    assert np.array_equal(result[0], positive)
    assert np.array_equal(result[1], tubes)
    assert np.array_equal(result[2], dilution)

    # Test case 3: Empty arrays
    positive = np.array([])
    tubes = np.array([])
    dilution = np.array([])

    result = trim_counts(positive, tubes, dilution)
    assert len(result) == 3
    assert all(len(part) == 0 for part in result)


def test_trim_counts_non_monotone_returns_untrimmed(caplog):
    # an all-negative dilution comes before the last all-positive one: previously returned empty arrays
    positive = np.array([0, 8, 4, 0])
    tubes = np.array([8, 8, 8, 8])
    dilution = np.array([1, 0.1, 0.01, 0.001])
    with caplog.at_level(logging.WARNING, logger="micrompn"):
        result = trim_counts(positive, tubes, dilution)
    assert np.array_equal(result[0], positive)
    assert np.array_equal(result[2], dilution)
    assert "untrimmed" in caplog.text


def test_trim_counts_warns_when_no_all_positive_dilution(caplog):
    with caplog.at_level(logging.WARNING, logger="micrompn"):
        result = trim_counts(np.array([5, 2, 0]), np.array([8, 8, 8]), np.array([1, 0.1, 0.01]))
    assert np.array_equal(result[0], [5, 2, 0])
    assert "untrimmed" in caplog.text


# --- well names --------------------------------------------------------------

@pytest.mark.parametrize("raw, expected", [
    ("A1", "A1"), ("A01", "A1"), ("a1", "A1"), (" h12 ", "H12"), ("P24", "P24"), ("AF48", "AF48"), ("B007", "B7"),
])
def test_normalize_wells(raw, expected):
    assert _normalize_wells(pd.Series([raw])).iloc[0] == expected


@pytest.mark.parametrize("raw", ["", "12", "A", "1A", "A-1", "A1B"])
def test_normalize_wells_rejects_malformed(raw):
    with pytest.raises(ValueError, match="Unrecognized well names"):
        _normalize_wells(pd.Series([raw]))


# --- import_plate ------------------------------------------------------------

def test_import_plate_well_column(tmp_path):
    path = write_plate_csv(tmp_path, plate_rows("p1"))
    plate = import_plate(path, "plate", "well", None, None, "rfu", False)
    assert list(plate.columns) == ["plate", "well", "col", "row", "value"]
    assert len(plate) == 12
    first = plate.iloc[0]
    assert (first["plate"], first["well"], first["row"], first["col"], first["value"]) == ("p1", "A1", "A", 1, 100.0)


@pytest.mark.parametrize("zero_padded", [True, False])
def test_import_plate_accepts_padded_and_unpadded_wells(tmp_path, zero_padded):
    rows = [{**row, "well": row["well"][0] + row["well"][1:].zfill(2)} for row in plate_rows("p1")]
    path = write_plate_csv(tmp_path, rows)
    plate = import_plate(path, "plate", "well", None, None, "rfu", zero_padded)
    assert set(plate["well"]) == {f"{r}{c}" for r in "ABCD" for c in (1, 2, 3)}
    assert plate["col"].dtype.kind == "i"


def test_import_plate_row_and_column_columns(tmp_path):
    # Used to crash: plate[col_name].str() is not valid
    rows = [{"plate": "p1", "r": r, "c": c, "rfu": float(c)} for r in "AB" for c in (1, 2, 10)]
    path = write_plate_csv(tmp_path, rows)
    plate = import_plate(path, "plate", None, "c", "r", "rfu", False)
    assert list(plate["well"]) == ["A1", "A2", "A10", "B1", "B2", "B10"]
    assert list(plate["value"]) == [1.0, 2.0, 10.0, 1.0, 2.0, 10.0]


def test_import_plate_tolerates_spaces_after_commas(tmp_path):
    # the format shown in the README
    path = tmp_path / "spaced.csv"
    path.write_text("plate_unique, plate_id, plate_well, rfu\nplate_0, RFP_1, A1, 27.081\nplate_0, RFP_1, A2, 22.001\n")
    plate = import_plate(str(path), "plate_unique", "plate_well", None, None, "rfu", False)
    assert list(plate["well"]) == ["A1", "A2"]
    assert list(plate["value"]) == [27.081, 22.001]


def test_import_plate_numeric_plate_names_become_strings(tmp_path):
    path = write_plate_csv(tmp_path, plate_rows(3))
    plate = import_plate(path, "plate", "well", None, None, "rfu", False)
    assert set(plate["plate"]) == {"3"}


def test_import_plate_requires_well_or_row_and_column(tmp_path):
    path = write_plate_csv(tmp_path, plate_rows("p1"))
    with pytest.raises(ValueError, match="columns to use for microplate well"):
        import_plate(path, "plate", None, "c", None, "rfu", False)


def test_import_plate_reports_missing_columns(tmp_path):
    path = write_plate_csv(tmp_path, plate_rows("p1"))
    with pytest.raises(ValueError, match=r"missing column\(s\) \['nope'\]"):
        import_plate(path, "plate", "nope", None, None, "rfu", False)


def test_import_plate_rejects_non_numeric_values(tmp_path):
    rows = plate_rows("p1")
    rows[0]["rfu"] = "OVRFLW"
    path = write_plate_csv(tmp_path, rows)
    with pytest.raises(ValueError, match="non-numeric values.*OVRFLW"):
        import_plate(path, "plate", "well", None, None, "rfu", False)


def test_import_plate_rejects_duplicate_wells(tmp_path):
    rows = plate_rows("p1") + plate_rows("p1")[:2]
    path = write_plate_csv(tmp_path, rows)
    with pytest.raises(ValueError, match="more than one measurement.*p1:A1"):
        import_plate(path, "plate", "well", None, None, "rfu", False)


def test_import_plate_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        import_plate(str(tmp_path / "absent.csv"), "plate", "well", None, None, "rfu", False)


# --- process_plate -----------------------------------------------------------

def test_process_plate_reports_layout_sample_not_plate_number(tmp_path):
    layout = write_layout(tmp_path)
    plates = pd.DataFrame(plate_rows("plate_0") + plate_rows("plate_1", positives=(4, 4, 1)))
    path = write_plate_csv(tmp_path, plates.to_dict("records"))
    plate_df = import_plate(path, "plate", "well", None, None, "rfu", False)
    result = process_plate(layout, plate_df, namespace())

    assert list(result.columns) == ["plate", "sample", "mpn", "mpn_adj", "upper", "lower", "rarity"]
    assert list(result["plate"]) == ["plate_0", "plate_1"]
    assert list(result["sample"]) == ["7", "7"]  # the layout says sample 7; "0"/"1" came from the plate names
    assert result["mpn"].iloc[1] > result["mpn"].iloc[0]
    assert (result["lower"] < result["mpn"]).all() and (result["mpn"] < result["upper"]).all()


def test_process_plate_plate_names_without_underscore(tmp_path):
    layout = write_layout(tmp_path)
    path = write_plate_csv(tmp_path, plate_rows("plateA"))
    result = process_plate(layout, import_plate(path, "plate", "well", None, None, "rfu", False), namespace())
    assert list(result["plate"]) == ["plateA"]


def test_process_plate_matches_direct_mpn_call(tmp_path):
    layout = write_layout(tmp_path)
    path = write_plate_csv(tmp_path, plate_rows("p", positives=(4, 2, 0)))
    result = process_plate(layout, import_plate(path, "plate", "well", None, None, "rfu", False), namespace())
    expected = micrompn.mpn([4, 2, 0], [4, 4, 4], [1.0, 0.1, 0.01])
    assert result["mpn"].iloc[0] == pytest.approx(expected["MPN"])
    assert result["mpn_adj"].iloc[0] == pytest.approx(expected["MPN_adj"])
    assert result["upper"].iloc[0] == pytest.approx(expected["UB"])
    assert result["lower"].iloc[0] == pytest.approx(expected["LB"])
    assert result["rarity"].iloc[0] == pytest.approx(expected["RI"])


def test_process_plate_all_positive_plate_does_not_crash(tmp_path):
    layout = write_layout(tmp_path)
    path = write_plate_csv(tmp_path, plate_rows("p", positives=(4, 4, 4)))
    result = process_plate(layout, import_plate(path, "plate", "well", None, None, "rfu", False), namespace())
    assert result["mpn"].iloc[0] == float("inf")
    assert np.isfinite(result["lower"].iloc[0])


def test_process_plate_all_negative_plate(tmp_path):
    layout = write_layout(tmp_path)
    path = write_plate_csv(tmp_path, plate_rows("p", positives=(0, 0, 0)))
    result = process_plate(layout, import_plate(path, "plate", "well", None, None, "rfu", False), namespace())
    assert result["mpn"].iloc[0] == 0


def test_process_plate_trim_positives(tmp_path):
    # An all-positive dilution is followed by a mixed one and then an all-negative one
    layout = write_layout(tmp_path)
    path = write_plate_csv(tmp_path, plate_rows("p", positives=(4, 2, 0)))
    plate_df = import_plate(path, "plate", "well", None, None, "rfu", False)
    trimmed = process_plate(layout, plate_df, namespace(trim_positives=True))
    untrimmed = process_plate(layout, plate_df, namespace(trim_positives=False))
    # trimming keeps all three dilutions here, so results are identical
    assert trimmed["mpn"].iloc[0] == pytest.approx(untrimmed["mpn"].iloc[0])


def test_process_plate_missing_wells_are_not_counted_as_tubes(tmp_path):
    layout = write_layout(tmp_path)
    rows = [row for row in plate_rows("p", positives=(4, 2, 0)) if row["well"] != "D3"]
    path = write_plate_csv(tmp_path, rows)
    result = process_plate(layout, import_plate(path, "plate", "well", None, None, "rfu", False), namespace())
    expected = micrompn.mpn([4, 2, 0], [4, 4, 3], [1.0, 0.1, 0.01])
    assert result["mpn"].iloc[0] == pytest.approx(expected["MPN"])


def test_process_plate_errors_when_no_wells_match(tmp_path):
    layout = write_layout(tmp_path)
    rows = [{**row, "well": row["well"][0] + str(int(row["well"][1:]) + 20)} for row in plate_rows("p")]
    path = write_plate_csv(tmp_path, rows)
    plate_df = import_plate(path, "plate", "well", None, None, "rfu", False)
    with pytest.raises(ValueError, match="None of the wells in the layout"):
        process_plate(layout, plate_df, namespace())


def test_process_plate_warns_about_unmatched_layout_wells(tmp_path, caplog):
    layout = write_layout(tmp_path)
    rows = [row for row in plate_rows("p") if row["well"] not in ("A3", "B3", "C3", "D3")]
    path = write_plate_csv(tmp_path, rows)
    plate_df = import_plate(path, "plate", "well", None, None, "rfu", False)
    with caplog.at_level(logging.WARNING, logger="micrompn"):
        result = process_plate(layout, plate_df, namespace())
    assert "4 layout wells" in caplog.text
    assert len(result) == 1


def test_process_plate_requires_sample_and_dilution_in_layout(tmp_path):
    layout = write_layout(tmp_path, "[col]\n1.dilution = 1\n\n[row]\nA.replicate = 1\n")
    path = write_plate_csv(tmp_path, plate_rows("p"))
    plate_df = import_plate(path, "plate", "well", None, None, "rfu", False)
    with pytest.raises(ValueError, match="must define sample"):
        process_plate(layout, plate_df, namespace())


def test_process_plate_names_the_failing_sample(tmp_path):
    # more positives than wells cannot happen from real data, so make mpn() fail with a bad cutoff type
    layout = write_layout(tmp_path)
    path = write_plate_csv(tmp_path, plate_rows("p"))
    plate_df = import_plate(path, "plate", "well", None, None, "rfu", False)
    with pytest.raises(ValueError, match="plate 'p', sample '7'"):
        process_plate(layout, plate_df, namespace(cutoff="high"))


def test_process_plate_ignores_nan_dilutions(tmp_path):
    layout = write_layout(tmp_path, LAYOUT.replace("3.dilution = 1e-2", ""))
    rows = plate_rows("p", positives=(4, 2, 0))
    result = process_plate(layout, import_plate(write_plate_csv(tmp_path, rows), "plate", "well", None, None, "rfu", False), namespace())
    expected = micrompn.mpn([4, 2], [4, 4], [1.0, 0.1])
    assert result["mpn"].iloc[0] == pytest.approx(expected["MPN"])
    assert result["mpn_adj"].iloc[0] == pytest.approx(expected["MPN_adj"])


def test_process_plate_samples_within_a_plate(tmp_path):
    layout = write_layout(tmp_path, LAYOUT.replace("[block.3x4.'A1']\nsample = 7",
                                                   "[block.1x4.'A1']\nsample = 1\n\n[block.1x4.'A2']\nsample = 2\n\n[block.1x4.'A3']\nsample = 3"))
    path = write_plate_csv(tmp_path, plate_rows("p", positives=(4, 2, 0)))
    result = process_plate(layout, import_plate(path, "plate", "well", None, None, "rfu", False), namespace())
    assert sorted(result["sample"]) == ["1", "2", "3"]


# --- is_file_or_directory ----------------------------------------------------

def test_is_file_or_directory(tmp_path):
    (tmp_path / "f.csv").write_text("x")
    assert is_file_or_directory(str(tmp_path / "f.csv")) is True
    assert is_file_or_directory(str(tmp_path)) is False


def test_is_file_or_directory_missing_path(tmp_path):
    with pytest.raises(FileNotFoundError, match="absent"):
        is_file_or_directory(str(tmp_path / "absent"))


# --- logging -----------------------------------------------------------------

def test_importing_the_package_does_not_create_a_log_file(tmp_path):
    import subprocess
    import sys
    subprocess.run([sys.executable, "-c", "import micrompn"], cwd=tmp_path, check=True)
    assert not (tmp_path / "micrompn.log").exists()


def test_logger_setup_does_not_duplicate_handlers(tmp_path):
    _logger_setup(str(tmp_path / "a.log"))
    logger = _logger_setup(str(tmp_path / "b.log"))
    assert len(logger.handlers) == 2
    logger.info("hello")
    assert "hello" not in (tmp_path / "a.log").read_text()
    assert "hello" in (tmp_path / "b.log").read_text()


# --- main / command line, end to end -----------------------------------------

def run_main(tmp_path, *extra, wellmap=None, data=None, cutoff="10"):
    out = tmp_path / "out.csv"
    args = ["--wellmap", wellmap or write_layout(tmp_path), "--data", data or write_plate_csv(tmp_path, plate_rows("p1")),
            "--cutoff", cutoff, "--outfile", str(out), "--logfile", str(tmp_path / "run.log"),
            "--well_name", "well", "--plate_name", "plate", *extra]
    main(args)
    return pd.read_csv(out, index_col=0, dtype={"sample": str})


def test_main_single_file(tmp_path):
    result = run_main(tmp_path)
    assert list(result["plate"]) == ["p1"] and list(result["sample"]) == ["7"]
    assert result["mpn"].iloc[0] > 0
    log = (tmp_path / "run.log").read_text()
    assert log.count("Starting microMPN") == 1
    assert "Completed MPN estimation" in log


def test_main_zero_padded_and_unpadded_wells_agree(tmp_path):
    padded = [{**row, "well": row["well"][0] + row["well"][1:].zfill(2)} for row in plate_rows("p1")]
    plain = run_main(tmp_path)
    padded_result = run_main(tmp_path, "--zero_padded", data=write_plate_csv(tmp_path, padded, "padded.csv"))
    unflagged = run_main(tmp_path, data=write_plate_csv(tmp_path, padded, "padded2.csv"))
    pd.testing.assert_frame_equal(plain, padded_result)
    pd.testing.assert_frame_equal(plain, unflagged)


def test_main_row_and_column_names(tmp_path):
    rows = [{"plate": "p1", "r": row["well"][0], "c": int(row["well"][1:]), "rfu": row["rfu"]} for row in plate_rows("p1")]
    path = write_plate_csv(tmp_path, rows)
    out = tmp_path / "rc.csv"
    main(["--wellmap", write_layout(tmp_path), "--data", path, "--cutoff", "10", "--outfile", str(out),
          "--logfile", str(tmp_path / "rc.log"), "--row_name", "r", "--col_name", "c"])
    expected = run_main(tmp_path)
    pd.testing.assert_frame_equal(pd.read_csv(out, index_col=0, dtype={"sample": str}), expected)


def test_main_directory_of_plate_files(tmp_path):
    folder = tmp_path / "plates"
    folder.mkdir()
    write_plate_csv(folder, plate_rows("p1"), "one.csv")
    write_plate_csv(folder, plate_rows("p2", positives=(4, 4, 1)), "two.csv")
    (folder / "notes.txt").write_text("not a plate file")
    result = run_main(tmp_path, data=str(folder))
    assert list(result["plate"]) == ["p1", "p2"]


def test_main_directory_without_csv_files_exits(tmp_path, caplog):
    folder = tmp_path / "empty"
    folder.mkdir()
    with pytest.raises(SystemExit) as exc:
        run_main(tmp_path, data=str(folder))
    assert exc.value.code == 1
    assert "No .csv files" in (tmp_path / "run.log").read_text()


def test_main_same_plate_in_two_files_exits(tmp_path):
    folder = tmp_path / "plates"
    folder.mkdir()
    write_plate_csv(folder, plate_rows("p1"), "one.csv")
    write_plate_csv(folder, plate_rows("p1"), "two.csv")
    with pytest.raises(SystemExit) as exc:
        run_main(tmp_path, data=str(folder))
    assert exc.value.code == 1
    assert "more than one data file" in (tmp_path / "run.log").read_text()


def test_main_missing_data_file_exits_with_error(tmp_path):
    with pytest.raises(SystemExit) as exc:
        run_main(tmp_path, data=str(tmp_path / "nope.csv"))
    assert exc.value.code == 1
    assert "nope.csv was not found" in (tmp_path / "run.log").read_text()
    assert not (tmp_path / "out.csv").exists()


def test_main_wells_that_do_not_match_the_layout_exit_with_clear_message(tmp_path):
    rows = [{**row, "well": row["well"][0] + str(int(row["well"][1:]) + 20)} for row in plate_rows("p1")]
    with pytest.raises(SystemExit) as exc:
        run_main(tmp_path, data=write_plate_csv(tmp_path, rows))
    assert exc.value.code == 1
    assert "None of the wells in the layout" in (tmp_path / "run.log").read_text()


def test_main_requires_a_well_specification(tmp_path, capsys):
    with pytest.raises(SystemExit) as exc:
        main(["--wellmap", write_layout(tmp_path), "--data", write_plate_csv(tmp_path, plate_rows("p1")),
              "--cutoff", "10", "--outfile", str(tmp_path / "o.csv"), "--logfile", str(tmp_path / "l.log"),
              "--plate_name", "plate"])
    assert exc.value.code == 2
    assert "--well_name" in capsys.readouterr().err


def test_main_all_positive_plate_succeeds(tmp_path):
    path = write_plate_csv(tmp_path, plate_rows("p1", positives=(4, 4, 4)))
    result = run_main(tmp_path, data=path)
    assert np.isinf(result["mpn"].iloc[0])


def test_main_version(capsys):
    with pytest.raises(SystemExit) as exc:
        main(["--version"])
    assert exc.value.code == 0
    assert micrompn.__version__ in capsys.readouterr().out


def test_main_quiet_stdout_for_normal_runs(tmp_path, capsys):
    run_main(tmp_path)
    assert "dilution" not in capsys.readouterr().out  # no dataframes printed


# --- bundled example data ----------------------------------------------------

def test_example1_matches_bundled_output(data_dir, tmp_path):
    out = tmp_path / "example.csv"
    main(["--wellmap", str(data_dir / "example1_mapfile.toml"), "--data", str(data_dir / "example1_plate_data.csv"),
          "--well_name", "plate_well", "--plate_name", "plate_unique", "--cutoff", "6", "--trim_positives",
          "--outfile", str(out), "--logfile", str(tmp_path / "ex.log")])
    got = pd.read_csv(out, index_col=0, dtype={"sample": str})
    expected = pd.read_csv(data_dir / "example1-output.csv", index_col=0, dtype={"sample": str})
    assert len(got) == 24
    assert set(got["sample"]) == {"1"}
    pd.testing.assert_frame_equal(got, expected, rtol=1e-6)
    assert (got["lower"] < got["mpn"]).all() and (got["mpn"] < got["upper"]).all()


def test_example1_directory_input(data_dir, tmp_path):
    folder = tmp_path / "plates"
    folder.mkdir()
    (folder / "example1_plate_data.csv").write_text((data_dir / "example1_plate_data.csv").read_text())
    out = tmp_path / "dir.csv"
    main(["--wellmap", str(data_dir / "example1_mapfile.toml"), "--data", str(folder), "--well_name", "plate_well",
          "--plate_name", "plate_unique", "--cutoff", "6", "--trim_positives", "--outfile", str(out),
          "--logfile", str(tmp_path / "dir.log")])
    expected = pd.read_csv(data_dir / "example1-output.csv", index_col=0, dtype={"sample": str})
    pd.testing.assert_frame_equal(pd.read_csv(out, index_col=0, dtype={"sample": str}), expected, rtol=1e-6)


def test_384_well_example_matches_published_estimates(data_dir, tmp_path):
    folder = data_dir / "additional_plate_layout_examples" / "micrompn_384_mock" / "384_6_samples"
    out = tmp_path / "384.csv"
    main(["--wellmap", str(folder / "microplate_384_6_samples_vertical_dilutions.txt"),
          "--data", str(folder / "384_6_samples_vertical_dilutions.csv"), "--well_name", "plate_well",
          "--plate_name", "plate_unique", "--cutoff", "100", "--outfile", str(out), "--logfile", str(tmp_path / "384.log")])
    got = pd.read_csv(out, index_col=0)
    shipped = pd.read_csv(folder / "OUTFILE_384_6_samples_vertical_dilutions.csv", index_col=0)
    assert len(got) == len(shipped)
    numeric = ["mpn", "mpn_adj", "upper", "lower", "rarity"]
    pd.testing.assert_frame_equal(got[["plate"] + numeric].reset_index(drop=True),
                                  shipped[["plate"] + numeric].reset_index(drop=True), rtol=1e-6)
