"""MicroMPN: a Python command line program for automating microbiology most probable
   number (MPN) estimates in laboratory microplates

   United States Department of Agriculture

"""
import argparse
import logging
import re
import sys
from pathlib import Path
from typing import List, Optional, Tuple

import numpy as np
import pandas as pd
import wellmap

from micrompn.mpn import mpn as estimate_mpn

try:
    from micrompn._version import __version__
except ImportError:  # running from a source tree that has not been built or installed
    __version__ = "unknown"

logger = logging.getLogger("micrompn")

# Columns that the wellmap layout file must define
REQUIRED_LAYOUT_COLUMNS = ("sample", "dilution")
# Wells such as A1, A01, h12 or AF48: row letters followed by a column number
_WELL_PATTERN = re.compile(r"^\s*([A-Za-z]+)\s*0*(\d+)\s*$")


def myparser() -> argparse.ArgumentParser:
    """Create the command line argument parser for MicroMPN

    :return: The configured argument parser
    :rtype: argparse.ArgumentParser
    """

    parser = argparse.ArgumentParser(
        description='MicroMPN: Software to estimate Most Probable Number (MPN) bacterial abundance from microplates')
    parser.add_argument('--wellmap', type=str, required=True, help='A TOML file  with plate layout specified in wellmap format ')
    parser.add_argument('--data', type=str, required=True, help='A csv file or a directory containing csv files with the plate name, optical value, and well or row and column data')
    parser.add_argument('--cutoff', type=float, required=True, help='The value from the plate reader above which a well is classified as positive')
    parser.add_argument('--outfile', type=str, required=True, help='The file path and name for the results')
    parser.add_argument('--plate_name', type=str, default='plate', help='The name of the column containing the plate identifier in the data file')
    parser.add_argument('--value_name', type=str, default='rfu', help='The name of the column containing the optical signal column in the data file')
    parser.add_argument('--well_name', type=str, required=False, help='The name of the column containing the well identifier in the data file')
    parser.add_argument('--col_name', type=str, required=False, help='The name of the column containing the plate column identifier in the data file')
    parser.add_argument('--row_name', type=str, required=False, help='The name of the column containing the plate row identifier in the data file')
    parser.add_argument('--zero_padded', action='store_true', help='Deprecated and no longer needed: well names such as A1 and A01 are both accepted')
    parser.add_argument('--trim_positives', action='store_true', help='If present, the list of positive wells will be trimmed to the most dilute  \
                                                                    all positive dilution and the least dilute all negative dilution. This helps if early dilutions are turbid. ')
    parser.add_argument('--version', '-v', action='version', version="%(prog)s (" + __version__ + ")")
    parser.add_argument('--logfile', '-l', type=str, default="micrompn.log")
    return parser


def _logger_setup(logfile: str) -> logging.Logger:
    """Set up logging for micrompn: INFO to the console and DEBUG to a file.

    Calling this repeatedly replaces the handlers added by an earlier call, so
    messages are never duplicated. Nothing is written until it is called, so
    importing the package does not create a log file.

    :param logfile: The path for the log file
    :type logfile: str
    :return: The configured logger
    :rtype: logging.Logger
    """
    for handler in list(logger.handlers):
        logger.removeHandler(handler)
        handler.close()
    logger.setLevel(logging.DEBUG)
    formatter = logging.Formatter('%(asctime)s %(name)-12s %(levelname)-8s %(message)s')
    console = logging.StreamHandler()
    console.setLevel(logging.INFO)
    console.setFormatter(formatter)
    logger.addHandler(console)
    file_handler = logging.FileHandler(logfile)
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    return logger


def split_dataframe(df: pd.DataFrame) -> Tuple[List[pd.DataFrame], np.ndarray]:
    """ Break a dataframe of plate and layout data into one dataframe per plate and sample.

    A 'plate_sample' column is added to the input dataframe.

    :param df: A dataframe containing plate and sample columns
    :type df: pd.DataFrame
    :return:  A list of dataframes split by plate and sample, in order of first appearance,
              and an array of the matching 'plate_sample' names
    :rtype: Tuple[List[pd.DataFrame], np.ndarray]
    """
    df['plate_sample'] = df["plate"].astype(str) + '_' + df['sample'].astype(str)
    list_of_dfs = []
    unique_samples = []
    for (plate, sample), group in df.groupby(
        [df['plate'].astype(str), df['sample'].astype(str)],
        sort=False,
    ):
        list_of_dfs.append(group)
        unique_samples.append(f"{plate}_{sample}")
    return list_of_dfs, np.asarray(unique_samples, dtype=object)


def count_above_cutoff(df: pd.DataFrame, cutoff: float) -> np.ndarray:
    """ Count how many wells are above a cutoff value at each dilution.

    :param df: The input dataframe containing 'dilution' and 'value' columns
    :type df: pd.DataFrame
    :param cutoff: The value above which a well is considered positive
    :type cutoff: float
    :return: The count of positive wells at each dilution, ordered from the
             highest dilution value (most concentrated) to the lowest
    :rtype: np.ndarray
    """
    counts = df.groupby('dilution')['value'].apply(lambda values: int(np.sum(values > cutoff)))
    return counts.sort_index(ascending=False).to_numpy()


def count_wells(df: pd.DataFrame) -> np.ndarray:
    """ Count the wells with a measurement at each dilution, in the same order as count_above_cutoff.

    :param df: The input dataframe containing 'dilution' and 'value' columns
    :type df: pd.DataFrame
    :return: The number of wells with a value at each dilution
    :rtype: np.ndarray
    """
    return df.groupby('dilution')['value'].count().sort_index(ascending=False).to_numpy()


def trim_counts(positive: np.ndarray, tubes: np.ndarray, dilution: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """ Trim the data to the most dilute all-positive dilution and the least dilute all-negative dilution.
        This is useful when turbidity in early dilutions reduces fluorescence.

    The inputs are ordered from the most concentrated dilution to the most dilute. If
    the counts are not monotone (the last all-positive dilution comes after the first
    all-negative one), or there is no all-positive or no all-negative dilution, the
    data is returned untrimmed.

    :param positive: A vector of number of positive tubes at each dilution level.
    :type positive: np.ndarray
    :param tubes: A vector of total number of tubes at each dilution level.
    :type tubes: np.ndarray
    :param dilution: A vector of the dilution for each group of wells
    :type dilution: np.ndarray
    :return: A tuple of trimmed np arrays: positive, tubes, and dilution
    :rtype: Tuple[np.ndarray, np.ndarray, np.ndarray]
    """
    arr = positive / tubes
    ones = np.where(np.isclose(arr, 1))[0]
    zeros = np.where(np.isclose(arr, 0))[0]
    if len(ones) == 0 or len(zeros) == 0:
        logger.warning("An all positive or all negative dilution could not be found. Returning the untrimmed vector for this sample")
        return (positive, tubes, dilution)
    min_idx = ones[-1]
    max_idx = zeros[0] + 1
    if min_idx >= max_idx:
        logger.warning("The all positive dilutions do not come before the all negative dilutions. Returning the untrimmed vector for this sample")
        return (positive, tubes, dilution)
    return (positive[min_idx:max_idx], tubes[min_idx:max_idx], dilution[min_idx:max_idx])


def _normalize_wells(wells: pd.Series) -> pd.Series:
    """Convert well names such as A01 or a1 to the unpadded upper-case form used by wellmap (A1)

    :raises ValueError: If a well name is not a row letter followed by a column number
    """
    parsed = wells.astype(str).str.extract(_WELL_PATTERN)
    bad = parsed[0].isna()
    if bad.any():
        raise ValueError("Unrecognized well names (expected e.g. A1 or A01): {}".format(
            ", ".join(map(repr, wells[bad].astype(str).unique()[:5]))))
    return parsed[0].str.upper() + parsed[1]


def import_plate(platefile: str,
                 plate_name: str,
                 well_name: Optional[str],
                 col_name: Optional[str],
                 row_name: Optional[str],
                 value_name: str,
                 zero_padded: bool = False) -> pd.DataFrame:
    """ Import a csv of plate reader data and convert it to a uniform
        format for merging with the plate layout file. This works for 96 and 384 well plates but not 1536 wells

    Well names are normalized to the unpadded form used by wellmap (A1), so zero-padded
    (A01) and lower-case names are accepted without any option.

    :param platefile: A string of the path to the file.
    :type platefile: str
    :param plate_name: A column label with a unique plate name.
    :type plate_name: str
    :param well_name: A column label for the well name (e.g. A1 or A01), optional if col and row are provided.
    :type well_name: str
    :param col_name: A column label for the column number (e.g. 12). row_name must be provided too. Optional if well_name is provided.
    :type col_name: str
    :param row_name: A column label for the row letter (e.g. D). col_name must be provided too. Optional if well_name is provided.
    :type row_name: str
    :param value_name: A column label for the optical measurement used to determine growth in the well
    :type value_name: str
    :param zero_padded: Deprecated and ignored: zero-padded and unpadded well names are both accepted.
    :type zero_padded: bool
    :raises ValueError: If columns are missing, wells or values are malformed, or a plate has duplicate wells
    :return: A dataframe with plate, well, col, row and value columns for merging with the plate layout dataframe.
    :rtype: pd.DataFrame
    """
    if not (well_name or (col_name and row_name)):
        raise ValueError("you need to specify the columns to use for microplate well or microplate column and row.")
    plate = pd.read_csv(platefile, skipinitialspace=True)
    plate.columns = plate.columns.str.strip()
    needed = [plate_name, value_name] + ([col_name, row_name] if (col_name and row_name) else [well_name])
    missing = [name for name in needed if name not in plate.columns]
    if missing:
        raise ValueError("{} is missing column(s) {}. Columns found: {}".format(platefile, missing, list(plate.columns)))

    if col_name and row_name:
        wells = plate[row_name].astype(str).str.strip() + plate[col_name].astype(str).str.strip()
    else:
        wells = plate[well_name]
    wells = _normalize_wells(wells)
    values = pd.to_numeric(plate[value_name], errors='coerce')
    unreadable = values.isna() & plate[value_name].notna()
    if unreadable.any():
        raise ValueError("{} has non-numeric values in column {!r}, e.g. {}".format(
            platefile, value_name, ", ".join(map(repr, plate.loc[unreadable, value_name].unique()[:5]))))

    parts = wells.str.extract(_WELL_PATTERN)
    cleanplate = pd.DataFrame({
        'plate': plate[plate_name].astype(str),
        'well': wells,
        'col': parts[1].astype(int),
        'row': parts[0].str.upper(),
        'value': values,
    })
    duplicated = cleanplate.duplicated(subset=['plate', 'well'], keep=False)
    if duplicated.any():
        examples = sorted({"{}:{}".format(p, w) for p, w in cleanplate.loc[duplicated, ['plate', 'well']].head(10).itertuples(index=False)})
        raise ValueError("{} has more than one measurement for the same well of a plate, e.g. {}".format(platefile, ", ".join(examples)))
    return cleanplate


def process_plate(wellmap_file: str, plate_df: pd.DataFrame, args: argparse.Namespace) -> pd.DataFrame:
    """Merge plate data with the layout and return MPN estimates and statistics for each plate and sample

    :param wellmap_file: Path to the Wellmap layout TOML file
    :type wellmap_file: str
    :param plate_df: A dataframe of plate reader data from one or more plates, as returned by import_plate
    :type plate_df: pd.DataFrame
    :param args: The input parameter arguments; needs `cutoff` and `trim_positives`
    :type args: argparse.Namespace
    :raises ValueError: If the layout lacks sample or dilution columns, or no layout wells match the data
    :return: A data frame of plate, sample, MPN and MPN statistics
    :rtype: pd.DataFrame
    """
    layout = wellmap.load(toml_path=wellmap_file)
    missing = [name for name in REQUIRED_LAYOUT_COLUMNS if name not in layout.columns]
    if missing:
        raise ValueError("The wellmap layout {} must define {} for every well".format(wellmap_file, " and ".join(missing)))
    data = layout.merge(right=plate_df, on="well", how='left')
    unmatched = data['plate'].isna()
    if unmatched.all():
        raise ValueError("None of the wells in the layout {} were found in the plate data. "
                         "Check the well names and the layout size.".format(wellmap_file))
    if unmatched.any():
        logger.warning("%d layout wells (e.g. %s) have no plate data and were skipped",
                       unmatched.sum(), ", ".join(data.loc[unmatched, 'well'].head(5)))
        data = data[~unmatched]

    list_of_dfs, _ = split_dataframe(data)
    rows = []
    for df in list_of_dfs:
        plate, sample = df['plate'].iloc[0], str(df['sample'].iloc[0])
        try:
            dilutions = np.sort(df['dilution'].dropna().unique())[::-1]
            positive = count_above_cutoff(df, args.cutoff)
            tubes = count_wells(df)
            if args.trim_positives:
                positive, tubes, dilutions = trim_counts(positive, tubes, dilutions)
            mobj = estimate_mpn(positive, tubes, dilutions)
        except Exception as e:
            raise ValueError("Could not estimate the MPN for plate {!r}, sample {!r}: {}".format(plate, sample, e)) from e
        rows.append({'plate': plate, 'sample': sample, 'mpn': mobj['MPN'], 'mpn_adj': mobj['MPN_adj'],
                     'upper': mobj['UB'], 'lower': mobj['LB'], 'rarity': mobj['RI']})
    columns = {'plate': str, 'sample': str, 'mpn': float, 'mpn_adj': float, 'upper': float, 'lower': float, 'rarity': float}
    return pd.DataFrame(rows, columns=list(columns)).astype(columns)


def is_file_or_directory(path: str) -> bool:
    """Check whether a path is a file or a directory

    :param path: the file or directory
    :type path: str
    :raises FileNotFoundError: If the path is neither a file nor a directory
    :return: True if a file, False if a directory
    :rtype: bool
    """
    if Path(path).is_file():
        return True
    if Path(path).is_dir():
        return False
    raise FileNotFoundError("{} was not found".format(path))


def main(arglist: Optional[list] = None) -> None:
    """An entry point to run the full micrompn workflow

    :param arglist: A list of arguments, used for testing, defaults to None
    :type arglist: list, optional
    """
    parser = myparser()
    args = parser.parse_args(arglist)
    if not (args.well_name or (args.col_name and args.row_name)):
        parser.error("specify --well_name, or both --row_name and --col_name")
    _logger_setup(args.logfile)
    try:
        logger.info("Starting microMPN")
        logger.info("Input parameters and arguments for the run:")
        logger.info(args)
        logger.info("Importing data from {} and {}".format(args.wellmap, args.data))
        if is_file_or_directory(args.data):
            plate_files = [Path(args.data)]
        else:
            plate_files = sorted(Path(args.data).glob("*.csv"))
            if not plate_files:
                raise FileNotFoundError("No .csv files were found in {}".format(args.data))
        plates = [import_plate(platefile=str(plate_file),
                               plate_name=args.plate_name,
                               well_name=args.well_name,
                               col_name=args.col_name,
                               row_name=args.row_name,
                               value_name=args.value_name,
                               zero_padded=args.zero_padded) for plate_file in plate_files]
        plate_df = pd.concat(plates, ignore_index=True)
        if plate_df.duplicated(subset=['plate', 'well']).any():
            raise ValueError("The same plate name and well appears in more than one data file")
        results = process_plate(args.wellmap, plate_df, args=args)
        results.to_csv(args.outfile)
        logger.info("Completed MPN estimation. Results are in {}".format(args.outfile))
    except Exception as e:
        logger.exception(e)
        sys.exit(1)
