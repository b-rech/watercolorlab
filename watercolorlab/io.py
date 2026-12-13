'''
Module: io.py
Purpose: Read laboratory spectral measurement files.
Author: Bruno Rech
Institution: INPE
Created: 2026-03-12
Python: 3.11+

Dependencies: numpy, olefile, pandas, parse

Public API: read_files, read_spc_files
'''

# %% Dependencies

from pathlib import Path
import numpy as np
import olefile
import pandas as pd
from parse import parse


# %% Shimadzu SPC stream paths ---------------------------------------------------------

_SPC_X_STREAM = (
    'DataStorage1',
    'DataSetGroup',
    'DataSet1',
    'DataSpectrumStorage',
    'Data',
    'X Data.1',
)
_SPC_Y_STREAM = (
    'DataStorage1',
    'DataSetGroup',
    'DataSet1',
    'DataSpectrumStorage',
    'Data',
    'Y Data.1',
)


def read_spc_files(path, output_path=None):
    '''
    Read Shimadzu SPC files stored in OLE compound documents.

    Parameters
    ----------
    path : str or pathlib.Path
        Directory containing ``.spc`` files. Files are read in sorted
        case-insensitive filename order.

    output_path : str or pathlib.Path, optional
        If provided, save the returned table as a tab-separated text file.

    Returns
    -------
    pandas.DataFrame
        A table with increasing ``Wavelength`` values as its first column and
        one column per SPC file, named from the file stem.

    Raises
    ------
    FileNotFoundError
        If ``path`` or ``output_path``'s parent does not exist.
    NotADirectoryError
        If ``path`` is not a directory.
    ValueError
        If no SPC files are found, an SPC file is malformed, file stems are
        duplicated, or files do not use the same wavelength grid.
    '''

    # Validate the input directory before looking for measurement files.
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f'Path does not exist: {path}')
    if not path.is_dir():
        raise NotADirectoryError(f'Expected a directory, got: {path}')

    # Discover only SPC files and sort them for reproducible column ordering.
    files = sorted(
        (file_path for file_path in path.iterdir()
         if file_path.is_file() and file_path.suffix.lower() == '.spc'),
        key=lambda file_path: file_path.name.casefold(),
    )
    if not files:
        raise ValueError(f'No .spc files were found in {path}')

    # File stems become column names, so duplicate stems would be ambiguous.
    names = [file_path.stem for file_path in files]
    if len(names) != len(set(names)):
        raise ValueError(
            'SPC filenames must have unique stems to create DataFrame columns'
        )

    # Read each OLE document and collect its wavelength and intensity arrays.
    curves = {}
    wavelengths = None

    for file_path in files:
        # Shimadzu stores the X and Y arrays in separate OLE streams.
        with olefile.OleFileIO(str(file_path)) as ole:
            x_bytes = ole.openstream(list(_SPC_X_STREAM)).read()
            y_bytes = ole.openstream(list(_SPC_Y_STREAM)).read()

        # Each stream is expected to contain complete float64 values.
        if len(x_bytes) % np.dtype(np.float64).itemsize:
            raise ValueError(
                f'X data in {file_path} is not a sequence of float64 values'
            )
        if len(y_bytes) % np.dtype(np.float64).itemsize:
            raise ValueError(
                f'Y data in {file_path} is not a sequence of float64 values'
            )

        # Decode the raw bytes and require paired X/Y measurements.
        x = np.frombuffer(x_bytes, dtype=np.float64)
        y = np.frombuffer(y_bytes, dtype=np.float64)
        if x.size != y.size:
            raise ValueError(
                f'X and Y data lengths differ in {file_path}: '
                f'{x.size} versus {y.size}'
            )

        # Remove invalid pairs while keeping wavelengths and intensities aligned.
        n = x.size
        valid = np.isfinite(x[:n]) & np.isfinite(y[:n])
        x = x[:n][valid]
        y = y[:n][valid]

        # Normalize instrument output order while keeping each pair aligned.
        order = np.argsort(x)
        x = x[order]
        y = y[order]

        # All files must share one grid so their curves can form one table.
        if x.size == 0:
            raise ValueError(f'No finite spectral data found in {file_path}')
        if wavelengths is None:
            wavelengths = x
        elif not np.array_equal(wavelengths, x):
            raise ValueError(
                f'Wavelength grid in {file_path} differs from the first file'
            )

        curves[file_path.stem] = y

    # Put the common wavelength column before the individual spectra.
    data = {'Wavelength': wavelengths}
    data.update(curves)
    result = pd.DataFrame(data)

    if output_path is not None:
        # Export only when requested; reading remains free of file side effects.
        output_path = Path(output_path)
        if not output_path.parent.exists():
            raise FileNotFoundError(
                f'Output directory does not exist: {output_path.parent}'
            )
        result.to_csv(output_path, index=False, sep='\t', decimal='.')

    return result


# %% Function to read files ------------------------------------------------------------

def read_files(path,
               instrument,
               format_string,
               sample_pattern,
               blank_pattern,
               depig_pattern=None,
               decimal='.'):
    '''
    Read and combine spectrophotometric measurement files.

    Parameters
    ----------
    path : str or pathlib.Path
        Directory containing the measurement files. The directory must contain
        only files from the dataset to be read.

    instrument : str
        Instrument that generated the files. Supported values are ``'wpi'``,
        ``'perkinelmer'``, ``'shimadzu'``, and ``'drawell'``.

    format_string : str
        ``parse``-compatible template used to extract metadata from each file
        name. It must contain the fields ``pattern`` and ``id``.

        For example, ``'{pattern}_{id}_{replicate}_{campaign}'`` parses a
        filename such as ``'station_01_a_c01'`` into named fields.

        See the ``parse`` package documentation for template syntax.

    sample_pattern : str
        Value of the parsed ``pattern`` field used to identify sample
        measurements.

    blank_pattern : str
        Value of the parsed ``pattern`` field used to identify blank
        measurements.

    depig_pattern : str, optional
        Substring used to classify depigmented measurements. When provided,
        the returned DataFrame includes ``is_depig`` and ``is_total`` columns.

    decimal : str, default='.'
        Decimal separator used when reading the measurement files.

    Returns
    -------
    pandas.DataFrame
        DataFrame indexed by ``key``. It contains the metadata parsed from
        each filename, the boolean columns ``is_blank`` and ``is_sample``,
        optional depigmentation flags, and one column per wavelength.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist.
    NotADirectoryError
        If ``path`` is not a directory.
    ValueError
        If the instrument is unsupported, the format is missing ``pattern``
        or ``id``, or a filename cannot be parsed.
    '''

    # -------------------------------------------------------------------------
    # Initial checks
    # -------------------------------------------------------------------------

    # Check format string consistency
    if 'id' not in format_string:
        raise ValueError('The format string must contain an "id" string')
    if 'pattern' not in format_string:
        raise ValueError('The format string must contain a "pattern" string')

    # Update path
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f'Path does not exist: {path}')
    if not path.is_dir():
        raise NotADirectoryError(f'Expected a directory, got: {path}')

    supported_instruments = {'wpi', 'shimadzu', 'perkinelmer', 'drawell'}
    if instrument not in supported_instruments:
        raise ValueError(
            'Unsupported instrument. Supported values are: '
            f'{sorted(supported_instruments)}'
        )

    # -------------------------------------------------------------------------
    # Specific processing of WPI data
    # -------------------------------------------------------------------------

    if instrument == 'wpi':

        # Create dict to receive curves
        curve_dict = {}

        # Iterate over files
        for file_path in path.iterdir():

            # Skip .csv files
            # Ignore directories and instrument files that do not belong to
            # the WPI text-file branch; this prevents Path objects and CSV
            # exports from being passed to read_table.
            # Drawell text tables must be regular files; CSV and directory
            # entries are not valid inputs to this instrument parser.
            if not file_path.is_file() or file_path.suffix.lower() == '.csv':
                continue

            # Open file
            raw = pd.read_table(filepath_or_buffer=file_path,
                                decimal=decimal,
                                index_col=0,
                                skiprows=44,
                                header=None,
                                encoding='latin1',
                                engine='python')

            # Add to list
            curve_dict[file_path.stem] = raw.dropna().mean(axis=1)

        # Create dataframe
        curves = pd.DataFrame(curve_dict).transpose()

    # -------------------------------------------------------------------------
    # Specific processing of Shimadzu data
    # -------------------------------------------------------------------------

    elif instrument == 'shimadzu':

        # Create list to store tables
        table_list = []

        # Iterate over files
        for file_path in path.iterdir():

            # Skip files not in TXT format
            # Filter both file type and path type because iterating a directory
            # may return subdirectories that have a misleading .txt suffix.
            if not file_path.is_file() or file_path.suffix.lower() != '.txt':
                continue

            # Open and store
            raw = pd.read_table(file_path, decimal=decimal, index_col=0)
            raw.index.rename('wl', inplace=True)
            table_list.append(raw)
            print(f'Reading {file_path}')

        # Concatenate and transpose
        if not table_list:
            raise ValueError(
                f'No files were found in {path} for instrument "{instrument}"'
                )

        curves = pd.concat(table_list, axis=1).transpose()

        # Format wavelengths to integer
        curves.columns = curves.columns.map(int)

    # -------------------------------------------------------------------------
    # Specific processing of PerkinElmer data
    # -------------------------------------------------------------------------
    elif instrument == 'perkinelmer':

        # Create dict to receive curves
        curve_dict = {}

        # Iterate over files
        for file_path in path.iterdir():

            # Open file
            # PerkinElmer files are CSV files only. Skipping directories and
            # unrelated extensions prevents parser errors for export artifacts.
            if not file_path.is_file() or file_path.suffix.lower() != '.csv':
                continue
            raw = pd.read_csv(filepath_or_buffer=file_path,
                              sep=';',
                              decimal=decimal,
                              index_col=0,
                              skiprows=1)

            # Reverse if wavelengths are in decreasing order
            if raw.index[0] > raw.index[-1]:
                raw = raw[::-1]

            # Add to list
            curve_dict[file_path.stem] = raw.dropna().mean(axis=1)

        # Create dataframe
        curves = pd.DataFrame(curve_dict).transpose()

    # -------------------------------------------------------------------------
    # Specific processing of Drawell data
    # -------------------------------------------------------------------------

    elif instrument == 'drawell':

        # Create dict to receive curves
        curve_dict = {}

        # Iterate over files
        for file_path in path.iterdir():

            # Skip .csv files
            if not file_path.is_file() or file_path.suffix.lower() == '.csv':
                continue

            # Open file
            raw = pd.read_table(filepath_or_buffer=file_path,
                                decimal=decimal,
                                sep=r'\s+',
                                skiprows=6,
                                index_col=1,
                                encoding='latin1',
                                engine='python')

            # Add to list
            curve_dict[file_path.stem] = raw['Abs'].dropna()

        # Create dataframe
        curves = pd.DataFrame(curve_dict).transpose()

    # -------------------------------------------------------------------------
    # Further processing of data
    # -------------------------------------------------------------------------

    # Check for NaN
    if curves.isna().any().any():
        print('Warning: there are NaNs in the data')

    # Parse names
    # Parse every curve name into a structured metadata row and fail
    # immediately for a missing match instead of dereferencing a None result.
    # This preserves the original filename as context in the error message.
    parsed_rows = []
    for curve_name in curves.index:
        try:
            parsed = parse(format_string, curve_name)
        except (AttributeError, TypeError, ValueError) as exc:
            raise ValueError(
                '\nCould not parse metadata. Check "format_string" '
                'and the consistency of the naming convention'
            ) from exc
        if parsed is None or parsed.named is None:
            raise ValueError(
                f'Could not parse filename metadata for {curve_name!r}. '
                'Check "format_string" and the naming convention.'
            )
        parsed_rows.append(parsed.named)

    # Create dataframe with metadata
    meta = pd.DataFrame(parsed_rows, index=curves.index)

    missing_fields = {'pattern', 'id'} - set(meta.columns)
    if missing_fields:
        raise ValueError(
            'Parsed metadata is missing required fields: '
            f'{sorted(missing_fields)}'
        )

    # Create column to identify sample and blank measurements
    meta['is_blank'] = meta['pattern'] == blank_pattern
    meta['is_sample'] = meta['pattern'] == sample_pattern

    if depig_pattern is not None:
        meta['is_depig'] = [depig_pattern in x for x in curves.index]
        meta['is_total'] = [depig_pattern not in x for x in curves.index]

    # Final dataframe
    df = meta.merge(curves, left_index=True, right_index=True)
    df.index.name = 'key'

    # Return data
    return df

# %%
