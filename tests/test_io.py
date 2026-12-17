import tempfile
import unittest
from pathlib import Path

import pandas as pd

import watercolorlab as wcl


class AscReaderTests(unittest.TestCase):
    def test_read_asc_spectrum_skips_header_and_indexes_by_wavelength(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'sample.asc'
            path.write_text(
                'Instrument metadata\n#DATA\n400\t0.1\n500\t0.2\n',
                encoding='utf-8',
            )

            spectrum = wcl.read_asc_spectrum(path)

        expected = pd.Series(
            [0.1, 0.2],
            index=pd.Index([400, 500], name='wavelength'),
            name='absorbance',
        )
        pd.testing.assert_series_equal(spectrum, expected)

    def test_read_asc_spectrum_requires_data_marker(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'sample.asc'
            path.write_text('Instrument metadata\n', encoding='utf-8')

            with self.assertRaisesRegex(ValueError, 'No #DATA marker'):
                wcl.read_asc_spectrum(path)

    def test_read_asc_files_combines_files_in_sorted_order(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            (path / 'b.asc').write_text(
                'metadata\n#DATA\n500\t0.4\n400\t0.3\n',
                encoding='utf-8',
            )
            (path / 'A.ASC').write_text(
                'metadata\n#DATA\n400\t0.1\n500\t0.2\n',
                encoding='utf-8',
            )

            result = wcl.read_asc_files(path)

        expected = pd.DataFrame(
            {
                'Wavelength': [400, 500],
                'A': [0.1, 0.2],
                'b': [0.3, 0.4],
            }
        )
        pd.testing.assert_frame_equal(result, expected)
