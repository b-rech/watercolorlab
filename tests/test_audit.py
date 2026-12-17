import tempfile
import unittest
from pathlib import Path

import pandas as pd

import watercolorlab as wcl


class AuditTests(unittest.TestCase):
    """Regression tests for audit findings that previously escaped validation."""

    def test_spectra_only_normalizes_integer_numeric_columns(self):
        """Metadata containing digits must not be detected as a wavelength."""
        data = pd.DataFrame(
            {
                'id': ['A', 'B'],
                'campaign_1': ['c1', 'c2'],
                '400': [1.0, 2.0],
                '500.0': [3.0, 4.0],
                'note': ['x', 'y'],
            }
        )

        spectra = wcl.Spectra(data)

        self.assertEqual(spectra.wls.tolist(), [400, 500])
        self.assertEqual(spectra.raw_spectra.columns.tolist(), [400, 500])
        self.assertEqual(getattr(spectra, 'campaign_1').tolist(), ['c1', 'c2'])

    def test_spectra_rejects_duplicate_normalized_wavelength_columns(self):
        """Duplicate 400 and 400.0 labels must be rejected after normalization."""
        data = pd.DataFrame(
            {
                'id': ['A'],
                '400': [1.0],
                '400.0': [2.0],
            }
        )

        with self.assertRaisesRegex(ValueError, 'duplicate'):
            wcl.Spectra(data)

    def test_public_version_matches_project_version(self):
        """The runtime package version must remain synchronized with packaging."""
        self.assertEqual(wcl.__version__, '1.0.0')

    def test_read_files_rejects_unparseable_curve_name(self):
        """A filename that does not match the parse template must raise clearly."""
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            (path / 'station.csv').write_text(
                'Wavelength;A\n400;1\n500;2\n',
                encoding='utf-8',
            )

            with self.assertRaisesRegex(ValueError, 'Could not parse'):
                wcl.read_files(
                    path=path,
                    instrument='perkinelmer',
                    format_string='{pattern}_{id}',
                    sample_pattern='sample',
                    blank_pattern='blank',
                )

    def test_cdom_rejects_boolean_mask_values(self):
        """Integer-valued blank masks must not be accepted as booleans."""
        data = pd.DataFrame(
            {
                'id': ['A'],
                'is_blank': [1],
                'is_sample': [True],
                '400': [0.1],
                '500': [0.2],
            }
        )
        spectra = wcl.Spectra(data)

        with self.assertRaisesRegex(TypeError, 'is_blank'):
            spectra.cdom.compute_absorption(blank=False)

    def test_consistency_rejects_boolean_std_threshold(self):
        """bool must not be silently coerced into a numerical spread threshold."""
        data = pd.DataFrame(
            {
                'id': ['A', 'A'],
                '400': [1.0, 1.1],
                '500': [2.0, 2.1],
            }
        )
        spectra = wcl.Spectra(data)

        with self.assertRaisesRegex(ValueError, 'std_threshold'):
            spectra.consistency.check(std_threshold=True)

    def test_particulate_custom_absorbance_blanks_run_successfully(self):
        """Absorbance custom blanks should run through the four-part paired calculation."""
        data = pd.DataFrame(
            {
                'id': ['A', 'A', 'A', 'A', 'blank', 'blank'],
                'rmode': ['T', 'R', 'T', 'R', 'T', 'R'],
                'is_blank': [False, False, False, False, True, True],
                'is_sample': [True, True, True, True, False, False],
                'is_total': [True, True, False, False, True, True],
                '400': [0.10, 0.08, 0.08, 0.07, 0.10, 0.08],
                '500': [0.08, 0.06, 0.06, 0.05, 0.08, 0.06],
                '750': [0.04, 0.03, 0.03, 0.02, 0.04, 0.03],
                '800': [0.03, 0.02, 0.02, 0.01, 0.03, 0.02],
            }
        )
        spectra = wcl.Spectra(data)
        custom_blanks = pd.DataFrame(
            {
                '400': [0.10, 0.08],
                '500': [0.08, 0.06],
                '750': [0.04, 0.03],
                '800': [0.03, 0.02],
            },
            index=['T', 'R'],
        )

        result = spectra.particulate.compute_absorption(
            vol_diameter=(0.001, 0.047),
            type_measurement='absorbance',
            wl_offset=800,
            use_tau=False,
            custom_blanks=custom_blanks,
        )

        self.assertIs(result, spectra)
        self.assertIsNotNone(spectra.part_abs_total)
        self.assertIsNotNone(spectra.part_abs_depig)
        self.assertFalse(spectra.part_abs_total.isna().any().any())
        self.assertFalse(spectra.part_abs_depig.isna().any().any())

    def test_particulate_matches_zero_padded_sample_ids_to_numeric_geometry_ids(self):
        """A filename ID such as '090' should match metadata ID 90."""
        data = pd.DataFrame(
            {
                'id': ['090', '090', '090', '090'],
                'rmode': ['T', 'R', 'T', 'R'],
                'is_blank': [False, False, False, False],
                'is_sample': [True, True, True, True],
                'is_total': [True, True, False, False],
                '400': [0.10, 0.08, 0.08, 0.07],
                '500': [0.08, 0.06, 0.06, 0.05],
                '750': [0.04, 0.03, 0.03, 0.02],
                '800': [0.03, 0.02, 0.02, 0.01],
            }
        )
        spectra = wcl.Spectra(data)
        geometry = pd.DataFrame(
            {'volume': [0.001], 'diameter': [0.047]},
            index=pd.Index([90], name='id'),
        )
        custom_blanks = pd.DataFrame(
            {
                '400': [0.10, 0.08],
                '500': [0.08, 0.06],
                '750': [0.04, 0.03],
                '800': [0.03, 0.02],
            },
            index=['T', 'R'],
        )

        spectra.particulate.compute_absorption(
            vol_diameter=geometry,
            type_measurement='od',
            wl_offset=800,
            custom_blanks=custom_blanks,
        )

        self.assertEqual(spectra.part_abs_total.index.tolist(), ['090'])
        self.assertFalse(spectra.part_abs_total.isna().any().any())

        ambiguous_geometry = pd.DataFrame(
            {
                'volume': [0.001, 0.002],
                'diameter': [0.047, 0.047],
            },
            index=pd.Index([90, '090'], name='id'),
        )
        with self.assertRaisesRegex(ValueError, 'remain unique'):
            wcl.Spectra(data).particulate.compute_absorption(
                vol_diameter=ambiguous_geometry,
                type_measurement='od',
                wl_offset=800,
                custom_blanks=custom_blanks,
            )


if __name__ == '__main__':
    unittest.main()
