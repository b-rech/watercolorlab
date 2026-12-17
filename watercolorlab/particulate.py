'''
Module: particulate.py
Purpose: Particulate absorption retrieval from transmittance-reflectance data.
Author: Bruno Rech
Institution: INPE
Created: 2026-03-12
Updated: 2026-12-12
Python: 3.11+

Dependencies: numpy, pandas, matplotlib, seaborn
Public API: ParticulateProcessor.compute_absorption
'''

# Required libraries
import numpy as np
import pandas as pd
from .plots import plot_part_absorption_raw


class ParticulateProcessor:
    '''Compute particulate absorption from transmittance/reflectance spectra.

    The processor is attached to a :class:`~watercolorlab.spectra.Spectra`
    instance and stores intermediate and final results on that shared object.
    '''

    def __init__(self, spectra):
        '''Create a processor associated with ``spectra``.

        Parameters
        ----------
        spectra : Spectra
            Container holding raw spectra and the metadata needed to classify
            transmission, reflection, total, depigmented, sample, and blank
            measurements.
        '''
        self.spectra = spectra

    def compute_absorption(
            self,
            vol_diameter,
            type_measurement='od',
            percentual=False,
            wl_offset=800,
            offset_by_blank='both',
            use_tau=False,
            trans_pattern='T',
            wl_range=None,
            plot_raw=False,
            split_total_depig_blank=False,
            custom_blanks=None
            ):
        '''Compute total and depigmented particulate absorption.

        The method converts the input to optical depth (absorbance) if necessary,
        separates the four required sample measurement classes, applies blank
        and reference-wavelength corrections, optionally applies the tau
        correction, and converts corrected optical depth to particulate
        absorption using the supplied filter dimensions. Normalized
        transmittance and reflectance values are not capped at one, allowing
        measurements above their blanks to pass through the calculations.
        The associated ``Spectra`` object must be built from ``read_files``
        data containing ``id`` and ``rmode`` metadata, sample/blank
        classification columns, and ``is_total``/``is_depig`` classification
        from ``depig_pattern``.

        Parameters
        ----------
        vol_diameter : tuple or pandas.DataFrame
            Either a ``(volume, diameter)`` pair shared by every sample or an
            indexed table with ``volume`` and ``diameter`` columns. Values are
            interpreted in cubic metres and metres, respectively, and must be
            finite and strictly positive. For an indexed table, numeric sample
            IDs are normalized to remove leading zeroes before matching.
        percentual : bool, optional
            If ``True``, divide input transmittance and reflectance values by
            100 before processing. It is invalid for optical depth input.
        type_measurement : {'od', 'tr'}, optional
            Representation of the raw spectral columns. ``'od'``
            converts values with ``10 ** -od``; ``'tr'`` treats them
            as transmittance/reflectance values already.
        wl_offset : int, list, tuple, optional
            Wavelength or inclusive ``(lower, upper)`` wavelength range used
            to align total and depigmented curves. A single wavelength must be
            present in the selected wavelength columns. Range bounds must be
            finite, ordered, and present in the selected wavelength columns;
            depigmented and total curves are aligned at the mean difference
            over that range.
        use_tau : bool, optional
            If ``True``, apply the tau correction to transmittance optical
            depth. Wavelength 750 nm is required in this mode.
        split_total_depig_blank : bool, optional
            If ``True``, calculate separate total and depigmented blanks. If
            ``False``, combine the two pigmentation classes within each
            measurement mode and reuse that blank for both paths.
        wl_range : tuple, list, or None, optional
            Inclusive wavelength interval to process. Both bounds must be
            present in the available wavelength columns, finite, and ordered
            from lower to higher wavelength.
        plot_raw : bool, optional
            If ``True``, display raw and offset-corrected diagnostic plots.
        custom_blanks : pandas.DataFrame or None, optional
            Optional replacement blanks in the same representation specified
            by ``type_measurement``. The index must contain exactly one row
            labelled by ``trans_pattern`` and one row labelled by a reflectance pattern,
            and the columns must be numeric integer wavelengths, including
            labels that can be converted to integers. Wavelengths must remain
            unique after normalization. This option requires
            ``split_total_depig_blank=False``.
        offset_by_blank : {'transmittance', 'reflectance', 'both', None}, optional
            Select which total curves receive the blank-boundary offset.
            ``None`` disables this offset. The default is ``'both'``.
            Depigmented curves are still aligned at ``wl_offset``.

        Returns
        -------
        Spectra
            The associated object, with ``absorptance_total``,
            ``absorptance_depig``, ``part_abs_total``, ``part_abs_depig``, and
            ``part_abs_phyto`` result attributes.

        Raises
        ------
        TypeError
            If ``custom_blanks`` or ``vol_diameter`` has an unsupported type.
        ValueError
            If wavelengths, measurement pairings, blanks, filter dimensions,
            or other required inputs are invalid.
        '''
        
        # Get the spectra object from the current instance
        spectra = self.spectra

        # A new computation invalidates results from any previous particulate
        # processing run, including when the new run fails validation.
        for attribute in ('absorptance_total',
                          'absorptance_depig',
                          'part_abs_total',
                          'part_abs_depig',
                          'part_abs_phyto'):
            setattr(spectra, attribute, None)

        # Validate the offset_by_blank parameter
        if (offset_by_blank is not None
                and (not isinstance(offset_by_blank, str)
                     or offset_by_blank not in
                     ('transmittance', 'reflectance', 'both'))):
            raise ValueError(
                'offset_by_blank must be "transmittance", "reflectance", '
                '"both", or None.'
            )

        # Ensure that the raw spectral measurements are finite
        if not np.isfinite(spectra.raw_spectra.to_numpy()).all():
            raise ValueError(
                'Raw spectral measurements contain NaN or infinite values.'
            )

        # Validate the type of the measurement representation
        if percentual and type_measurement == 'od':
            raise ValueError(
                'percentual=True is only valid when type_measurement="tr".'
            )


        # Normalize the input representation first. The correction equations
        # operate on optical depth values, regardless of how the instrument
        # exported the original data.
        if type_measurement == 'od':
            data = spectra.raw_spectra.copy()
        elif type_measurement == 'tr' and percentual:
            data = -np.log10(spectra.raw_spectra.copy() / 100)
        elif type_measurement == 'tr' and not percentual:
            data = -np.log10(spectra.raw_spectra.copy())
        else:
            raise ValueError('type_measurement must be either "od" or "tr"')

        # Restrict all subsequent calculations to the requested inclusive
        # wavelength interval while preserving the original column order.
        if wl_range is not None:
    
            # Ensure that the wavelength range is a sequence of exactly two elements
            if not isinstance(wl_range, (tuple, list, np.ndarray)) \
                    or len(wl_range) != 2:
                raise ValueError(
                    'wl_range must contain exactly two wavelength values.'
                )
            
            # Extract the lower and upper wavelength limits from the range
            wli, wlf = wl_range

            # Validate that the wavelength limits are finite numeric values
            if any(
                    not isinstance(wavelength, (int, float, np.number))
                    or not np.isfinite(wavelength)
                    for wavelength in (wli, wlf)):
                raise ValueError(
                    'wl_range values must be finite numeric wavelengths.'
                )

            # Validate that the lower wavelength limit is not greater than the upper
            if wli > wlf:
                raise ValueError('wl_range must satisfy wli <= wlf.')
            
            # Validate that the requested wavelength limits exist in the available data
            if wli not in spectra.wls or wlf not in spectra.wls:
                raise ValueError('wl_range values out of bounds.')
            
            # Select the wavelengths within the specified range from the data columns
            selected_wavelengths = [
                wavelength for wavelength in data.columns
                if wli <= wavelength <= wlf
            ]

            # Raise an error if no wavelengths were selected within the specified range
            if not selected_wavelengths:
                raise ValueError(
                    'wl_range does not contain any available wavelengths.'
                )

            # Subset the data to include only the selected wavelengths
            data = data.loc[:, selected_wavelengths]


        # Keep the selected wavelengths available for validation of offsets,
        # custom blanks, and later tau calculations.
        wls = data.columns

        # Convert metadata into boolean masks used to build the four sample
        # tables and the corresponding blank reference curves.
        required_metadata = {'id', 'rmode', 'is_blank', 'is_sample', 'is_total'}

        # Check for missing required metadata columns in the raw data
        missing_metadata = required_metadata.difference(
            spectra.raw_data.columns)
        if missing_metadata:
            raise ValueError(
                'Particulate processing requires metadata columns: '
                f'{sorted(required_metadata)}. Missing: '
                f'{sorted(missing_metadata)}.'
            )

        for column in ('is_blank', 'is_sample', 'is_total'):
            # Boolean masks are used as NumPy positional selectors. Requiring
            # an actual boolean dtype prevents integer strings or mixed values
            # from being silently interpreted as different row classes.
            values = spectra.raw_data[column]
            if not pd.api.types.is_bool_dtype(values.dtype):
                raise TypeError(
                    f'Metadata column "{column}" must contain boolean values.'
                )
            if values.isna().any():
                raise ValueError(
                    f'Metadata column "{column}" cannot contain missing values.'
                )

        if spectra.raw_data['rmode'].isna().any():
            raise ValueError('Metadata column "rmode" cannot contain missing values.')

        # Extract boolean masks from the metadata
        fblank = spectra.is_blank.to_numpy()
        fsample = spectra.is_sample.to_numpy()
        ftotal = spectra.is_total.to_numpy()
        
        # Validate that sample data contains only finite values
        sample_data = data.loc[fsample]
        if not np.isfinite(sample_data.to_numpy()).all():
            raise ValueError(
                'Sample measurements contain NaN or infinite values.'
            )

        # Identify the relevant rows (sample and blank) for further processing
        relevant_rows = fsample | fblank
        
        # Extract unique rmode values from the relevant rows
        rmode_values = pd.Index(spectra.rmode.loc[relevant_rows].dropna().unique())
        
        # Normalize the trans_pattern for case-insensitive comparison
        trans_label = str(trans_pattern).casefold()
        trans_modes = [
            mode for mode in rmode_values
            if str(mode).casefold() == trans_label
        ]

        # Ensure that exactly one transmittance mode is found
        if len(trans_modes) != 1:
            raise ValueError(
                f'trans_pattern {trans_pattern!r} must match exactly one '
                'mode in spectra.rmode, ignoring case.'
            )

        
        # Extract the transmittance mode
        trans_mode = trans_modes[0]
        reflectance_modes = [
            mode for mode in rmode_values
            if str(mode).casefold() != trans_label
        ]
        if len(reflectance_modes) != 1:
            raise ValueError(
                'The sample and blank rows must contain exactly one '
                'reflectance pattern besides trans_pattern '
                f'{trans_pattern!r}; found {reflectance_modes!r}.'
            )

        # Extract the reflectance mode
        reflect_pattern = reflectance_modes[0]

        # Create boolean masks for transmittance and reflectance rows
        ftrans = spectra.rmode.eq(trans_mode).to_numpy()
        frefl = spectra.rmode.eq(reflect_pattern).to_numpy()

        # Validate and normalize caller-supplied blanks before combining them
        # with dataset measurements. This keeps custom and automatic blank
        # paths in the same optical depth representation.
        custom_blank_data = None
        if custom_blanks is not None:
            if split_total_depig_blank:
                raise ValueError(
                    'split_total_depig_blank must be False when '
                    'custom_blanks is provided.')
            if not isinstance(custom_blanks, pd.DataFrame):
                raise TypeError('custom_blanks must be a pandas DataFrame.')
            if custom_blanks.empty:
                raise ValueError('custom_blanks must not be empty.')

            blank_modes = pd.Index(custom_blanks.index)
            normalized_modes = blank_modes.map(lambda mode: str(mode).casefold())
            reflect_label = str(reflect_pattern).casefold()
            if not normalized_modes.isin([trans_label, reflect_label]).all():
                raise ValueError(
                    'custom_blanks index must contain only transmittance and '
                    'reflectance pattern labels.')
            if ((normalized_modes == trans_label).sum() != 1
                    or (normalized_modes == reflect_label).sum() != 1):
                raise ValueError(
                    'custom_blanks must contain exactly one row for each '
                    'measurement mode.')

            custom_blank_data = custom_blanks.copy()
            # Convert custom blank columns to integer wavelengths and validate them
            try:
                numeric_wavelengths = np.asarray(
                    [float(wavelength) for wavelength in custom_blank_data.columns],
                    dtype=float)
                if not np.equal(numeric_wavelengths,
                                numeric_wavelengths.astype(int)).all():
                    raise ValueError
                custom_blank_data.columns = pd.Index(
                    numeric_wavelengths.astype(int), dtype='int64')
                if custom_blank_data.columns.has_duplicates:
                    raise ValueError
            except (TypeError, ValueError, OverflowError) as error:
                raise ValueError(
                    'custom_blanks columns must be unique integer '
                    'wavelengths.') from error

            # Check for missing wavelengths in the custom blank data
            missing_wavelengths = wls.difference(custom_blank_data.columns)
            if not missing_wavelengths.empty:
                raise ValueError(
                    'custom_blanks is missing wavelengths: '
                    f'{missing_wavelengths.tolist()}')
            custom_blank_data = custom_blank_data.loc[:, wls]
            custom_blank_data.index = pd.Index([
                trans_pattern if mode == trans_label else reflect_pattern
                for mode in normalized_modes
            ])
            custom_blank_data = custom_blank_data.apply(pd.to_numeric,
                                                        errors='coerce')
            # Numeric coercion must remove neither finite values nor infinite
            # values invisibly. Reject both NaN and infinity before blank
            # arithmetic can propagate invalid results into every wavelength.
            if (custom_blank_data.isna().any().any()
                    or not np.isfinite(custom_blank_data.to_numpy()).all()):
                raise ValueError(
                    'custom_blanks must contain only numeric measurements.')

            # Convert T/R custom blanks to the same optical-density
            # representation used by the automatically selected blanks.
            # Applying logarithms through DataFrame operations preserves row
            # and wavelength alignment even for percentual T/R input.
            print('Note that custom blanks must be provided' +
                  ' in the same type_measurement.')
            if type_measurement == 'tr' and percentual:
                custom_blank_data = custom_blank_data.div(100).apply(np.log10).mul(-1)
            elif type_measurement == 'tr' and not percentual:
                custom_blank_data = custom_blank_data.apply(np.log10).mul(-1)


        # Extract the four required measurement classes using the sample,
        # transmittance/reflectance, and total/depigmented masks. The original
        # DataFrame index identifies source observations here only; it is
        # replaced by the parsed sample ID below so row order cannot mix curves
        # from different samples.
        odt_filter_total_raw = data.loc[fsample & ftrans & ftotal].sort_index()
        odr_filter_total_raw = data.loc[fsample & frefl & ftotal].sort_index()
        odt_filter_depig_raw = data.loc[fsample & ftrans & ~ftotal].sort_index()
        odr_filter_depig_raw = data.loc[fsample & frefl & ~ftotal].sort_index()

        # Normalize every measurement table to the same sample-ID index before
        # any correction or plotting uses it. Sorting the source keys alone is
        # insufficient because a missing file or a different input order could
        # otherwise pair a curve with the correction and label of another
        # sample.
        raw_curves = {
            'transmittance_total': odt_filter_total_raw,
            'reflectance_total': odr_filter_total_raw,
            'transmittance_depigmented': odt_filter_depig_raw,
            'reflectance_depigmented': odr_filter_depig_raw,
        }
        aligned_curves = {}
        for curve_name, curves in raw_curves.items():
            # Resolve each retained row's observation index to the sample ID
            # stored in the shared Spectra metadata.
            sample_ids = spectra.id.reindex(curves.index)
            if sample_ids.isna().any():
                raise ValueError(
                    f'Could not determine sample IDs for {curve_name} curves.'
                )
            if sample_ids.duplicated().any():
                raise ValueError(
                    f'{curve_name.capitalize()} curves contain duplicate '
                    'measurements for a sample ID.'
                )

            # Replace the source index with the parsed ID and sort so all four
            # tables have a stable, directly comparable row order.
            aligned = curves.copy()
            aligned.index = pd.Index(sample_ids.to_numpy(), name='id')
            aligned_curves[curve_name] = aligned.sort_index()

        # Require exactly the same sample-ID set in all four classes. An extra
        # or missing measurement in either measurement mode makes the paired
        # particulate calculation incomplete and is rejected explicitly.
        expected_ids = None
        for curve_name, curves in aligned_curves.items():
            curve_ids = curves.index
            if expected_ids is None:
                expected_ids = curve_ids
                continue
            if not curve_ids.equals(expected_ids):
                raise ValueError(
                    'Each sample must have exactly one total and one '
                    'depigmented measurement for both transmittance and '
                    f'reflectance; {curve_name} IDs do not match.'
                )

        # Restore the descriptive variable names now that all four tables have
        # been validated and aligned by sample ID.
        (odt_filter_total_raw, odr_filter_total_raw,
         odt_filter_depig_raw, odr_filter_depig_raw) = (
            aligned_curves['transmittance_total'],
            aligned_curves['reflectance_total'],
            aligned_curves['transmittance_depigmented'],
            aligned_curves['reflectance_depigmented'],
        )

        # Calculate one reference curve for each measurement mode and
        # pigmentation class, either from custom blanks or from the dataset.
        if custom_blank_data is not None:
            odt_blank_total = custom_blank_data.loc[trans_pattern]
            odr_blank_total = custom_blank_data.loc[reflect_pattern]
            odt_blank_depig = odt_blank_total.copy()
            odr_blank_depig = odr_blank_total.copy()
            print('Using custom blanks for transmittance and reflectance.')
        elif split_total_depig_blank:
            odt_blank_total = data.loc[fblank & ftrans & ftotal].mean()
            odr_blank_total = data.loc[fblank & frefl & ftotal].mean()
            odt_blank_depig = data.loc[fblank & ftrans & ~ftotal].mean()
            odr_blank_depig = data.loc[fblank & frefl & ~ftotal].mean()
            print('Using separate total and depigmented blanks from the dataset.')
        else:
            odt_blank_total = data.loc[fblank & ftrans].mean()
            odr_blank_total = data.loc[fblank & frefl].mean()
            odt_blank_depig = odt_blank_total.copy()
            odr_blank_depig = odr_blank_total.copy()
            print('Using combined total and depigmented blanks from the dataset.')

        # If only one pigmentation class has a valid blank, reuse it for the
        # other class and make that fallback explicit to the caller.
        if odt_blank_total.isna().all() and not odt_blank_depig.isna().all():
            odt_blank_total = odt_blank_depig.copy()
            print('Warning: Transmittance blank total is missing; '
                  'using depigmented blank instead.')
        elif odt_blank_depig.isna().all() and not odt_blank_total.isna().all():
            odt_blank_depig = odt_blank_total.copy()
            print('Warning: Transmittance blank depigmented is missing; '
                  'using total blank instead.')

        if odr_blank_total.isna().all() and not odr_blank_depig.isna().all():
            odr_blank_total = odr_blank_depig.copy()
            print('Warning: Reflectance blank total is missing; '
                  'using depigmented blank instead.')
        elif odr_blank_depig.isna().all() and not odr_blank_total.isna().all():
            odr_blank_depig = odr_blank_total.copy()
            print('Warning: Reflectance blank depigmented is missing; '
                  'using total blank instead.')

        # An empty row selection still produces a non-empty Series after
        # pandas calculates its mean; every value in that Series is NaN.
        # Reject references containing any non-finite value before arithmetic can
        # propagate missing values into the particulate calculation.
        blank_curves = {
            'transmittance_total': odt_blank_total,
            'transmittance_depigmented': odt_blank_depig,
            'reflectance_total': odr_blank_total,
            'reflectance_depigmented': odr_blank_depig,
        }
        invalid_blanks = [
            name for name, curve in blank_curves.items()
            if curve.empty or not np.isfinite(curve.to_numpy()).all()
        ]
        if invalid_blanks:
            raise ValueError(
                'Missing or invalid blank measurements for: '
                f'{", ".join(invalid_blanks)}.'
            )

        # Resolve wl_offset to either one wavelength or an inclusive spectral
        # range. In range mode, each sample is aligned at the mean difference
        # between its total and depigmented curves across the selected columns.
        if isinstance(wl_offset, (int, np.integer)) and not isinstance(
                wl_offset, (bool, np.bool_)):
            if wl_offset not in wls:
                raise ValueError('wl_offset out of bounds.')
            offset_columns = pd.Index([wl_offset])
        elif isinstance(wl_offset, (list, tuple)) and len(wl_offset) == 2:
            lower, upper = wl_offset # type: ignore
            if any(
                    not isinstance(wavelength, (int, float, np.number))
                    or isinstance(wavelength, (bool, np.bool_))
                    or not np.isfinite(wavelength)
                    for wavelength in (lower, upper)):
                raise ValueError(
                    'wl_offset range values must be finite numeric '
                    'wavelengths.')
            if lower > upper:
                raise ValueError(
                    'wl_offset range must satisfy lower <= upper.')
            if lower not in wls or upper not in wls:
                raise ValueError('wl_offset out of bounds.')
            offset_columns = wls[(wls >= lower) & (wls <= upper)]
            if offset_columns.empty:
                raise ValueError(
                    'wl_offset range does not contain any available '
                    'wavelengths.')
        else:
            raise ValueError(
                'wl_offset must be an integer wavelength or a two-element '
                'list/tuple containing lower and upper wavelength bounds.')

        # Shift each total transmittance curve downward when it exceeds its
        # blank. A single per-sample offset is chosen from the largest excess.
        if offset_by_blank in ('transmittance', 'both'):
            trans_blank_offset = (odt_filter_total_raw
                                  .sub(odt_blank_total, axis=1)
                                  .min(axis=1)
                                  .clip(upper=0))
            odt_filter_total = odt_filter_total_raw.sub(trans_blank_offset, axis=0)
        else:
            odt_filter_total = odt_filter_total_raw

        # Apply the same blank-boundary correction independently to total
        # reflectance curves.
        if offset_by_blank in ('reflectance', 'both'):
            # Apply the same documented maximum-positive-excess rule
            # independently to reflectance, so the two measurement modes use
            # identical boundary correction semantics.
            refl_blank_offset = (odr_filter_total_raw
                                 .sub(odr_blank_total, axis=1)
                                 .min(axis=1)
                                 .clip(upper=0))
            odr_filter_total = odr_filter_total_raw.sub(refl_blank_offset, axis=0)
        else:
            odr_filter_total = odr_filter_total_raw


        # Shift each depigmented curve so it equals its total counterpart at
        # the reference wavelength or mean of the reference range, preserving
        # the depigmented curve's spectral shape.
        trans_offset = (
            odt_filter_depig_raw.loc[:, offset_columns].mean(axis=1)
            - odt_filter_total.loc[:, offset_columns].mean(axis=1)
        )
        odt_filter_depig = odt_filter_depig_raw.sub(trans_offset, axis=0)

        refl_offset = (
            odr_filter_depig_raw.loc[:, offset_columns].mean(axis=1)
            - odr_filter_total.loc[:, offset_columns].mean(axis=1)
        )
        odr_filter_depig = odr_filter_depig_raw.sub(refl_offset, axis=0)

        # Diagnostic plotting receives already ID-aligned tables so displayed
        # curves cannot be labeled with another sample's metadata.
        if plot_raw:
            plot_ids = pd.Series(
                odt_filter_total_raw.index,
                index=odt_filter_total_raw.index,
                name='id')
            plot_part_absorption_raw(
                odt_filter_total_raw, odt_filter_depig_raw,
                odr_filter_total_raw, odr_filter_depig_raw,
                odt_filter_total, odt_filter_depig, odr_filter_total, odr_filter_depig,
                odt_blank_total, odt_blank_depig, odr_blank_total, odr_blank_depig,
                plot_ids, trans_mode, reflect_pattern)


        # Normalize every corrected sample curve by its matching blank curve.
        # All four tables have identical sample-ID indexes at this point.
        # (Tsample/Tblank = 10^(ODblank - ODsample), rsub means reverse subtraction)
        Tt = np.power(10, odt_filter_total.rsub(odt_blank_total, axis=1))
        Td = np.power(10, odt_filter_depig.rsub(odt_blank_depig, axis=1))
        Rt = np.power(10, odr_filter_total.rsub(odr_blank_total, axis=1))
        Rd = np.power(10, odr_filter_depig.rsub(odr_blank_depig, axis=1))

        # Keep the normalized T/R ratios as calculated, including values
        # above one. Measurement values above their blanks are not clipped;
        # only non-finite or non-positive ratios are invalid.
        normalized_curves = {
            'total_transmittance': Tt,
            'depigmented_transmittance': Td,
            'total_reflectance': Rt,
            'depigmented_reflectance': Rd,
        }

        for curve_name, curve in normalized_curves.items():
            if not np.isfinite(curve.to_numpy()).all():
                raise ValueError(
                    f'Non-finite values were calculated for {curve_name}.'
                )
            if (curve <= 0).any().any():
                raise ValueError(
                    f'{curve_name.capitalize()} values must be greater than '
                    'zero.'
                )

        # The tau correction is based on transmittance optical depth, not on
        # reflectance. Calculate it separately for total and depigmented
        # samples because their normalized transmittance curves can differ.
        if use_tau:
            # The empirical correction uses 750 nm as its reference, so do not
            # apply it if that wavelength was excluded by wl_range.
            if 750 not in data.columns:
                raise ValueError('Wavelength 750 is required when use_tau=True')

            # Convert normalized transmittance to optical depth, then remove
            # half of the 750 nm optical depth at every wavelength. axis=0
            # broadcasts each sample's reference value across its spectrum.
            odt_total = np.log10(1 / Tt)
            odt_depig = np.log10(1 / Td)
            odts_total = odt_total.sub(.5 * odt_total[750], axis=0)
            odts_depig = odt_depig.sub(.5 * odt_depig[750], axis=0)

            # Apply the empirical linear tau fit only within its calibrated
            # optical-depth interval. Outside that interval, retain the
            # unadjusted value tau=1 for that sample/wavelength.
            tau_total = 1.15 - 0.17 * odts_total
            tau_total[(odts_total <= .02) | (odts_total >= .7)] = 1
            tau_depig = 1.15 - 0.17 * odts_depig
            tau_depig[(odts_depig <= .02) | (odts_depig >= .7)] = 1
        else:
            # With tau correction disabled, use the identity factor in the
            # particulate T/R equations below.
            tau_total = tau_depig = 1

        # Blank spectra are stored as optical depths; convert them back to
        # reflectance fractions for the particulate T/R equations.
        Rblank_total = np.power(10, -odr_blank_total)
        Rblank_depig = np.power(10, -odr_blank_depig)

        # Estimate particulate absorptance from each normalized T/R pair.
        # Use the matching blank reflectance and tau factor for each class;
        # pandas aligns wavelength columns and sample-ID rows in these
        # element-wise operations.
        absorptance_total = ((1 - Tt + Rblank_total * (Tt - Rt)) /
                            (1 + Rblank_total * Tt * tau_total))

        absorptance_depig = ((1 - Td + Rblank_depig * (Td - Rd)) /
                            (1 + Rblank_depig * Td * tau_depig))
        
        
        # Optical-density conversion below requires finite absorptance values.
        # Fail before clipping so invalid arithmetic is not hidden as a
        # plausible-looking zero.
        if (not np.isfinite(absorptance_total.to_numpy()).all()
                or not np.isfinite(absorptance_depig.to_numpy()).all()):
            raise ValueError(
                'Non-finite particulate absorptance was calculated from the '
                'provided measurements.'
            )

        # Small negative estimates can arise from measurement noise around a
        # blank-equivalent curve. Warn once per affected class, then set those
        # estimates to zero; positive estimates are left unchanged.
        negative_total = (absorptance_total < 0).any().any()
        negative_depig = (absorptance_depig < 0).any().any()
        if negative_total or negative_depig:
            clipped_curves = []
            if negative_total:
                clipped_curves.append('total')
            if negative_depig:
                clipped_curves.append('depigmented')
            print(
                'Warning: negative particulate absorptance values were '
                f'clipped to zero for {", ".join(clipped_curves)} curves.'
            )
        absorptance_total = absorptance_total.clip(lower=0)
        absorptance_depig = absorptance_depig.clip(lower=0)

        # A value of one makes log10(1 / (1 - absorptance)) undefined; reject
        # it rather than storing infinite optical density.
        if ((absorptance_total >= 1).any().any()
                or (absorptance_depig >= 1).any().any()):
            raise ValueError(
                'Calculated particulate absorptance must be less than one '
                'before optical-density conversion.'
            )

        # Store the validated absorptance values back into the spectra object.
        spectra.absorptance_total = absorptance_total
        spectra.absorptance_depig = absorptance_depig

        # Convert absorptance to particulate optical density. This is the
        # quantity used by the empirical absorption relationship below.
        od_total = np.log10(1 / (1 - absorptance_total))
        od_depig = np.log10(1 / (1 - absorptance_depig))

        # Compute the filter-area / filtered-volume factor pi*d^2/(4*V).
        # A tuple applies one shared geometry to every sample; a DataFrame
        # allows geometry to vary by sample and must therefore be ID-indexed.
        if isinstance(vol_diameter, tuple) and len(vol_diameter) == 2:
            volume, diameter = vol_diameter
            # Coerce both values together so non-numeric inputs are rejected
            # with a clear validation error before the geometry calculation.
            try:
                dimension_values = np.asarray(
                    [volume, diameter], dtype=float)
            except (TypeError, ValueError, OverflowError):
                raise ValueError(
                    'volume and diameter must be finite numeric values.')
            if not np.isfinite(dimension_values).all():
                raise ValueError(
                    'volume and diameter must be finite numeric values.')
            volume = float(dimension_values[0])
            diameter = float(dimension_values[1])
            if volume <= 0 or diameter <= 0:
                raise ValueError(
                    'volume and diameter must be greater than zero.')
            normalization = np.pi * diameter ** 2 / (4 * volume)
        elif isinstance(vol_diameter, pd.DataFrame):
            # A per-sample geometry table must provide both dimensions and a
            # unique sample-ID index, so each spectrum has exactly one match.
            required = {'volume', 'diameter'}
            if not required.issubset(vol_diameter.columns):
                raise ValueError(
                    'vol_diameter must contain volume and diameter columns.')
            if vol_diameter.index.has_duplicates:
                raise ValueError(
                    'vol_diameter must have unique sample IDs in its index.')
            if vol_diameter.index.isna().any():
                raise ValueError(
                    'vol_diameter sample IDs cannot be missing.')

            def normalize_sample_id(sample_id):
                """Canonicalize numeric IDs while preserving text IDs."""
                if isinstance(sample_id, (int, np.integer)) and not isinstance(
                        sample_id, (bool, np.bool_)):
                    return str(int(sample_id))
                if isinstance(sample_id, (float, np.floating)) and np.isfinite(
                        sample_id) and float(sample_id).is_integer():
                    return str(int(sample_id))

                sample_id = str(sample_id)
                if (sample_id.isdecimal()
                        or (sample_id[:1] in ('+', '-')
                            and sample_id[1:].isdecimal())):
                    return str(int(sample_id))
                return sample_id

            # Filename IDs can be zero-padded strings (for example, '090')
            # while metadata stores the same ID as integer 90. Normalize both
            # indexes, rejecting collisions rather than pairing ambiguous rows.
            sample_ids = pd.Index(
                [normalize_sample_id(sample_id) for sample_id in od_total.index],
                name=od_total.index.name,
            )
            geometry_ids = pd.Index(
                [normalize_sample_id(sample_id)
                 for sample_id in vol_diameter.index],
                name=vol_diameter.index.name,
            )
            if sample_ids.has_duplicates:
                raise ValueError(
                    'Sample IDs must remain unique after numeric '
                    'normalization for geometry matching.')
            if geometry_ids.has_duplicates:
                raise ValueError(
                    'vol_diameter sample IDs must remain unique after numeric '
                    'normalization.')

            # Align geometry to the calculated spectra by normalized ID rather
            # than row position; this exposes samples lacking dimensions.
            dimensions = vol_diameter.copy()
            dimensions.index = geometry_ids
            dimensions = dimensions.reindex(sample_ids)
            if dimensions[['volume', 'diameter']].isna().any().any():
                raise ValueError(
                    'vol_diameter must have volume and diameter values for '
                    'every sample id.')
            try:
                volume_values = np.asarray(
                    dimensions['volume'], dtype=float)
                diameter_values = np.asarray(
                    dimensions['diameter'], dtype=float)
            except (TypeError, ValueError, OverflowError):
                raise ValueError(
                    'volume and diameter must be finite numeric values.')
            if (not np.isfinite(volume_values).all()
                    or not np.isfinite(diameter_values).all()):
                raise ValueError(
                    'volume and diameter must be finite numeric values.')
            if (volume_values <= 0).any() or (diameter_values <= 0).any():
                raise ValueError(
                    'volume and diameter must be greater than zero.')
            normalization = pd.Series(
                (np.pi * diameter_values ** 2) / (4 * volume_values),
                index=od_total.index,
            )
        else:
            raise TypeError(
                'vol_diameter must be a (volume, diameter) tuple or a '
                'DataFrame with volume and diameter columns.')

        # Convert optical density to particulate absorption with the empirical
        # power law, then scale by the geometry factor along the sample axis.
        spectra.part_abs_total = np.log(10) * .719 * (od_total ** 1.2287)
        spectra.part_abs_depig = np.log(10) * .719 * (od_depig ** 1.2287)
        spectra.part_abs_total = spectra.part_abs_total.mul(normalization, axis=0)
        spectra.part_abs_depig = spectra.part_abs_depig.mul(normalization, axis=0)

        # The phytoplankton-associated component is the total particulate
        # absorption not present after depigmentation.
        spectra.part_abs_phyto = spectra.part_abs_total - spectra.part_abs_depig
        return spectra
