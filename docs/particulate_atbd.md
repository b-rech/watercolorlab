<p align="center">
  <img src="assets/watercolorlab-logo.svg"
       alt="Watercolor Lab"
       width="520">
</p>

# Algorithm Theoretical Basis Document

## Particulate absorption processor

This document was generated using AI and **reviewed by the author** (work in progress).

**Module:** `watercolorlab.particulate`
**Processor:** `ParticulateProcessor.compute_absorption`
**Version context:** WatercolorLab 1.0
**Purpose:** Document the mathematical operations implemented by the particulate absorption processor. This document describes the current code behavior; it is not a substitute for comparison with an external protocol.

**Implementation convention:** The input-processing stage converts `type_measurement='tr'` data to optical-depth units. For `type_measurement='od'`, the raw values are already treated as optical-depth values and are not passed through a $-\log_{10}(X)$ conversion.

## 1. Scope and processing concept

The processor retrieves particulate absorption from paired transmittance and reflectance measurements of total and depigmented samples, following Tassan & Ferrarri (1995). For each sample ID, the required measurements are:

- Total transmittance;
- Depigmented transmittance;
- Total reflectance;
- Depigmented reflectance.

Blank curves are selected either from the dataset or supplied explicitly. The processor then:

1. Normalizes instrument input to optical-depth values;
2. Aligns the four sample curves by sample ID;
3. Computes or loads blank curves;
4. Applies blank-boundary and pigmentation-reference corrections;
5. Normalizes curves by their corresponding blanks;
6. Optionally applies the empirical $\tau$ correction;
7. Computes particulate absorptance;
8. Converts absorptance to particulate optical density;
9. Applies the filter geometry normalization;
10. Calculates total, detritus, and phytoplankton-associated absorption.

All calculations are wavelength-dependent unless otherwise stated.

## 2. Required input structure

The input is a `Spectra` object, normally constructed from `watercolorlab.io.read_files`. Particulate processing requires these metadata fields:

| Field       | Meaning                                                              |
| ----------- | -------------------------------------------------------------------- |
| `id`        | Sample/station identifier used to pair measurements                  |
| `rmode`     | Measurement mode, with one transmittance and one reflectance pattern |
| `is_sample` | Identifies sample measurements                                       |
| `is_blank`  | Identifies blank measurements                                        |
| `is_total`  | Identifies total-pigment measurements                                |

`is_total` is created by `read_files` when `depig_pattern` is supplied. Measurements where the depigmentation pattern is present are treated as depigmented (`is_total == False`).

Wavelength columns are expected to be numeric nanometer labels. The processor supports a selected inclusive interval `wl_range` and requires `wl_offset` within that interval.

## 3. Input representation

### 3.1 Optical-depth input

For `type_measurement='od'`, each raw value $D_\mathrm{raw}$ is treated directly as optical depth:

$$
OD_\mathrm{raw}(\lambda) = OD_\mathrm{instrument}(\lambda).
$$

The processor does not convert this mode from decimal transmittance or reflectance. The raw value uses the same representation as the corresponding blank curves and the subsequent blank subtraction.

### 3.2 Decimal T/R input

For `type_measurement='tr'`, the input is assumed to already be expressed as decimal transmittance/reflectance or as its percentage representation. When `percentual=True`, the input values are converted from percentages:

$$
X_\mathrm{decimal}(\lambda)
  = \frac{X_\mathrm{percent}(\lambda)}{100}
$$

Percentage scaling is valid only for `type_measurement='tr'`.

The decimal T/R values are then converted to optical depth:

$$
OD_\mathrm{raw}(\lambda) = -\log_{10}[X_\mathrm{decimal}(\lambda)].
$$

Zero, negative, infinite, or otherwise invalid T/R values are therefore rejected through the subsequent finite-value and positive-ratio checks.

Normalized T/R values are not capped at one. Ratios above one are retained in the optical-depth and particulate-absorptance calculations, including when a sample measurement is above its blank. Non-positive and non-finite normalized values remain invalid.

## 4. Measurement classification and ID alignment

The processor resolves the transmittance pattern from `trans_pattern` and discovers the single other mode as the reflectance pattern. Mode matching is case-insensitive, while ambiguous mode definitions are rejected.

The four sample tables are formed using the masks:

$$
\begin{aligned}
OD_\mathrm{T,tot}^\mathrm{raw} &=
  \{\text{sample},\ \text{transmittance},\ \text{total}\}\\
OD_\mathrm{R,tot}^\mathrm{raw} &=
  \{\text{sample},\ \text{reflectance},\ \text{total}\}\\
OD_\mathrm{T,dep}^\mathrm{raw} &=
  \{\text{sample},\ \text{transmittance},\ \text{depigmented}\}\\
OD_\mathrm{R,dep}^\mathrm{raw} &=
  \{\text{sample},\ \text{reflectance},\ \text{depigmented}\}
\end{aligned}
$$

The original file keys are replaced by the parsed `id` values. Each of the four tables must contain exactly the same ordered set of IDs, with one curve per ID. This prevents row-order differences between files from incorrectly pairing measurements.

## 5. Blank curves

### 5.1 Dataset blanks

With `split_total_depig_blank=True`, four blank curves are calculated as arithmetic means over the corresponding blank class:

$$
\begin{aligned}
B_{T,\mathrm{tot}}(\lambda) &=
  \operatorname{mean}\left(T_\mathrm{blank,tot}(\lambda)\right)\\
B_{R,\mathrm{tot}}(\lambda) &=
  \operatorname{mean}\left(R_\mathrm{blank,tot}(\lambda)\right)\\
B_{T,\mathrm{dep}}(\lambda) &=
  \operatorname{mean}\left(T_\mathrm{blank,dep}(\lambda)\right)\\
B_{R,\mathrm{dep}}(\lambda) &=
  \operatorname{mean}\left(R_\mathrm{blank,dep}(\lambda)\right)
\end{aligned}
$$

With `split_total_depig_blank=False`, total and depigmented blank classes are
combined within each measurement mode:

$$
B_{T,\mathrm{dep}} = B_{T,\mathrm{tot}}, \qquad
B_{R,\mathrm{dep}} = B_{R,\mathrm{tot}}
$$

If one pigmentation-specific blank class is entirely missing, the available
class is reused for the missing class. Partially missing or non-finite blank
curves are rejected.

### 5.2 Custom blanks

`custom_blanks` supplies one transmittance row and one reflectance row.
Custom blanks must use the representation selected by `type_measurement`.

For `type_measurement="od"`, custom blanks are already assumed to be
optical-depth values. They are retained directly:

$$
B_X^{D}(\lambda) = D_{B,X}(\lambda).
$$

For `type_measurement="tr"`, custom T/R values are converted to the same
optical-density representation as sample measurements:

$$
B_X^{D}(\lambda)
  = -\log_{10}\left(\frac{X_B(\lambda)}{100}\right)
$$

for percentage input, or:

$$
B_X^{D}(\lambda) = -\log_{10}(X_B(\lambda))
$$

for decimal T/R input.

Custom blank wavelengths are normalized to integer nanometers and reordered to
the selected processing wavelengths.

Custom blanks require `split_total_depig_blank=False`. They replace the
four sample-dependent blank references with one transmittance blank and one
reflectance blank, reused for total and depigmented calculations.

## 6. Blank-boundary correction

`offset_by_blank` selects which total curves are corrected: `"transmittance"`,
`"reflectance"`, `"both"` (the default), or `None` for neither. For a mode
that is not selected, its corrected total curve is the raw total curve. The
reference-wavelength alignment of depigmented curves still applies.

After the input conversion, $T_\mathrm{tot}^\mathrm{raw}$ and
$R_\mathrm{tot}^\mathrm{raw}$ in this section denote optical-depth values,
while $B_{T,\mathrm{tot}}$ and
$B_{R,\mathrm{tot}}$ denote blank values in the same representation.

The implementation calculates a positive maximum excess over the corresponding
blank independently at every sample and wavelength grid:

$$
\Delta_{T,i}^{B}
  = \left(
      \max_{\lambda}
      \left[
        T_{i,\mathrm{tot}}^\mathrm{raw}(\lambda)
        - B_{T,\mathrm{tot}}(\lambda)
      \right]
    \right)_+
$$

where:

$$
(x)_+ = \max(x,0)
$$

The corrected total transmittance is:

$$
T_{i,\mathrm{tot}}^{c}(\lambda)
  = T_{i,\mathrm{tot}}^\mathrm{raw}(\lambda)
    - \Delta_{T,i}^{B}
$$

The same operation is applied independently to total reflectance:

$$
\Delta_{R,i}^{B}
  = \left(
      \max_{\lambda}
      \left[
        R_{i,\mathrm{tot}}^\mathrm{raw}(\lambda)
        - B_{R,\mathrm{tot}}(\lambda)
      \right]
    \right)_+
$$

$$
R_{i,\mathrm{tot}}^{c}(\lambda)
  = R_{i,\mathrm{tot}}^\mathrm{raw}(\lambda)
    - \Delta_{R,i}^{B}
$$

## 7. Depigmented-to-total reference correction

At the configured reference wavelength or wavelength range (`wl_offset`), the
depigmented curves are shifted so that they equal their corresponding corrected
total curves. When `wl_offset` is an integer, alignment uses that wavelength.
When it is a `(lower, upper)` pair, alignment uses the mean difference over the
inclusive wavelength range.

For transmittance:

$$
\Delta_{T,i}^{P}
  = T_{i,\mathrm{dep}}^\mathrm{raw}(\lambda_o)
    - T_{i,\mathrm{tot}}^{c}(\lambda_o)
$$

For a range, $\lambda_o$ denotes the mean over the inclusive interval:

$$
\Delta_{T,i}^{P}
  = \operatorname{mean}_{\lambda \in [\lambda_{\mathrm{lo}},
    \lambda_{\mathrm{hi}}]}
    \left(
      T_{i,\mathrm{dep}}^\mathrm{raw}(\lambda)
      - T_{i,\mathrm{tot}}^{c}(\lambda)
    \right).
$$

$$
T_{i,\mathrm{dep}}^{c}(\lambda)
  = T_{i,\mathrm{dep}}^\mathrm{raw}(\lambda)
    - \Delta_{T,i}^{P}
$$

For reflectance:

$$
\Delta_{R,i}^{P}
  = R_{i,\mathrm{dep}}^\mathrm{raw}(\lambda_o)
    - R_{i,\mathrm{tot}}^{c}(\lambda_o)
$$

$$
R_{i,\mathrm{dep}}^{c}(\lambda)
  = R_{i,\mathrm{dep}}^\mathrm{raw}(\lambda)
    - \Delta_{R,i}^{P}
$$

## 8. Blank normalization

Each corrected curve is divided by its corresponding blank:

$$
\begin{aligned}
T_{i,\mathrm{tot}}(\lambda)
  &= \frac{T_{i,\mathrm{tot}}^{c}(\lambda)}
          {B_{T,\mathrm{tot}}(\lambda)}\\
T_{i,\mathrm{dep}}(\lambda)
  &= \frac{T_{i,\mathrm{dep}}^{c}(\lambda)}
          {B_{T,\mathrm{dep}}(\lambda)}\\
R_{i,\mathrm{tot}}(\lambda)
  &= \frac{R_{i,\mathrm{tot}}^{c}(\lambda)}
          {B_{R,\mathrm{tot}}(\lambda)}\\
R_{i,\mathrm{dep}}(\lambda)
  &= \frac{R_{i,\mathrm{dep}}^{c}(\lambda)}
          {B_{R,\mathrm{dep}}(\lambda)}
\end{aligned}
$$

The implementation requires each normalized curve to be finite and positive:

$$
T(\lambda) > 0,\qquad
R(\lambda) > 0
$$

## 9. $\tau$ correction

When `use_tau=True`, transmittance optical depth is calculated as:

$$
\mathrm{OD}_{T}(\lambda)
  = \log_{10}\left(\frac{1}{T(\lambda)}\right)
$$

The adjusted optical depth is:

$$
\mathrm{OD}_{T}^{*}(\lambda)
  = \mathrm{OD}_{T}(\lambda)
    - \frac{1}{2}\mathrm{OD}_{T}(750)
$$

The empirical tau factor is:

$$
\tau(\lambda)
  = 1.15 - 0.17\,\mathrm{OD}_{T}^{*}(\lambda)
$$

The implementation replaces this expression with $\tau=1$ when:

$$
\mathrm{OD}_{T}^{*}(\lambda) \leq 0.02
\quad\text{or}\quad
\mathrm{OD}_{T}^{*}(\lambda) \geq 0.7
$$

The calculation is performed independently for total and depigmented
transmittance. When `use_tau=False`, $\tau=1$.

## 10. Particulate absorptance

For total material, the implemented particulate T/R relationship is:

$$
A_{p,\mathrm{tot}}(\lambda)
 =
\frac{
  1 - T_{\mathrm{tot}}(\lambda)
  + B_{R,\mathrm{tot}}(\lambda)
    \left[T_{\mathrm{tot}}(\lambda)-R_{\mathrm{tot}}(\lambda)\right]
}{
  1
  + B_{R,\mathrm{tot}}(\lambda)
    T_{\mathrm{tot}}(\lambda)\tau_{\mathrm{tot}}(\lambda)
}
$$

For depigmented material:

$$
A_{p,\mathrm{dep}}(\lambda)
 =
\frac{
  1 - T_{\mathrm{dep}}(\lambda)
  + B_{R,\mathrm{dep}}(\lambda)
    \left[T_{\mathrm{dep}}(\lambda)-R_{\mathrm{dep}}(\lambda)\right]
}{
  1
  + B_{R,\mathrm{dep}}(\lambda)
    T_{\mathrm{dep}}(\lambda)\tau_{\mathrm{dep}}(\lambda)
}
$$

Here $A_p$ denotes particulate absorptance, not optical depth. Finite negative
values are clipped to zero. This accommodates small
measurement discrepancies, including cases where a depigmented curve is
slightly above its blank. A warning is emitted when clipping occurs.
Non-finite values and values greater than or equal to one are rejected before
optical-density conversion.

## 11. Optical density

Particulate absorptance is converted to particulate optical density:

$$
\mathrm{OD}_{p}(\lambda)
  = \log_{10}\left(\frac{1}{1-A_p(\lambda)}\right)
$$

This requires $A_p(\lambda) < 1$.

## 12. Filter geometry normalization

The filter area-to-volume normalization factor is:

$$
F = \frac{\pi d^2}{4V}
$$

where:

- $d$ is the filter clearance diameter in metres;
- $V$ is the filtered volume in cubic metres.

The processor accepts either one $(V,d)$ pair for all samples or a table
indexed by sample ID with `volume` and `diameter` columns.

## 13. Final particulate absorption products

The empirical conversion from particulate optical density to absorption is:

$$
a_{p,\mathrm{tot}}(\lambda)
  = \ln(10)\,0.719\,
    \left[\mathrm{OD}_{p,\mathrm{tot}}(\lambda)\right]^{1.2287}
    F
$$

$$
a_{p,\mathrm{dep}}(\lambda)
  = \ln(10)\,0.719\,
    \left[\mathrm{OD}_{p,\mathrm{dep}}(\lambda)\right]^{1.2287}
    F
$$

The phytoplankton-associated component is calculated by subtraction:

$$
a_{p,\mathrm{phyto}}(\lambda)
  = a_{p,\mathrm{tot}}(\lambda)
    - a_{p,\mathrm{dep}}(\lambda)
$$

The resulting DataFrames are stored on the shared `Spectra` object as:

- `absorptance_total`;
- `absorptance_depig`;
- `part_abs_total`;
- `part_abs_depig`;
- `part_abs_phyto`.

Rows are indexed by sample ID and columns by wavelength.

## 14. Quality-control and failure conditions

The processor rejects:

- missing required metadata;
- non-boolean `is_sample`, `is_blank`, or `is_total` masks;
- missing `rmode` values;
- malformed, reversed, or empty wavelength ranges;
- non-finite raw sample measurements;
- missing or non-finite blank curves;
- incomplete or duplicated sample-ID pairings;
- invalid custom-blank mode labels, duplicate wavelengths, or
  non-finite custom-blank measurements;
- custom blanks combined with `split_total_depig_blank=True`;
- non-positive or non-finite normalized T/R values;
- non-finite particulate absorptance;
- particulate absorptance $\geq 1$;
- non-finite or non-positive volume and diameter values;
- duplicate geometry-table sample IDs;
- missing wavelength 750 when tau correction is enabled.

Finite negative particulate absorptance is not treated as a fatal error. It is
clipped to zero with a warning because small negative values can result from
measurement uncertainty around a blank-equivalent depigmented curve.

## 15. Implementation-to-equation map

| Processing stage                           | Main implementation location                         |
| ------------------------------------------ | ---------------------------------------------------- |
| Input conversion and wavelength selection  | `compute_absorption`, early processing               |
| Mode classification and ID alignment       | `compute_absorption`, measurement extraction         |
| Blank calculation                          | `compute_absorption`, blank selection                |
| Blank-boundary correction                  | `compute_absorption`, total-curve offsets            |
| Pigmentation reference correction          | `compute_absorption`, `wl_offset` corrections        |
| Blank normalization                        | `compute_absorption`, `Tt`, `Td`, `Rt`, `Rd`         |
| Tau correction                             | `compute_absorption`, `use_tau` branch               |
| Particulate absorptance                    | `compute_absorption`, T/R relationship               |
| Optical density and geometry normalization | `compute_absorption`, final conversion               |
| Final products                             | `part_abs_total`, `part_abs_depig`, `part_abs_phyto` |
