# API reference

## Main classes and functions

- `watercolorlab.Spectra` — shared data container and processor composition.
- `watercolorlab.read_files` — reads instrument files and builds the metadata
  table consumed by `Spectra`.
- `watercolorlab.read_spc_files` — reads Shimadzu SPC files and combines their
  spectra into a wavelength table.
- `watercolorlab.read_asc_spectrum` — reads wavelength and absorbance data
  from one ASC file after its `#DATA` marker.
- `watercolorlab.read_asc_files` — reads ASC files and combines their spectra
  into a wavelength table.
- `Spectra.cdom.compute_absorption` — computes CDOM absorption coefficients.
- `Spectra.cdom.expfit` — fits the exponential CDOM model.
- `Spectra.particulate.compute_absorption` — computes particulate absorption
  products.

The repository also contains a legacy generated API page for
[`Spectra`](watercolorlab/spectra.html).
