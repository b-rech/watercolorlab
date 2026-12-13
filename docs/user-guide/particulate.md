# Particulate processing

Particulate processing is available through
`Spectra.particulate.compute_absorption()`.

The workflow requires total and depigmented transmittance and reflectance
measurements, identified through the metadata returned by `read_files`.

```python
import watercolorlab as wcl

data = wcl.read_files(
    path="data/particulate",
    instrument="perkinelmer",
    format_string="{id}_{rmode}_{pigment}",
    sample_pattern="sample",
    blank_pattern="blank",
    depig_pattern="EXT",
)

spectra = wcl.Spectra(data)
spectra.particulate.compute_absorption(
    type_measurement="tr",
    trans_pattern="T",
    wl_range=(400, 750),
)
```

The blank-boundary offset defaults to both measurement modes. Set
`offset_by_blank` to `"transmittance"`, `"reflectance"`, or `None` to apply
it to one mode or neither. Depigmented curves are still aligned at `wl_offset`,
which can be a wavelength such as `800` or an inclusive range such as
`(750, 800)`. Range alignment uses the mean difference over the selected
wavelengths.

See the [particulate ATBD](../particulate_atbd.md) for the equations,
corrections, quality-control rules, and output products.
