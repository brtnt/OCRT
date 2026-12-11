# Aerosol optical depth at a reference wavelength

Give OCRT the aerosol optical depth (AOD) at one fixed wavelength. For every calculation wavelength the solver scales that value using the spectral extinction of the selected aerosol `.mie` file.

```text
AOD(lambda) = AOD(lambda_ref) * Ext(lambda) / Ext(lambda_ref)
```

The ratio uses `Nor_Ext_Co` from the spectral table. The ratio of the tabulated `Extinct_Co` values gives the same result.

## Command-line options

Use one of the following examples for a reference at 555 nm or 865 nm, respectively.

```bash
--aod-555 0.10
--aod-865 0.05
```

For another reference wavelength, specify it explicitly in nm.

```bash
--aod 0.10 --aod-ref-wavelength 550
```

The compatibility option `--aod` alone assumes a reference wavelength of 555 nm. The solver rejects the removed `--aod-band` option.

## Output fields

| Field | Meaning |
|---|---|
| `AOD_ref` | Input AOD at the reference wavelength |
| `AOD_ref_nm` | Reference wavelength in nm |
| `AOD_band` | AOD scaled to the calculation wavelength |
| `AOD_ext_ratio` | `Ext(lambda)/Ext(lambda_ref)` |

For the M80C aerosol model, using `--aod-555 0.1` at a calculation wavelength of 443 nm gives the following values.

```text
AOD_ref=0.1
AOD_ref_nm=555
AOD_ext_ratio=1.0428381863
AOD_band=0.1042838186
```

[Korean translation](OCRT_AOD_REFERENCE_WAVELENGTH_KO.md)
