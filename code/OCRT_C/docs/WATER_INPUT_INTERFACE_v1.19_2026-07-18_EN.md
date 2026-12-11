# OCRT v1.19 water optical-property inputs

This is the July 18, 2026 interface specification. Consult the current manual for availability of species-specific scattering and other features in later releases.

## Choosing a model

For `--surface ocean`, select exactly one branch.

```text
--water-model ocrt
--water-model ccrr
--water-model iop
```

The parser exits with code 2 if the selection is omitted or repeated, or if options from different branch prefixes are mixed. The OCRT vector successive-orders-of-scattering solver performs radiative transfer for all three branches.

## OCRT constituent model

Supply the three constituent inputs explicitly.

```text
--ocrt-chl X
--ocrt-tsm X
--ocrt-adom440 X
```

The following settings are optional.

```text
--ocrt-adom-slope X
--ocrt-phyto-group pico|nano|micro
--ocrt-tsm-species red_clay|brown_earth|yellow_clay|calcareous_sand
--ocrt-detritus-a440 X
--ocrt-detritus-slope X
```

If all three required values are zero, the calculation uses the native pure-water path.

## CCRR constituent adapter

Supply the following inputs.

```text
--ccrr-chl X
--ccrr-tsm X
--ccrr-adom440 X
```

Optional settings are listed below.

```text
--ccrr-adom-slope X
--ccrr-phase-moments F
```

### Chlorophyll absorption

```text
a_p(lambda) = 0.06 * A_chl(lambda) * Chl^0.65
```

`A_chl(lambda)` is the Morel (1988) spectrum normalized to one at 440 nm. The five-column loader represents this relationship as follows.

```text
Aphi(lambda) = 0.06 * A_chl(lambda)
Ephi(lambda) = 0.65
```

The source file is `inputs/water_iop/aph_ccrr_morel1988_mm01.txt`. The historical `aph_bricaud_1998.txt` name identifies a fallback compatibility copy. Use the Morel source attribution for this spectrum.

### Suspended matter, dissolved absorption and pure water

The adapter retains the CCRR total suspended matter (TSM) relationship and the shared exponential aDOM model. The default aDOM slope is 0.014 nm⁻¹. Setting `--ccrr-chl 0 --ccrr-tsm 0 --ccrr-adom440 0` selects the same native pure-water path as the all-zero OCRT constituent inputs.

## Direct inherent optical properties

Supply the following coefficients. Select at most one direct source for the phase function.

```text
--iop-a A       # A >= 0
--iop-b B       # B > 0
--iop-bb BB     # 0 < BB < 0.5 B
```

## Shared water settings

```text
--water-temperature C
--water-salinity G
--wind-speed W
```

The standard interface selects the pure-water model. Low-level model and numerical options use the existing `OCRT_ADVANCED=1` or `OCRT_DEBUG=1` gates.

[Korean specification](WATER_INPUT_INTERFACE_v1.19_2026-07-18.md)
