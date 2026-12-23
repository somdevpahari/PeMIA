# Historical NPAT data validation

This example belongs to a separate test dataset. For the 15 systems used in the manuscript, follow the [study guide](study.md).

## Dataset contract recovered from the archive

The supplied `umbrella_0.0_pullx.xvg` is a GROMACS pull COM coordinate sampled
from 0 to 100,000 ps at 0.002 ps (2 fs), 50,000,001 rows, with coordinate in
column 2. The production interval is 60–100 ns, split into four historical
inclusive 10 ns blocks. The archived correlation length of 500,000 samples is
999.998 ps, so the migrated CLI setting is `--max-lag-ps 1000`.

The associated setup is NPAT at 303 K with fixed lateral area and a z barostat.
The pull direction is `(0,0,-1)` and GROMACS previous-step pull COM PBC handling
is enabled. The observed maximum coordinate step is approximately 0.000321 nm;
there is no evidence of a periodic image jump.

## Historical reference values

Using 1% PACF cutoff and Python-legacy conventions:

| Block (ns) | PACF D (cm²/s) | PACF endpoint (ps) | VACF D (cm²/s) | VACF status |
|---|---:|---:|---:|---|
| 60–70 | 2.998351274496757e-7 | 279.634 | 1.5230889935286344e-6 | valid |
| 70–80 | 2.1491587095288864e-7 | 374.936 | nan | roots not bracketed |
| 80–90 | 1.423996313700745e-7 | 787.758 | 1.5342947890371893e-6 | valid |
| 90–100 | 3.2885908369478333e-7 | 273.314 | nan | roots not bracketed |

PACF block mean is `2.4650242836685554e-7 cm²/s` with SEM
`4.2290757875372496e-8 cm²/s`. VACF has only two valid blocks; its finite mean
is `1.5286918912829118e-6 cm²/s`. A full-lag PACF mean of approximately
`3.9503e-7 cm²/s`, versus the 1% value above, demonstrates material cutoff/lag
sensitivity and is why both are exported.

Tail ratios include negative values (about -0.085 and -0.066 in later blocks),
so warnings must use absolute magnitude. The historical signed-only test missed
these cases.

## Current-suite regression

The received workspace copy of `acf_data.tar.gz` fails `gzip -t` and ends at
234,579,456 bytes. Its first member is recoverable through 81,889.780 ps, which
contains the first two complete validation blocks. Version 1.1.0 reproduced
both PACF values bit-for-bit and reproduced the first VACF value to floating
roundoff while retaining the expected second-block root-bracketing failure.
The remaining archived reference values are stored in
`tests/data/acf_npat_reference.json` for validation when an intact source copy
is available. Exact environment, archive hash, partial-run values, and the
corrected first-block fit are recorded in
`validation/acf_npat_partial_validation.json`.

Reproduction command:

```bash
a1 diffusion -l pullx_windows.txt -o legacy_check \
  -b 60 -e 100 --nblocks 4 --estimators both \
  --diffusion-mode python-legacy --max-lag-ps 1000 \
  --pacf-cutoff 0.01 --no-full-series --workers 1
```

Run `tools/validate_acf_reference.py --pullx PATH` for a direct machine-readable
comparison. This validation establishes software migration parity; it does not
by itself establish that PACF or VACF is the preferred physical estimator.
