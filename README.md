# aperture-scan-fit

Find the position and size of a beam from an aperture scan.

A circular aperture is moved in x (at y = 0) across the beam while the current
behind it is recorded. The script fits this scan with a round 2D Gaussian beam and
reports where the beam centre is, in x and y, and how wide the beam is.

## Model

- Aperture: circle of radius `R` (default 4 mm, i.e. 8 mm diameter), centred at
  (x, 0), where x is the scan position.
- Beam: symmetric 2D Gaussian, σx = σy = σ, centred at (xBeam, yBeam), total
  current I0.
- Measured current at scan position x:

  ```
  I(x) = I0 · P(beam inside aperture) + bkg,   d² = (x − xBeam)² + yBeam²
  ```

  P is computed exactly (fraction of a 2D Gaussian inside an offset circle =
  non-central χ² CDF with 2 degrees of freedom), so the fit is fast.

Fitted parameters: **xBeam**, **yBeam**, **σ**, **I0** (unless given) and a constant
background **bkg** (unless `--nobkg`).

xBeam is also reported relative to the beam axis given with `--axis`. The axis is
an input and is not fitted: an x scan alone cannot tell it apart from xBeam.

### What a single x scan can and cannot tell you

- **xBeam and σ** are well determined.
- **yBeam** only changes the x profile slightly. If I0 is free, a larger yBeam is
  almost fully compensated by a larger I0 and σ, and yBeam is only weakly
  constrained. **Give the total beam current with `--I0`** (measured without the
  aperture, e.g. on a Faraday cup). The transmitted fraction then fixes yBeam.
- The **sign of yBeam** cannot be determined from an x scan at y = 0; only |yBeam|
  is reported.
- yBeam is quoted as a range from a Δχ² scan (Δχ² = 1 → 1σ, Δχ² = 4 → 2σ). If the
  best fit is at yBeam = 0, the fit cannot give a normal ± error there, and the
  scan is the uncertainty.
- No measurement errors are read in. The per-point uncertainty is taken from the
  scatter of the residuals. If that scatter comes from beam-current drift (which
  affects neighbouring points together), the quoted uncertainties are optimistic.

## Requirements

Python 3 with `numpy`, `scipy` and `matplotlib`:

```bash
pip install -r requirements.txt
```

## Input file

Comma-separated text. Each data line has at least three values:

| field | content | unit |
|---|---|---|
| 1 | point index (ignored) | – |
| 2 | aperture position x | mm |
| 3 | measured current | A |

Header lines are skipped automatically: any line whose 2nd and 3rd values are not
numbers is ignored. The file extension does not matter. Example (first lines of
[`example/dec2026_2.dat`](example/dec2026_2.dat)):

```
,line1,line1
,x,y
0,26.044999999999987,-1.4465288000000003e-15
1,26.847499999999997,5.2975902e-15
```

## Usage

```bash
python3 aperture_scan_fit.py <datafile> [--R 4] [--axis 37.92] [--I0 <pA>] [--nobkg]
```

| option | meaning | default |
|---|---|---|
| `datafile` | scan file (see above) | required |
| `--R` | aperture radius in mm | 4 |
| `--axis` | beam-axis position in scan coordinates, mm | 37.92 |
| `--I0` | known total beam current in **pA**; fixes I0 | free |
| `--nobkg` | no constant background term | background fitted |

The fit takes about 15 s, mostly for the Δχ² scan in yBeam.

### Output

- Printed: fitted parameters with uncertainties, xBeam relative to the beam axis,
  beam FWHM, transmission with the aperture centred on the beam, a Δχ² table vs
  |yBeam| and the 1σ / 2σ ranges of |yBeam|.
- `<datafile stem>_fit.png`: data and fit, residuals, and Δχ² vs |yBeam| (log scale).

## Example

```bash
cd example
python3 ../aperture_scan_fit.py dec2026_2.dat
```

8 mm aperture, total beam current fitted (I0 free). Main results (full output in
[`example/dec2026_2_fit.txt`](example/dec2026_2_fit.txt)):

| quantity | result |
|---|---|
| xBeam − axis (axis 37.92 mm) | +1.14 ± 0.04 mm |
| \|yBeam\| | < 0.25 mm (1σ), < 0.45 mm (2σ) |
| σ | 1.00 ± 0.06 mm (FWHM 2.3 mm) |
| I0 | 24.1 ± 0.4 pA |

Here the beam is much smaller than the aperture, so the scan has a flat top. The
edges of the flat top are sensitive to yBeam, which is therefore constrained even
without a measured total current. If you have the total current, add `--I0 <pA>`.

![example fit](example/dec2026_2_fit.png)
