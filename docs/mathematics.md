# Matching Open-Meteo: the mathematics

*A journal of what this repo computes to reproduce the Open-Meteo API's point forecasts, value for value, from
public model data. Written 2026-12-27, at the end of the Phase 0 trial.*

Every formula here is the one the trial scripts in `trial/` run, and every one was checked against the API.
Open-Meteo's processing code (AGPL-3.0) was read as the reference for *what* each step does. The code in this
repo, and this description, are our own. Each section names the trial function that implements it.

## Contents

0. [Background: the meteorology in brief](#0-background-the-meteorology-in-brief)
1. [What "exact" means](#1-what-exact-means)
2. [Numerics: Float32, rounding and storage](#2-numerics-float32-rounding-and-storage)
3. [The request: point, elevation and time](#3-the-request-point-elevation-and-time)
4. [Grids and projections](#4-grids-and-projections)
5. [Choosing the grid cell](#5-choosing-the-grid-cell)
6. [The elevation correction of 2 m temperature](#6-the-elevation-correction-of-2-m-temperature)
7. [Ensembles: from GRIB messages to a stored run](#7-ensembles-from-grib-messages-to-a-stored-run)
8. [Merging runs into one time series](#8-merging-runs-into-one-time-series)
9. [From stored steps to hourly values](#9-from-stored-steps-to-hourly-values)
10. [Shortwave radiation: the solar interpolation](#10-shortwave-radiation-the-solar-interpolation)
11. [Combining domains into one model](#11-combining-domains-into-one-model)
12. [Derived variables](#12-derived-variables)
13. [Units and the JSON digits](#13-units-and-the-json-digits)
14. [What went wrong on the way](#14-what-went-wrong-on-the-way)
15. [Results](#15-results)
16. [References](#16-references)

---

## 0. Background: the meteorology in brief

This document assumes a reader comfortable with calculus, floating point and coordinate geometry, but not
necessarily with weather models. This section covers the meteorology the rest of the document relies on.
Nothing in it is needed to reproduce the numbers. It explains why the numbers look the way they do.
Every acronym is spelled out in Section 0.8.

### 0.1 What a forecast model is

A numerical weather prediction (NWP) model treats the atmosphere as a fluid on a rotating sphere. It solves
the equations of motion, mass, energy and water vapour (the "primitive equations") forward in time on a
three-dimensional grid. Processes smaller than a grid cell, such as cloud droplets forming, turbulence,
radiation and the ground exchanging heat, can't be resolved, so they're estimated per cell by
*parameterizations*: sub-models tuned against observations.

Each forecast starts from a best estimate of the atmosphere's current state, the *analysis*. *Data
assimilation* builds it from millions of observations (satellites, weather balloons, aircraft, surface
stations), using the previous forecast as the first guess. The model then steps forward from there. A few
terms the rest of the document uses:

| Term | Meaning |
|---|---|
| Run, cycle | One forecast, named by the time of its analysis: the "12z run" starts from 12:00 UTC. Global models run 4 times a day (00z, 06z, 12z, 18z). |
| Z, UTC | Meteorology works in UTC, written Z ("Zulu"). Local time only appears in the API's reply (Section 3). |
| Lead time, step | Hours from the run's start to a forecast time. "Step 144" is 6 days out. |
| Output interval | How often the model writes its fields: often hourly early on, then every 3 or 6 h further out. This is why Section 9 interpolates to hourly. |
| Domain | The area and grid a model covers: global, or a limited area such as the continental US. |
| Resolution | The spacing of the grid: about 28 km for a 0.25° global grid at mid-latitudes, 2.5 km for NBM and HRDPS. |

A finer grid sees mountains, valleys and storms in more detail but costs more to compute, so the
finest-grid models cover smaller areas and forecast fewer days.

### 0.2 The models Ski Atlas uses

| Model | From | What it is |
|---|---|---|
| ECMWF IFS (Integrated Forecasting System) | European Centre for Medium-Range Weather Forecasts (ECMWF) | Global model, widely regarded as the most skilful medium-range model. Its open data is on a 0.25° grid. |
| GFS (Global Forecast System) | NOAA, the US National Oceanic and Atmospheric Administration | Global model. Open-Meteo combines a 0.13° and a 0.25° version (Section 11). |
| GEM (Global Environmental Multiscale model) | Environment and Climate Change Canada | One model at three domains, each its own system: GDPS (Global Deterministic Prediction System, 15 km), RDPS (Regional Deterministic Prediction System, North America, 10 km) and HRDPS (High Resolution Deterministic Prediction System, 2.5 km). Section 11 covers how they're combined. |
| NBM (National Blend of Models) | NOAA's National Weather Service (NWS) | Not a physics model: a statistical blend of many models' output, corrected against observations, issued every hour on a 2.5 km grid over the continental US. |
| ECMWF ensemble (ENS), GEFS (Global Ensemble Forecast System) | ECMWF, NOAA | Ensembles: many runs of a model at once (Section 0.3). |

### 0.3 Why ensembles

The atmosphere is chaotic: tiny errors in the analysis grow until, about two weeks out, a single forecast
says little more than climate does. An *ensemble* runs the same model many times from slightly perturbed
analyses (and often perturbed physics). Each run is a *member*. Where the members agree, the forecast is
confident; where they spread apart, it isn't. The *control* member is the unperturbed run. The ECMWF
ensemble has 50 perturbed members plus a control, and GEFS has 30 plus a control. To save compute, ensembles
run on coarser grids than their deterministic siblings, which is one reason the ensembles' cell can sit far
from a mountain point (Section 6's Alta example).

### 0.4 Model terrain isn't real terrain

Each grid cell has one surface elevation: the average of the real ground inside it, smoothed so the model
stays numerically stable. In the mountains this matters a great deal. A 0.25° cell spans a whole range, so a
summit and the valley next to it get the same elevation, often hundreds of metres from either. A 2.5 km
cell is much closer but still not exact.

Two consequences shape this document. First, the cell nearest a ski area may not be the best cell to use,
so the API looks around for one whose elevation is closer (Section 5). Second, temperature falls with
height, so the cell's temperature is moved to the point's real elevation. The API uses $6.5$ K per km
(Section 6), the average lapse rate of the International Standard Atmosphere. The real rate varies: it's
smaller in moist air and can reverse in a valley inversion on a clear, still night. The fixed value is the
API's choice, and we match it.

### 0.5 The variables

| Variable | Meaning |
|---|---|
| 2 m temperature | Air temperature 2 m above the model's ground, the height of a standard thermometer screen. |
| 10 m wind, gusts | Wind 10 m above the ground, the standard anemometer height, as eastward and northward components $(u, v)$. Speed and direction are derived from them (Section 12). A gust is the strongest short burst over the output interval. |
| 700 hPa temperature and wind | Values on the surface where air pressure is 700 hPa, roughly 3,000 m (10,000 ft) above sea level. That's near ridgetop height in the Rockies, and free of the model's ground, so it isn't corrected for elevation. |
| Freezing level | The height above sea level where the temperature crosses 0 °C, the line between rain and snow, roughly. |
| Relative humidity | Water vapour present as a percentage of what the air could hold at its temperature. |
| Cloud cover | The share of the sky covered, 0–100 %. |
| Precipitation | Liquid-water depth (mm, written in inches by Ski Atlas). Snow is counted as its melted water. How deep that falls as snow depends on the snow-to-liquid ratio, which is outside this document. |
| Shortwave radiation | Sunlight reaching the ground, in W/m², averaged over the output interval. |
| Apparent temperature | "Feels like": temperature adjusted for humidity, wind and strong sunshine (Section 12.3). |

### 0.6 Instantaneous, accumulated and averaged

Model output comes in three kinds, and each kind needs its own handling between output times:

- **Instantaneous** values (temperature, wind, humidity, cloud cover) are snapshots at the output time.
  Between snapshots they change smoothly, so a smooth curve through neighbouring values fills the hours in
  between (Section 9.2).
- **Accumulated** values (precipitation) are totals over a period. Agencies often publish precipitation as
  the total *since the run started*, so the amount in one interval is the difference between consecutive
  totals: *de-accumulation* (Section 7.3). An interval's total is then shared among its hours
  (Section 9.1). Interpolating a curve through totals would invent rain where there was none.
- **Averaged** values (shortwave radiation) are means over an interval. Sunlight follows the sun, so it's
  zero at night and peaks at midday, and a smooth curve through 3-hour means would put sunlight before dawn.
  Section 10 interpolates the ratio to clear-sky sunlight instead, which varies slowly.

### 0.7 Where the data lives

The agencies publish their output as **GRIB2** files, the World Meteorological Organization's binary format
for gridded data: a sequence of *messages*, each one variable at one level and time over the whole grid.
Open-Meteo converts these into its own compressed format (`.om`), one series per variable over time, stored
as scaled integers (Section 2). For most models, those `.om` files are public in Open-Meteo's bucket, and we
read them. For the ensembles they aren't, so we read the agencies' GRIB2 files and redo Open-Meteo's
conversion (Section 7).

The API then does the last steps for each request: picks a cell, interpolates to hourly, corrects
temperature for elevation, derives wind speed, direction and apparent temperature, converts units and
rounds. Those steps are what this document reproduces.

### 0.8 Acronyms and abbreviations

| Term | Stands for |
|---|---|
| AGPL | GNU Affero General Public License, the licence of Open-Meteo's code |
| API | Application programming interface: here, Open-Meteo's forecast web service |
| APCP | Accumulated precipitation (GEFS's GRIB2 name for it) |
| AT | Apparent temperature |
| AU | Astronomical unit, the mean Earth–Sun distance |
| CONUS | The contiguous United States (the lower 48 states) |
| ECMWF | European Centre for Medium-Range Weather Forecasts |
| ENS | ECMWF's ensemble forecast |
| GDPS, RDPS, HRDPS | Canada's Global, Regional and High Resolution Deterministic Prediction Systems |
| GEFS | Global Ensemble Forecast System (NOAA) |
| GEM | Global Environmental Multiscale model (Canada) |
| GFS | Global Forecast System (NOAA) |
| GMT | Greenwich Mean Time; the API labels fixed offsets this way, e.g. GMT−7 |
| GRIB, GRIB2 | GRIdded Binary, edition 2: the WMO format for model output |
| hPa | Hectopascal, 100 Pa; sea-level pressure is about 1013 hPa |
| HRES | ECMWF's high-resolution (deterministic) forecast, the ensemble's member 0 here |
| HSURF | Surface height: the model's ground elevation per cell |
| IEEE-754 | The standard for binary floating-point arithmetic |
| IFS | Integrated Forecasting System (ECMWF) |
| K | Kelvin; a temperature *difference* of 1 K equals 1 °C |
| LCC | Lambert conformal conic, the map projection of NBM's grid |
| NBM | National Blend of Models (NWS) |
| NE, SW | North-east and south-west corners of a grid |
| NOAA | National Oceanic and Atmospheric Administration (US) |
| NREL | National Renewable Energy Laboratory (US) |
| NWP | Numerical weather prediction |
| NWS | National Weather Service (US), part of NOAA |
| RH | Relative humidity |
| SPA | Solar Position Algorithm (NREL's) |
| TOA | Top of atmosphere: sunlight before the air absorbs or scatters any |
| `tp`, `2t`, `TMP` | GRIB2 short names for total precipitation, 2 m temperature and temperature |
| USGS | United States Geological Survey |
| UTC, Z | Coordinated Universal Time, written Z ("Zulu") in run names such as 12z |
| WMO | World Meteorological Organization |

## 1. What "exact" means

Every number the API returns is picked out by five things, which this document writes as indices:

| Index | What it is | Example |
|---|---|---|
| $r$ | The **model run**: which forecast, named by its start time (Section 0.1). A newer run gives different numbers for the same hour. | The NBM run of 2026-12-28 02:00 UTC |
| $p$ | The **point**: a place Ski Atlas asks about, given as latitude, longitude and elevation (Section 3). | Steamboat's resort point |
| $t$ | The **hour**: the forecast time a value is for, one per hour across the reply (the past day and 16 days ahead). | 2026-12-29 15:00 UTC |
| $v$ | The **variable**: what is measured, in the units Ski Atlas asks for (Section 0.5). | 2 m temperature in °F |
| $m$ | The **ensemble member** (Section 0.3). A deterministic model has just one, so $m$ can be ignored for it. | GEFS member 12 |

So $y_{r,p,t,v,m}$ is a single number: say, the 2 m temperature at Steamboat at 15:00 UTC on 29 December in
the NBM run of 02:00 UTC that day. Let $y^{\mathrm{API}}$ be the number the API writes in its JSON reply and
$y^{\mathrm{ours}}$ the number we write. The requirement is

```math
y^{\text{ours}}_{r,p,t,v,m} = y^{\text{API}}_{r,p,t,v,m} \quad \text{for every } (r,p,t,v,m),
```

compared as written: the same digits, and `null` exactly where the API has `null`. Being close isn't enough,
because Ski Atlas's calibrations were fitted on the API's numbers. A value that differs in its last digit
can tip a rounding step further down the forecast.

Matching to the digit means more than the same formulas. It needs the same arithmetic: IEEE-754 single
precision (Float32) where the API uses it, the same order of operations, and the same rounding at the same
points in the pipeline. Most of this document is formulas. Section 2 and the notes along the way cover the
arithmetic.

## 2. Numerics: Float32, rounding and storage

**Float32.** Write $\mathrm{fl}(x)$ for $x$ rounded to the nearest Float32. Open-Meteo works in Float32
throughout, so we do too. A product such as $a \cdot b + c$ is
$\mathrm{fl}(\mathrm{fl}(a b) + c)$ unless the compiler fuses it (Section 12.2). Transcendental
functions ($\exp$, $\sin$, $\cos$, $\arccos$, $\arctan$) are computed in Float64 and rounded to Float32. That
matched the API on every value tested.

**$\pi$.** Swift's `Float.pi` is $\pi$ rounded *toward zero* to Float32 (bit pattern `0x40490FDA`):

```math
\pi_{32} = 3.14159250259\ldots \;<\; \pi = 3.14159265358\ldots
```

Degrees become radians as $\mathrm{fl}(x \cdot \pi_{32} / 180)$, in that order. The solar code
(Section 10) uses $\pi_{32}$. The NumPy-based scripts use $\mathrm{fl}(\pi)$, which matched where they
use it.

**Rounding.** C's `roundf` and Swift's `rounded()` round halves away from zero:

```math
\mathrm{roundf}(x) = \mathrm{sgn}(x)\,\left\lfloor \lvert x \rvert + \tfrac{1}{2} \right\rfloor .
```

(Python's `round` rounds halves to even, so it is never used for these steps.)

**Storage quantization.** Open-Meteo stores every series in `.om` files as integers with a scale factor $s$.
Storing and reading back a value $v$ gives

```math
Q_s(v) = \frac{\mathrm{roundf}(s\,v)}{s}, \qquad Q_s(\text{NaN}) = \text{NaN}.
```

The scale factors that matter here are $s = 10$ for precipitation (steps of 0.1 mm) and $s = 20$ for
temperature (steps of 0.05 °C). For data read from Open-Meteo's own bucket, the file states its scale factor
and we use it. For ensembles built from raw GRIB, we apply $Q_s$ ourselves wherever Open-Meteo would store
the values (Section 7.4).

## 3. The request: point, elevation and time

**Elevation.** Ski Atlas asks for each point with its elevation in metres, rounded from feet:

```math
z = \mathrm{round}(0.3048 \cdot z_{\text{ft}}).
```

Every elevation-dependent step below uses this $z$, not a terrain model.

**Time.** We work in UTC (epoch seconds) internally. The API writes its hourly times in the requested time
zone, but with **one fixed offset for the whole reply**: `utc_offset_seconds`, the zone's offset when the
request is made. It does not follow daylight-saving changes within the reply. A December request for
America/Denver writes June hours at GMT−7, not GMT−6. With $o$ that offset, the reply's local time string
for UTC time $t$ is

```math
t_{\text{local}} = t + o \quad \text{(the same } o \text{ for every hour in the reply)}.
```

The trial's solar comparison was off until it used this rule (Section 14), and Ski Atlas's reader has to use
it too.

## 4. Grids and projections

Each model domain is a grid of $n_x \times n_y$ cells. A grid needs two maps: from a point
$(\varphi, \lambda)$ (latitude, longitude in degrees) to the nearest cell $(x, y)$, and from a cell back to
its centre's coordinates. The cell choice in Section 5 uses both.

### 4.1 Regular latitude–longitude grids

With first cell $(\varphi_0, \lambda_0)$ and spacing $(\Delta\varphi, \Delta\lambda)$:

```math
x = \mathrm{roundf}\!\left(\frac{\lambda - \lambda_0}{\Delta\lambda}\right), \qquad
y = \mathrm{roundf}\!\left(\frac{\varphi - \varphi_0}{\Delta\varphi}\right), \qquad
(\varphi_{x,y},\ \lambda_{x,y}) = (\varphi_0 + y\,\Delta\varphi,\ \lambda_0 + x\,\Delta\lambda).
```

On a global grid, an index one past either edge wraps to the edge: $x \in \lbrace -1 \rbrace \to 0$,
$x \in \lbrace n_x, n_x+1 \rbrace \to n_x - 1$, $y = -1 \to 0$, $y = n_y \to n_y - 1$. Otherwise a point off
the grid has no cell, and that domain has no data for it.

| Domain | $n_x \times n_y$ | $\varphi_0$ | $\lambda_0$ | $\Delta\varphi$, $\Delta\lambda$ |
|---|---|---|---|---|
| ECMWF IFS 0.25° (and its ensemble), GFS 0.25°, GEFS 0.25° | 1440 × 721 | −90 | −180 | 180/720, 360/1440 |
| GFS 0.13° (`ncep_gfs013`) | 3072 × 1536 | $-0.11714935 \cdot 1535/2$ | −180 | 0.11714935, 360/3072 |
| GEM GDPS 15 km | 2400 × 1201 | −90 | −180 | 0.15, 0.15 |

### 4.2 Lambert conformal conic (NBM CONUS)

NBM's grid is a Lambert conformal conic projection on a sphere of radius $R$, with central meridian
$\lambda_c$, reference latitude $\varphi_c$ and standard parallels $\varphi_1, \varphi_2$ (all in radians
here). With $q = \pi/4$:

```math
n = \begin{cases}
\sin\varphi_1 & \varphi_1 = \varphi_2 \\[4pt]
\dfrac{\ln(\cos\varphi_1 / \cos\varphi_2)}{\ln\!\big(\tan(q + \varphi_2/2) / \tan(q + \varphi_1/2)\big)} & \text{otherwise}
\end{cases}
\qquad
F = \frac{\cos\varphi_1\,\tan^{n}(q + \varphi_1/2)}{n}, \qquad
\rho_0 = \frac{F}{\tan^{n}(q + \varphi_c/2)} .
```

**Forward** (point to projected metres):

```math
\rho = \frac{F}{\tan^{n}(q + \varphi/2)}, \qquad \theta = n(\lambda - \lambda_c), \qquad
X = R\,\rho\,\sin\theta, \qquad Y = R\,(\rho_0 - \rho\cos\theta).
```

**Inverse** (for $n > 0$), with $\xi = X/R$, $\eta = Y/R$:

```math
\theta = \mathrm{atan2}(\xi,\ \rho_0 - \eta), \qquad
\rho = \sqrt{\xi^2 + (\rho_0 - \eta)^2}, \qquad
\varphi = 2\arctan\!\left( (F/\rho)^{1/n} \right) - \frac{\pi}{2}, \qquad
\lambda = \lambda_c + \frac{\theta}{n}.
```

NBM uses $\lambda_c = 265° - 360° = -95°$, $\varphi_c = 0$, $\varphi_1 = \varphi_2 = 25°$ and
$R = 6371200$ m. The grid is $2345 \times 1597$ cells of $\Delta = 2539.7$ m, and its first cell is at
$19.229°$ N, $233.723° - 360°$ E. With $(X_0, Y_0)$ the forward projection of that first cell:

```math
x = \mathrm{roundf}\!\left(\frac{X - X_0}{\Delta}\right), \qquad
y = \mathrm{roundf}\!\left(\frac{Y - Y_0}{\Delta}\right).
```

`trial/nbm_parity.py` (`Lcc`, `Grid`).

### 4.3 Rotated latitude–longitude (GEM HRDPS and RDPS)

GEM's regional grids are regular grids in a coordinate system whose pole has been moved. With the rotated
pole at latitude $\varphi_p$ and longitude $\lambda_p$, let $\vartheta = 90° + \varphi_p$ and
$\phi = \lambda_p$, both in radians. A point becomes a unit vector, is rotated, and is read back as rotated
coordinates:

```math
\begin{pmatrix} x_1 \\ y_1 \\ z_1 \end{pmatrix} =
\begin{pmatrix} \cos\lambda\cos\varphi \\ \sin\lambda\cos\varphi \\ \sin\varphi \end{pmatrix}, \qquad
\begin{pmatrix} x_2 \\ y_2 \\ z_2 \end{pmatrix} =
\begin{pmatrix}
 \cos\vartheta\cos\phi & \cos\vartheta\sin\phi & \sin\vartheta \\
 -\sin\phi & \cos\phi & 0 \\
 -\sin\vartheta\cos\phi & -\sin\vartheta\sin\phi & \cos\vartheta
\end{pmatrix}
\begin{pmatrix} x_1 \\ y_1 \\ z_1 \end{pmatrix},
```

```math
\lambda' = -\mathrm{atan2}(y_2,\ x_2), \qquad \varphi' = -\arcsin(z_2) \qquad \text{(converted to degrees)}.
```

The inverse, from rotated $(\lambda', \varphi')$ in radians:

```math
\varphi = -\arcsin\!\big(\cos\vartheta\sin\varphi' - \cos\lambda'\sin\vartheta\cos\varphi'\big), \qquad
\lambda = -\Big(\mathrm{atan2}\!\big(\sin\lambda',\ \tan\varphi'\sin\vartheta + \cos\lambda'\cos\vartheta\big) - \phi\Big),
```

with $\lambda$ brought into $[-180°, 180°)$.

- **HRDPS continental:** $2540 \times 1290$ cells. The pole is at $(-36.0885°, 245.305°)$. The grid is
  defined by its corner cells, SW $(39.626034°, -133.62952°)$ and NE $(47.876457°, -40.708557°)$ (true
  coordinates). With $P_{SW}, P_{NE}$ their projections, $\Delta x = (P_{NE,x} - P_{SW,x})/(n_x - 1)$, and
  likewise $\Delta y$.
- **RDPS 10 km:** $1140 \times 1045$ cells of $0.090298°$. The pole is at
  $(31.7583°,\ 267.597° + 180° - 360° = 87.597°)$, and the first cell is at rotated
  $(\lambda', \varphi') = (306.141° - 360°, -48.806°)$.

`trial/det_parity.py` (`RotatedLatLon`, `ProjectionGrid`).

## 5. Choosing the grid cell

The API doesn't always use the nearest cell. In mountains the nearest cell can sit hundreds of metres above
or below the point. The API searches the $3 \times 3$ block around the nearest cell for the one whose model
elevation best matches the requested $z$, charging for distance. Let $(x_c, y_c)$ be the nearest cell and
$h_{x,y}$ the model surface elevation (the domain's `static/HSURF.om`).

**Step 1.** If $\lvert h_{x_c,y_c} - z \rvert \le 100$ m, use the nearest cell.

**Step 2.** Otherwise start with $d^{\ast} = \lvert h_{x_c,y_c} - z \rvert$ (the nearest cell, with no distance
charge) and, for each cell $k$ in the block whose $h_k$ is a number and $h_k > -999$ (sea cells are
skipped), compute

```math
\ell_k = 111 \sqrt{(\varphi_k - \varphi)^2 + (\lambda_k - \lambda)^2} \ \ \text{km}, \qquad
d_k = \underbrace{\lvert h_k - z \rvert}_{0 \text{ if } h_k \ge 9999} + 30\,\ell_k .
```

Take cell $k$ if $d_k < d^{\ast}$ and $\ell_k < 50$ km, and then set $d^{\ast} = d_k$.

**Step 3.** If no cell was taken, or $d^{\ast} > 1500$, use the nearest cell.

Each kilometre away costs 30 m of elevation mismatch. The distance is a flat-earth approximation in degrees,
with no $\cos\varphi$ factor on longitude, and we keep it that way because the API does. The nearest cell
always passes through the loop but can never win there, since its $d_k$ adds a distance charge to the
starting $d^{\ast}$. The cell's elevation $h_{\text{cell}}$ is kept for Section 6.

Each domain chooses its own cell. Within one model, GFS 0.13° and 0.25° can pick different cells, and so can
the GEM grids. `cell()` in each trial script.

## 6. The elevation correction of 2 m temperature

The cell's temperature is for the cell's elevation. The API moves it to the requested elevation with a fixed
lapse rate $\gamma = 0.0065$ K/m:

```math
T_{2\text{m}}(z) = T_{2\text{m,cell}} + \gamma\,\big(h_{\text{cell}} - z\big).
```

The correction is applied **after** the temporal interpolation of Section 9, to the hourly value, and only
to 2 m temperature. The 700 hPa temperature is on a pressure level and isn't corrected. Apparent temperature
(Section 12.3) is computed from the corrected value.

At Alta, the ensembles' 0.25° cell is 827 m below the point, so every ensemble temperature there is lowered
by $0.0065 \times 827 = 5.38$ K. That's large, and it's exactly what the API does.

## 7. Ensembles: from GRIB messages to a stored run

For the regular models, Open-Meteo's bucket already holds the stored series, and we read them. The ensemble
members aren't in the bucket, so we rebuild what Open-Meteo stores from the agencies' raw GRIB2 files:

| | ECMWF IFS ensemble (`ecmwf_ifs025`) | NOAA GEFS (`gfs025` = `ncep_gefs025`) |
|---|---|---|
| Bucket | `s3://ecmwf-forecasts` (eu-central-1) | `s3://noaa-gefs-pds` (us-east-1) |
| Members | 0 = the HRES run (`oper-fc`), 1–50 from `enfo-ef` | 0 = control `gec00`, 1–30 `gep01`–`gep30` |
| Steps, 00/12z runs | every 3 h to 144 h, then every 6 h to 360 h | every 3 h to 240 h |
| Steps, 06/18z runs | every 3 h to 144 h | every 3 h to 240 h |
| Messages used | `tp`, `2t` | `APCP:surface`, `TMP:2 m above ground` |

Only the needed messages are fetched, by byte range from each file's index (`.index` JSON lines for ECMWF,
`.idx` for NOAA).

### 7.1 Decoding and orientation

eccodes decodes a message to Float64 values on a $721 \times 1440$ array, rows from 90° N southward. Each
value is cast to Float32. Open-Meteo's grid (Section 4.1) runs from −90° and −180°, so with $G$ the decoded
array:

```math
\text{ECMWF (first column at } 180°\text{)}:\quad v_{x,y} = \mathrm{fl}\big(G_{720 - y,\ x}\big), \qquad
\text{GEFS (first column at } 0°\text{)}:\quad v_{x,y} = \mathrm{fl}\big(G_{720 - y,\ (x + 720) \bmod 1440}\big).
```

### 7.2 Temperature

```math
T = \mathrm{fl}(v_{2t} - 273.15) \ \ \text{°C}.
```

### 7.3 Precipitation: de-accumulation

**ECMWF:** `tp` is accumulated from the start of the run, in metres. With native steps
$s_0 = 0 < s_1 < s_2 < \dots$, the amount over $(s_{j-1}, s_j]$ in mm is

```math
p_{s_j} = \begin{cases}
1000 \cdot \mathrm{tp}_{s_j} & s_{j-1} = 0 \\
1000 \cdot \big(\mathrm{tp}_{s_j} - \mathrm{tp}_{s_{j-1}}\big) & \text{otherwise,}
\end{cases}
```

and step 0 is dropped. In the 6-hourly part, $p_{s_j}$ is a 6-hour amount.

**GEFS:** `APCP` is in kg/m² (already mm), in buckets that restart every 6 hours: the steps cover 0–3,
0–6, 6–9, 6–12 h, and so on. A step that ends a 6-hour bucket contains the step before it:

```math
p_s = \begin{cases}
\mathrm{APCP}_s - \mathrm{APCP}_{s-3} & s \equiv 0 \pmod 6 \\
\mathrm{APCP}_s & s \equiv 3 \pmod 6 .
\end{cases}
```

No factor of 1000 here. The GRIB `stepRange` of every message is checked against this pattern.

### 7.4 Storing, filling and storing again

ECMWF's 6-hourly tail has to become 3-hourly, because Open-Meteo stores the ensemble every 3 hours. The order
of operations matters (Section 14):

```math
\text{stored run} = Q_s\Big(\mathrm{fill}\big(Q_s(\text{native steps})\big)\Big).
```

The native values are stored (quantized), the missing 3-hourly slots are filled when the run is merged, and
the result is stored (quantized) again. GEFS is 3-hourly throughout, so it only needs $Q_s$.

**Filling precipitation (backwards sum).** A slot with no value takes an equal share of the next valid
value. If the previous valid slot is $j_p$ and the next is $j_n$, every slot $j_p < j \le j_n$ gets

```math
p_j = \frac{p_{j_n}}{j_n - j_p}.
```

In the 6-hourly tail, $j_n - j_p = 2$, so each 3-hour slot gets half of the 6-hour amount.

**Filling temperature (Hermite).** For a gap that ends at valid slot $j_C$, followed by valid slot $j_D$, let
$w = j_D - j_C$ (here 2 slots, 6 hours). The neighbours are $j_B = j_C - w$ and $j_A = j_B - w$, and each gap
slot $j$ gets the cubic of Section 9.2 at $f = (j - j_B)/(j_C - j_B)$. In the 6-hourly tail the gap slot is
exactly halfway, and the cubic at $f = \tfrac12$ reduces, in exact arithmetic, to

```math
T_{\text{mid}} = \frac{-T_A + 9\,T_B + 9\,T_C - T_D}{16},
```

with $T_A, \dots, T_D$ six hours apart. (The code evaluates the general polynomial in Float32. This closed
form is for reading, not for reproducing the last digit.)

`run_series()` in `trial/ecmwf_ens_parity.py` and `trial/gefs_ens_parity.py`.

### 7.5 NBM from NOAA's GRIB2 (trial)

NBM's stored series can also be rebuilt from `s3://noaa-nbm-grib2-pds` (`ingest/nbm_raw.py`), identical to the
bucket on every value. With $r$ the run's hour (UTC) and $v = h + (r \bmod 6)$ the valid hour of forecast hour
$h$, a step is **regular** when $h \le 48$, or $v \equiv 0 \pmod 3$ for $v \le 192$, or $v \equiv 0 \pmod 6$
beyond. Regular steps give TMP and RH at 2 m, WIND, WDIR and GUST at 10 m and TCDC; precipitation is the
1-hour APCP for $h \le 48$ and on the runs with $r \equiv 1 \pmod 6$, otherwise the 6-hour APCP where
$v \equiv 0 \pmod 6$; DSWRF comes hourly to 36 h, then where $(h + r) \equiv 0 \pmod 3$ up to $192 - (r \bmod 6)$.
Only the deterministic message is taken (an `.idx` line ending at `fcst:`).

NBM scans alternate rows in opposite directions (`alternativeRowScanning = 1`) and eccodes returns the values as
coded, so on odd rows column $x$ is at $N_x - 1 - x$.

Each variable is stored as in 7.4, $Q_s(\mathrm{fill}(Q_s(\cdot)))$, with $s$ = 20 (temperature, $T - 273.15$),
10 (wind speed, gusts, precipitation) and 1 (humidity, direction, cloud cover, shortwave). The fills: Hermite
(7.4), **clamped to the variable's bounds on the filled hours only** (humidity and cloud cover to $[0, 100]$,
wind speed and gusts to $[0, \infty)$); linear in degrees the short way round for the direction; backwards sum
for precipitation; shortwave as in 10.5.

### 7.6 NBM cell elevations of our own

Choosing NBM's cell (5) needs $h_{x,y}$ and which cells are water. NOAA's NBM files carry no terrain, but URMA,
NOAA's 2.5 km analysis (`s3://noaa-urma-pds`), is on the same grid, and every analysis starts with
`HGT:surface` (whole metres). Significant wave height (`HTSGW:surface`) is defined only over water, so its
missing cells are land:

$$h_{x,y} = \begin{cases} -999 & \text{if HTSGW}_{x,y} \text{ is defined (water)} \\ \mathrm{HGT}_{x,y} & \text{otherwise} \end{cases}$$

URMA scans every row the same way (no row flipping, unlike 7.5). Against Open-Meteo's `HSURF.om` (2026-12-31,
analyses 00Z and 08Z, which are identical): the heights match at 2,324,789 of 2,324,807 cells that are land in
both; the 18 others are at the Great Salt Lake's edge (17 of them 1 m apart, one 39 m). The masks differ only
where URMA has no waves: Open-Meteo also marks the Great Salt Lake, Hudson Bay, the Pacific coast of Mexico and
some coastal cells as water. Mountain lakes (Tahoe, Yellowstone, Flathead, Chelan, Dillon) are land in both. All
85 Ski Atlas points get the same cell and elevation either way (`ingest/nbm_elevation.py`).

### 7.7 NBM's past hours from our own runs

Section 8's merge for NBM, whose runs come every hour and start at 1 h: with the runs NOAA has,
$r_1 > r_2 > \dots$ (newest first), the merged value at hour $t$ is $s_{r_i}(t - r_i)$ for the first $r_i$
whose stored series $s$ has a value there. So the newest run $L$ gives $t \in [L + 1, L + 264]$, and a past
hour $t \le L$ comes from the newest run before it, at lead $t - r_i$ (1 h unless runs are missing). An older
run is only needed until the next run takes over, plus one tail: on a run with $L \bmod 6 \ge 2$ the last
6-hour precipitation ends an hour before the cycle's extended run's ($L - (L \bmod 6) + 1$) hourly amounts do,
so that run's precipitation is kept whole.

A run built only to lead $n \le 36$ has exactly the values of a whole build up to $n$: every step to 36 h is
native and hourly (DSWRF included), the fills only fill gaps, and the shortwave conversion runs forward in
time. Checked by `tests/check_nbm_partial.py` (leads 1, 2, 6 and 36). A past hour costs 8 messages.

Against the bucket (2026-12-31, 48 h before now to $L + 264$, 85 points, 55 runs): temperature and gusts identical
at every hour. The 16 hour-and-variable pairs that differ are each one hour after a run Open-Meteo wrote only
some variables of (30T01, 30T07, 30T08, 30T14, 31T02, 31T14). There the bucket keeps the previous run at lead 2,
which matches ours exactly. Our merge takes every run NOAA published, so it is an hour fresher there.

## 8. Merging runs into one time series

Open-Meteo keeps one time series per variable and member, and writes each new run over it. A newer run
overwrites only where it has a value, so where it has none (NaN), older runs show through. For a 3-hourly time
$\tau$ and runs $r_1 > r_2 > \dots$ (newest first), the value at $\tau$ comes from

```math
\mathrm{owner}(\tau) = \text{the first } r_i \text{ with } \ell_{\min} \le \tau - r_i \le \ell_{\max}(r_i)
\ \text{ and } \ (\tau - r_i) \equiv 0 \pmod{3\,\text{h}},
```

where $\ell_{\min} = 0$ for temperature and $3$ h for precipitation (step 0 is dropped), and
$\ell_{\max}(r)$ is the run's last step: 360 h (ECMWF 00/12z), 144 h (ECMWF 06/18z) or 240 h (GEFS).

The consequence for ECMWF: after a 06z or 18z run, hours 144 to 360 still come from the latest 00z or 12z
run. An ingest of a short run has to carry that run's tail forward. The API's past day comes from the
oldest runs in the merge.

## 9. From stored steps to hourly values

Stored series are hourly (NBM, GFS, HRDPS, RDPS, GDPS surface) or 3-hourly (ECMWF, both ensembles, the GDPS
upper levels). Hourly series are read as stored. Coarser ones are interpolated to each hour $t$ with a rule
that depends on the variable. Write $\Delta$ for the stored step, $t_i$ for the stored times and $u_i$ for
the stored values.

### 9.1 Precipitation: backwards sum

A stored precipitation value is the amount over $(t_i - \Delta, t_i]$. The hour ending at $t$ gets an equal
share of the step containing it:

```math
P(t) = u_{i(t)} \cdot \mathrm{fl}\!\left(\frac{3600}{\Delta}\right), \qquad
t_{i(t)} = \Delta \left\lfloor \frac{t - 3600}{\Delta} \right\rfloor + \Delta .
```

For $\Delta = 3$ h, the three hours ending at $t_i - 2\text{h}$, $t_i - 1\text{h}$ and $t_i$ each get
$u_i / 3$. The result isn't rounded again.

### 9.2 Hermite (Catmull–Rom)

For $t_i \le t < t_{i+1}$, let $f = (t - t_i)/\Delta$ and take four neighbours

```math
B = u_i, \qquad C = u_{i+1}, \qquad
A = \begin{cases} u_{i-1} & \text{if it exists and is a number} \\ B & \text{otherwise} \end{cases}, \qquad
D = \begin{cases} C & i + 2 \text{ past the end} \\ B & u_{i+2} \text{ is NaN} \\ u_{i+2} & \text{otherwise.} \end{cases}
```

Note the asymmetry: a missing $D$ is replaced by $C$ at the end of the series, but by $B$ when it's NaN inside
it. The API does this, so we do too. The cubic is

```math
h(f) = a f^3 + b f^2 + c f + B, \qquad
\begin{aligned}
a &= -\tfrac{A}{2} + \tfrac{3B}{2} - \tfrac{3C}{2} + \tfrac{D}{2}, \\
b &= A - \tfrac{5B}{2} + 2C - \tfrac{D}{2}, \\
c &= -\tfrac{A}{2} + \tfrac{C}{2},
\end{aligned}
```

which is the Catmull–Rom spline: it passes through $B$ at $f=0$ and $C$ at $f=1$, with slopes
$(C - A)/2$ and $(D - B)/2$ there. For 3-hourly data, the two hours between steps are, in exact arithmetic,

```math
h\!\left(\tfrac13\right) = \frac{-2A + 21B + 9C - D}{27}, \qquad
h\!\left(\tfrac23\right) = \frac{-A + 9B + 21C - 2D}{27}.
```

The rules around it, all of which mattered for an exact match:

- $f = 0$ returns $B$ and $f = 1$ returns $C$ exactly, without evaluating the cubic.
- If $f \ne 0$ and $C$ is NaN, the hour is NaN (`null`).
- The result is rounded to the stored precision, $Q_s(h(f))$, with $s$ the file's scale factor.
- Bounded variables are then clamped: relative humidity and cloud cover to $[0, 100]$, gusts and the
  700 hPa wind speed to $[0, \infty)$.
- For 2 m temperature, the elevation correction of Section 6 comes after all of this.

**Padding.** To have $A$ and $D$ at the edges, the stored range read for target hours $[t_s, t_e)$ is
widened by $k$ steps, $k = 2$ for Hermite and $k = 1$ for the linear rules:

```math
\Big[\ \Delta \left\lfloor t_s/\Delta \right\rfloor - \Delta(k-1),\ \ \Delta \left\lceil t_e/\Delta \right\rceil + \Delta k\ \Big).
```

### 9.3 Linear in degrees (GDPS 700 hPa wind direction)

Directions are interpolated the short way around. With $A = u_i$ and $B = u_{i+1}$ ($B = A$ at $f = 0$ or
past the end):

```math
A' = A + 360\,[\,\lvert B - A\rvert > 180 \wedge A < B\,], \qquad
B' = B + 360\,[\,\lvert B - A\rvert > 180 \wedge A > B\,], \qquad
\theta(f) = Q_s\big(\mathrm{fmod}(A'(1-f) + B' f,\ 360)\big).
```

`interpolate()` in `trial/det_parity.py`; `read_hourly()` in `trial/ecmwf_ens_parity.py` for the ensembles.

## 10. Shortwave radiation: the solar interpolation

ECMWF stores shortwave radiation as 3-hour means. Interpolating those directly would smear sunlight into the
night and flatten the midday peak. The API interpolates the *clearness* instead (the ratio of the measured
mean to the clear-sky mean) and multiplies back by the clear-sky value of each hour. Ski Atlas doesn't ask for
radiation itself, but apparent temperature uses it above 550 W/m² (Section 12.3). All of this is in
`trial/solar.py`.

### 10.1 The sun's position

The declination $\delta$ and the equation of time $E$ (minutes) come from NREL's Solar Position Algorithm
(Reda & Andreas), with $\Delta T = 60$ s. We take its terms from pvlib's implementation of the same
algorithm; the ingest reads the samples below from a table computed once that way (`ingest/spa_table.json`,
`tools/spa_table.py`, whose `--check` recomputes every sample). The equation of time is

```math
E = 4\big(M - 0.0057183 - \alpha + \Delta\psi \cos\varepsilon\big) \ \text{min}, \qquad
E \mapsto E \pm 1440 \text{ if } \lvert E \rvert > 20,
```

with $M$ the sun's mean longitude, $\alpha$ its apparent right ascension, $\Delta\psi$ the nutation in
longitude and $\varepsilon$ the true obliquity (all in degrees). The API doesn't run SPA for every hour. It
samples $\delta$ and $E$ every 20 days from 1950 to 2050 and interpolates between samples with the cubic of
Section 9.2 (wrapping around the table's ends). We do the same.

The Earth–Sun distance in AU is approximated as

```math
r = 1 - 0.01672 \cos\!\left(\frac{2\pi}{365.256363}\, d\right), \qquad
d = \frac{t \bmod 31\,557\,600}{86\,400} - 3 .
```

### 10.2 Geometry over an interval

For a location at latitude $\varphi$ and longitude $\lambda$, the cosine of the solar zenith angle at hour
angle $\omega$ is

```math
\mu(\omega) = a + b\cos(\omega - \lambda), \qquad a = \sin\varphi\sin\delta, \qquad b = \max(0,\ \cos\varphi\cos\delta),
```

written in the code with colatitudes ($a = \cos\theta_c\cos\theta_s$, $b = \sin\theta_c\sin\theta_s$). An
interval of length $\Delta$ ending at $t$ (UTC hour $H = (t \bmod 86400)/3600$) spans hour angles

```math
\omega_{\text{lo}} = -15\big(H - 12 + E/60\big)°, \qquad
\omega_{\text{hi}} = -15\big(H - \Delta/3600 - 12 + E/60\big)°, \qquad
W = \omega_{\text{hi}} - \omega_{\text{lo}},
```

with $\lambda$ shifted by $2\pi$ if needed to lie within $\pi$ of $\omega_{\text{lo}}$.

**Daylight.** The sun is up where $\mu > 0$, that is $\cos(\omega - \lambda) > -a/b$:

- if $-a \ge b$, never (polar night);
- if $-a \le -b$, the whole interval;
- otherwise, with $L = \arccos(-a/b)$, on $[\max(\omega_{\text{lo}}, \lambda - L),\ \min(\omega_{\text{hi}}, \lambda + L)]$,
  and also on the same window around $\lambda + 2\pi$ when the interval reaches it.

### 10.3 The clear-sky mean

The clear-sky profile is Haurwitz's,

```math
g(\mu) = \begin{cases} \mu\, e^{-0.057/\mu} & \mu \ge 0.005 \\ 0 & \text{otherwise,} \end{cases}
```

up to a constant factor (Haurwitz's 1098 W/m²) that cancels in the clearness ratio below. Over each daylight
interval $[\omega_1, \omega_2]$, with centre $c$ and half-width $\eta$, it's integrated by 3-point
Gauss–Legendre quadrature:

```math
\int_{\omega_1}^{\omega_2} g\big(\mu(\omega)\big)\,d\omega \;\approx\;
\eta \left[ \tfrac59\, g\big(\mu(c - \eta\sqrt{0.6})\big) + \tfrac89\, g\big(\mu(c)\big) + \tfrac59\, g\big(\mu(c + \eta\sqrt{0.6})\big) \right],
```

with $\sqrt{0.6}$ written as $0.77459667$. The interval's **clear-sky factor** is

```math
F(t, \Delta) = \frac{\sum_{\text{daylight}} \int g\,d\omega}{r^2\, W}.
```

The **top-of-atmosphere limit** on a horizontal surface uses the exact integral of $\mu$ itself,
$\int \mu \ d\omega = \big[ b\sin(\omega - \lambda) + a \omega \big]$, so

```math
G_{\text{TOA}}(t, \Delta) = S_0\, \frac{\sum_{\text{daylight}} \max\!\big(0,\ \int \mu\,d\omega\big)}{r^2\, W}, \qquad S_0 = 1367.7\ \text{W/m}^2 .
```

### 10.4 Interpolating the clearness

Each stored 3-hour mean $\bar G_i$ over $(t_i - \Delta, t_i]$ gets a clearness

```math
\kappa_i = \begin{cases} \bar G_i / F(t_i, \Delta) & F(t_i, \Delta) > 5 / S_0 \\ \text{NaN} & \text{otherwise (night or twilight).} \end{cases}
```

The target hour $(t - 1\text{h}, t]$ is placed between interval *centres*. A 3-hour interval's centre lies
1.5 h before its end, and an hour's lies 0.5 h before its end, so the hour sits at a shift of
$\Delta/2 - 1800 \text{ s} = 1$ h:

```math
m = (t - t_0) + 3600, \qquad i = \left\lfloor m/\Delta \right\rfloor, \qquad f = \frac{m \bmod \Delta}{\Delta}.
```

For the hour ending at $t_i$ this gives $f = \tfrac13$ between $\kappa_i$ and $\kappa_{i+1}$, which is right:
its centre is one hour past interval $i$'s centre, out of three.

With $A, B, C, D = \kappa_{i-1}, \kappa_i, \kappa_{i+1}, \kappa_{i+2}$ (each NaN replaced by its nearest
valid neighbour, in a fixed order), the hour's clearness is the cubic of Section 9.2, **clamped between its two
middle neighbours**:

```math
\kappa(t) = \min\!\Big(\max\big(h(f),\ \min(B, C)\big),\ \max(B, C)\Big),
```

so it can't overshoot as a spline would around a sharp change in cloud. The hour's radiation is

```math
G(t) = Q_s\big(\kappa(t)\, F(t, 3600)\big),
```

limited to $G_{\text{TOA}}(t, 3600)$ when $\kappa(t) > S_0$. It's $0$ when $F(t, 3600) \le 0$ (the sun is down
for the hour). If all four neighbours are NaN (around sunrise and sunset), the hour takes the stored mean, or a
linear blend of the two means where the hour straddles a boundary, capped at $G_{\text{TOA}}$. The location used
throughout is the model **cell's** latitude and longitude, not the point's.

### 10.5 NBM: instantaneous to average, and the solar fill

NBM's DSWRF is the flux at the instant $t$. Open-Meteo stores the backward average over $[t - \Delta, t]$,
$\Delta$ = 1 h to 36 h, then $\min(3, h - 36)$ h (`ingest/nbm_solar.py`). Per cell, with $\mu(t) = a + b\cos(\omega_t
- \lambda)$ (the cosine of the zenith angle; $a$, $b$ as in 10.2), $H(\mu) = \mu e^{-0.057/\mu}$ (0 below
$\mu = 0.005$), $I = 1367.7 / r^2$ and $\bar H$ the Haurwitz integral over the interval divided by its hour-angle
width:

```math
k = \frac{\max(F, 0)}{H(\mu(t))\, I}, \qquad \bar F = k\, I\, \bar H \qquad (\mu(t) > \sin 1°),
```

with three adjustments: $k > 1.1$ is brought back to 1.1 below a solar elevation of 10°, smoothly
($3x^2 - 2x^3$) up to 15° (in Double, on $\mu$); below 3°, $k$ is blended with the previous hour's,
$w\,k + (1 - w)\,\mathrm{clamp}(k_{\text{prev}}, 0, 1.1)$ with $w = (\text{elevation} - 1°)/2°$; and at or below 1°
the previous hour's $k$ is used, or without one $F$ is clamped to $[0, 1.1\, I\, \bar H]$. $\bar H \le 0$ gives 0.
The hours are converted in order, each carrying its $k$ to the next.

The hours between 3-hourly steps are then filled by gap (at most 12 h): the clearness at the steps before, at and
after the gap ($k_B$ from the mean of the previous width, $k_C$, $k_D$; value over mean clear-sky factor) gives a
quadratic Bézier with control points $\tfrac{k_B + k_C}{2}$, $k_C$, $\tfrac{k_C + k_D}{2}$, evaluated at each
hour and multiplied by its clear-sky factor (rewriting the step at the gap's end too). Where $C > 5$ W/m² the
filled hours are scaled so their mean is $C$; where the result passes the horizontal extraterrestrial limit it is
capped there and the excess spread over the hours with room.

## 11. Combining domains into one model

Ski Atlas asks for three global models. Two of them combine several domains.

**ECMWF IFS 0.25° (`ecmwf_ifs025`)**: one domain, 3-hourly. Each variable uses the rule in the table below.
The freezing level isn't in its data, so the API returns `null` and so do we.

| Stored variable | Rule |
|---|---|
| precipitation | backwards sum |
| 2 m and 700 hPa temperature, 10 m and 700 hPa $u$, $v$ | Hermite |
| relative humidity, cloud cover | Hermite, clamped to $[0, 100]$ |
| wind gusts | Hermite, clamped to $\ge 0$ |
| shortwave radiation | solar (Section 10) |

**GFS (`gfs_global`)**: GFS 0.13° for precipitation, 2 m temperature, relative humidity, 10 m wind, cloud
cover and radiation, and GFS 0.25° for what 0.13° doesn't carry (700 hPa temperature and wind, gusts, freezing
level). Both are hourly. The fields are mixed *before* deriving, and the elevation correction uses the 0.13°
cell's elevation.

**GEM (`gem_seamless`)**: HRDPS continental (2.5 km) where it covers the point, then RDPS 10 km, then GDPS
15 km, then GDPS 15 km upper levels (700 hPa, 3-hourly). Each domain is derived on its own, with its own cell
and its own elevation correction. Then they're combined in priority order. A gap in the higher domain is
filled from the lower one, and the three hours before each hand-over are blended so there's no step. Working
backwards in time, with $k$ the number of steps since the last filled gap and $w = 3$:

```math
y_t = \begin{cases}
y^{\text{lo}}_t & y^{\text{hi}}_t \text{ is NaN} \quad (k \leftarrow 0) \\[4pt]
\dfrac{(w + 1 - k)\, y^{\text{lo}}_t + k\, y^{\text{hi}}_t}{w + 1} & 1 \le k \le w \\[8pt]
y^{\text{hi}}_t & k > w,
\end{cases}
```

so the three hours before a hand-over take $\tfrac14$, $\tfrac12$ and $\tfrac34$ of the higher domain,
moving away from the hand-over. HRDPS doesn't reach Steamboat or Alta, so those points start at RDPS.

`build()` and `smooth_fill()` in `trial/det_parity.py`.

## 12. Derived variables

### 12.1 Wind speed

```math
U = \sqrt{u^2 + v^2}\quad \text{(Float32)}.
```

### 12.2 Wind direction

The meteorological direction (where the wind blows *from*, clockwise from north) is

```math
\theta = 180° + \frac{180°}{\pi}\mathrm{atan2}(u, v).
```

The API doesn't call `atan2`. It uses a fast polynomial approximation, so we use the same one to get the same
last digit. With $y = u$ and $x = v$: if $x = 0$, $\theta = 90°$ for $y < 0$ and $270°$ otherwise; if $y = 0$,
$\theta = 360°$ for $x < 0$ and $180°$ otherwise. Else

```math
\alpha = \begin{cases} x / y & \lvert x \rvert < \lvert y \rvert \\ y / x & \text{otherwise,} \end{cases}
\qquad
\rho = \alpha \big(a_1 + \alpha^2(a_3 + \alpha^2(a_5 + \alpha^2(a_7 + \alpha^2(a_9 + \alpha^2 a_{11}))))\big),
```

evaluated in Horner form with fused multiply–adds, where

```math
(a_1, a_3, a_5, a_7, a_9, a_{11}) = (0.99997726,\ -0.33262347,\ 0.19354346,\ -0.11643287,\ 0.05265332,\ -0.01172120).
```

This is an odd polynomial fitted to $\arctan$ on $[-1, 1]$. Then

```math
\rho \leftarrow \mathrm{sgn}(\alpha)\tfrac{\pi}{2} - \rho \ \ \text{if } \lvert x \rvert < \lvert y \rvert, \qquad
\rho \leftarrow \rho + \mathrm{sgn}(y)\,\pi \ \ \text{if } x < 0, \qquad
\theta = \rho \cdot \frac{180}{\pi} + 180 .
```

Whether the last line is one fused operation depends on how the API's C code was compiled. The trial has a
switch for it (`--contract`). The unfused form matched every value tested.

### 12.3 Apparent temperature

Steadman's apparent temperature (the Australian Bureau of Meteorology's form), from the elevation-corrected
$T$ (°C), relative humidity $\mathrm{RH}$ (%), 10 m wind $U$ (m/s) and shortwave radiation $G$ (W/m²):

```math
\begin{aligned}
w &= 0.75\, U, \\
e &= \frac{\mathrm{RH}}{100} \cdot 6.105 \exp\!\left(\frac{17.27\, T}{237.7 + T}\right) \ \ \text{hPa}, \\
q &= \max\big(0,\ 0.1\,(G - 550)\big), \qquad G = 550 \text{ when missing}, \\
\mathrm{AT} &= T + 0.348\, e - 0.70\, w + 0.70\, \frac{q}{w + 10} - 4.25 .
\end{aligned}
```

$e$ is the water vapour pressure (Magnus formula), and $q$ adds sunshine only above 550 W/m². That's why
the solar interpolation matters: on sunny hours, an error in $G$ shows up in apparent temperature. For NBM,
the radiation comes from NBM's own hourly series. Shortwave radiation is also floored at zero,
$G \leftarrow \max(G, 0)$, before use.

### 12.4 Not derived

The 700 hPa fields and the freezing level come as stored where a domain has them. Where it doesn't (NBM's
700 hPa and freezing level, the ECMWF and GEM freezing level), the API returns `null`, and we match the
`null`s too.

## 13. Units and the JSON digits

Stored units are °C, mm, m/s, % and W/m². Ski Atlas asks for °F, mph and inches. Conversions in Float32:

```math
T_{\text{°F}} = \frac{9\,T}{5} + 32, \qquad
P_{\text{in}} = \frac{P}{25.4}, \qquad
U_{\text{mph}} = 2.237\,U, \qquad
U_{\text{km/h}} = 3.6\,U, \qquad
z_{\text{ft}} = 3.280839895\,z .
```

The mph factor is the API's 2.237, not the more precise 2.23694. The NBM trial used 2.23694 and still matched,
because the API writes wind to one decimal. The production code uses 2.237.

The API writes each variable with a fixed number of decimals $n$, formatted from Float32 as

```math
\mathrm{fmt}_n(v) = \mathrm{sgn}(v) \cdot \frac{\mathrm{roundf}\big(\mathrm{fl}(\lvert v \rvert \cdot 10^n)\big)}{10^n},
```

written with exactly $n$ digits, and `null` for NaN. Every comparison is between these strings.

## 14. What went wrong on the way

Each of these broke an exact match until it was fixed, and each fix is in the formulas above.

- **Filling before storing.** Filling ECMWF's 6-hourly tail and quantizing once gave values one storage step
  off on about 7% of the tail. Quantize, fill, then quantize again (Section 7.4) matches every value.
  Rounding twice gives different results from rounding once, and the API rounds twice.
- **Hermite at an exact step.** Evaluating the cubic at $f = 0$ with a NaN $C$ made the last hour `null` where
  the API had a value. The API returns $B$ at $f = 0$ before looking at $C$ (Section 9.2).
- **Daylight saving.** The solar comparison was off until the time mapping used the
  reply's single fixed offset (Section 3).
- **Python's rounding.** Python rounds halves to even, and `roundf` rounds them away from zero. All storage
  and formatting uses the latter (Section 2).

## 15. Results

Every comparison below found **zero** mismatches and zero differences in `null`s. All of them used three points
(Steamboat, Alta, Jackson Hole), in both metric and Ski Atlas's units.

| Model | Values compared | Script |
|---|---|---|
| NBM CONUS, 8 variables, 294 hours | every hour of every variable | `nbm_parity.py` |
| ECMWF IFS ensemble, 51 members, precipitation and temperature, 2026-12-27 06z | 231,336 | `ecmwf_ens_parity.py` |
| NOAA GEFS, 31 members, precipitation and temperature, 2026-12-27 12z | 100,440 | `gefs_ens_parity.py` |
| ECMWF, GFS, GEM, all 12 hourly variables, two live snapshots | 71,352 each | `det_parity.py` |
| ECMWF with radiation, two sunny weeks (June 15–21, Sep 25–Oct 1, 2026) | 12,096 each | `det_parity.py --history` |

## 16. References

- Open-Meteo, source code (AGPL-3.0), <https://github.com/open-meteo/open-meteo>: read as the reference for
  each step. Each trial script's docstring names the files.
- I. Reda and A. Andreas, *Solar Position Algorithm for Solar Radiation Applications*, NREL/TP-560-34302 (2004),
  via pvlib's `pvlib.spa`.
- B. Haurwitz, "Insolation in relation to cloudiness and cloud density", *Journal of Meteorology* 2 (1945).
- R. G. Steadman, "Norms of apparent temperature in Australia", *Australian Meteorological Magazine* 43 (1994).
- J. P. Snyder, *Map Projections: A Working Manual*, USGS Professional Paper 1395 (1987): Lambert conformal
  conic.
- E. Catmull and R. Rom, "A class of local interpolating splines", in *Computer Aided Geometric Design* (1974).
- F. Mazzoli, "Speeding up atan2f by 50x" (2021), <https://mazzo.li/posts/vectorized-atan2.html>: the
  polynomial the API's wind direction uses.
