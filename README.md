# hyp3-insar-cut

Prepare a **HyP3 Sentinel-1 InSAR stack** for time-series analysis with **MintPy**.

`cut_hyp3.py` takes a folder of HyP3 interferograms (unzipped folders, `.zip`
files, or both), finds the area that has valid data in **every** interferogram,
clips all products to it, reprojects them to **WGS84 (EPSG:4326)**, and keeps only
the files that time-series analysis and LOS decomposition need.

`smallbaselineApp.cfg` is a MintPy template whose input paths already point to
that output, so you can go straight to `smallbaselineApp.py`.

![Common coverage of a stack (synthetic example)](docs/example_coverage.png)

---

## Why use it

HyP3 products of the same track rarely cover exactly the same ground, are
delivered in UTM, and contain many layers you do not need. Loading them into
MintPy as they are causes problems:

| Problem with raw HyP3 products | What `cut_hyp3.py` does |
|---|---|
| Each interferogram has a slightly different footprint, so the edges of the stack are full of no-data that breaks network inversion | Clips everything to the area covered by **all** interferograms |
| One bad product can shrink that common area a lot, and it is hard to tell which one | Reports which products shrink the common area and prints the `--exclude` pattern to drop them |
| Products are in UTM and a stack can span two UTM zones | Reprojects to one EPSG:4326 grid with about the native pixel size in metres |
| Ascending and descending stacks are on different pixels, so LOS decomposition needs extra resampling | Snaps the grid to a fixed lattice; `--like` puts a second stack on exactly the same pixels |
| Every product repeats the DEM, look vectors and incidence maps | Stores the geometry layers **once** in `geometry/` |
| Amplitude, wrapped phase, browse images and scaled displacement copies use disk space | Leaves them out (`--extra` keeps them if you want) |
| You must unzip hundreds of GB first | Reads `.zip` files in place through GDAL `/vsizip/` |
| Long runs can be interrupted | Run the same command again: finished files are skipped |

It also uses resampling that is safe for each layer: nearest neighbour for
unwrapped phase and connected components, so values are never mixed across
unwrapping jumps, and never averaging `lv_phi` across ±π. Every output is written
atomically, so an interrupted run never leaves a broken file.

The output is usually much smaller than the input, and you get quicklook PNGs
and a Google Earth KML of the coverage.

---

## Requirements

- Python 3.8+
- GDAL with Python bindings (`osgeo`)
- NumPy
- matplotlib and Pillow (optional, for the PNG quicklooks)
- [MintPy](https://github.com/insarlab/MintPy) (only for the time-series step)

The easiest way to install them is with conda / mamba:

```bash
conda env create -f environment.yml
```

```bash
conda activate hyp3-insar-cut
```

---

## Folder layout

Put `cut_hyp3.py` in your project folder, next to a folder called `hyp3/` that
holds the HyP3 products of **one track** (one orbit direction and relative orbit).
Put `smallbaselineApp.cfg` in a `mintpy/` folder inside the project:

```
my_project/
├── cut_hyp3.py
├── hyp3/                         <- HyP3 products: unzipped folders and/or .zip files
│   ├── S1AA_20200101T..._20200113T..._INT80_G_ueF_XXXX.zip
│   ├── S1AA_20200113T..._20200125T..._INT80_G_ueF_XXXX/
│   └── ...
└── mintpy/
    └── smallbaselineApp.cfg
```

If you process both orbit directions, use one project folder per track
(for example `asc/` and `desc/`), each with its own `hyp3/` folder.

When ordering products in HyP3, request the DEM, look vectors, incidence angle
map and water mask (`include_dem`, `include_look_vectors`, `include_inc_map`,
`include_water_mask`) so the geometry layers are available.

---

## Usage

Run from the project folder:

```bash
python cut_hyp3.py
```

This reads `hyp3/` and writes `hyp3_cut_WGS84/` next to it.

Check the coverage first, without writing rasters:

```bash
python cut_hyp3.py --dry-run
```

Open `hyp3_cut_WGS84/coverage.kml` in Google Earth or look at `coverage.png`,
then run again without `--dry-run`.

Other common options:

```bash
# also crop to an area of interest: W S E N in degrees
python cut_hyp3.py --bbox 10.00 45.00 10.50 45.40

# leave out products that shrink the common area (the script suggests the pattern)
python cut_hyp3.py --exclude "*20200125*20200206*"

# put the descending stack on exactly the same pixels as the ascending one
python cut_hyp3.py -i hyp3 --like ../asc/hyp3_cut_WGS84/geometry/<name>_dem.tif

# smaller files: round phase to 2^-10 rad and coherence to 2^-8
python cut_hyp3.py --quantize

# all options
python cut_hyp3.py -h
```

| Option | Meaning |
|---|---|
| `-i`, `--input` | input folder [`hyp3`] |
| `-o`, `--output` | output folder [`<input>_cut_WGS84`] |
| `--bbox W S E N` | also crop to this lon/lat box |
| `--like TIF` | use the exact grid of an existing EPSG:4326 GeoTIFF |
| `--pixel-m` | output pixel size in metres [native HyP3 spacing] |
| `--extra` | also keep `wrapped_phase`, `amp`, `los_disp`, `vert_disp` |
| `--exclude PATTERN` | leave out products whose name matches |
| `--quantize` | round values for better compression |
| `--workers N` | parallel processes [min(4, CPUs)] |
| `--no-png` | skip the PNG quicklooks |
| `--overwrite` | redo files that already exist on the same grid |
| `--dry-run` | only write the coverage KML/PNG and summary |

---

## Output

```
hyp3_cut_WGS84/
├── <product>/
│   ├── <product>_unw_phase.tif      unwrapped phase (rad)
│   ├── <product>_corr.tif           coherence
│   ├── <product>_conncomp.tif       connected components (burst products only)
│   ├── <product>.txt                HyP3 metadata: dates, Bperp, heading, ...
│   └── <product>_quicklook.png
├── geometry/                        stored once for the whole stack
│   ├── <ref>_dem.tif
│   ├── <ref>_lv_theta.tif           look vector elevation
│   ├── <ref>_lv_phi.tif             look vector orientation
│   ├── <ref>_inc_map.tif, <ref>_inc_map_ell.tif
│   ├── <ref>_water_mask.tif
│   ├── <ref>.txt
│   └── geometry_quicklook.png
├── coverage.kml                     common area + clip extent (Google Earth)
├── coverage.png
└── cut_summary.json                 grid definition, product list, settings
```

All GeoTIFFs are DEFLATE-compressed, tiled, and on the same EPSG:4326 grid.

Console output from a test run on a small synthetic stack (4 interferograms, 2 of them zipped):

```
[1/5] Scanning hyp3/
  4 interferograms  (2 folders, 2 zip files read in place)
  dates 2020-01-01 ... 2020-02-06
  pass direction ASCENDING
  layers found: unw_phase 4, corr 4, dem 4, lv_theta 4, lv_phi 4, inc_map 4, water_mask 4

[2/5] Valid-data footprints (unw_phase sampled every ~500 m)
  source: WGS 84 / UTM zone 32N (EPSG:32632), 80 m pixels
  covered by all     1,321 km²  (4 interferograms)
  ! 20200125_20200206 shrinks the common area: without it, +8%   (--exclude "*20200125*20200206*")
  clip extent        W 10.36034  S 44.78864  E 10.86055  N 45.10322   (39.5 × 35.0 km)
  output grid        493 × 437 px, 0.001014626° × 0.000719866° (≈ 80.1 × 80.0 m), aligned to the k·Δ lattice

[3/5] Interferograms -> hyp3_cut_WGS84/<product>/
  ████████████████████████ 100.0%  4/4  20200125_20200206  ok    elapsed 00:00:02  left ~00:00:00

[4/5] Geometry, stored once -> hyp3_cut_WGS84/geometry/
  dem          from 20200101_20200113 (covers 100% of the clip extent)  ok             0.1 s
  ...

[5/5] Summary
  output size        8.4 MB   (input folder 19.7 MB; output = 42.9% of it)
  interferograms     4 of 4 complete
  finished in 00:00:05
```

Quicklook of one interferogram (synthetic data):

![Quicklook](docs/example_quicklook.png)

---

## Time series with MintPy

`smallbaselineApp.cfg` is the standard MintPy template with these input settings
already filled in:

```
mintpy.load.processor     = hyp3
mintpy.load.unwFile       = ../hyp3_cut_WGS84/S1*/*_unw_phase.tif
mintpy.load.corFile       = ../hyp3_cut_WGS84/S1*/*_corr.tif
mintpy.load.demFile       = ../hyp3_cut_WGS84/geometry/*_dem.tif
mintpy.load.incAngleFile  = ../hyp3_cut_WGS84/geometry/*_lv_theta.tif
mintpy.load.waterMaskFile = ../hyp3_cut_WGS84/geometry/*_water_mask.tif
```

The paths are relative to the `mintpy/` folder, so they work as long as you keep
the folder layout above. Every other option is `auto` (MintPy's defaults).

```bash
cd mintpy
```

```bash
smallbaselineApp.py smallbaselineApp.cfg
```

Settings you will probably want to change for your own area:

- `mintpy.reference.lalo`: a stable, coherent reference point near your area of
  interest (for example `31.80, 130.80`). `auto` picks a random coherent pixel.
- `mintpy.troposphericDelay.method`: `auto` means `pyaps` with ERA5, which needs a
  Copernicus CDS account. Set it to `no` or `height_correlation` if you do not have one.
- `mintpy.deramp`: `linear` or `quadratic` for local signals (volcanoes,
  landslides, subsidence); keep `no` for long-wavelength signals.
- `mintpy.load.connCompFile`: set to `../hyp3_cut_WGS84/S1*/*_conncomp.tif` if
  your products have connected components and you want unwrapping-error correction.

---

## Notes

- Each input folder must hold one track. The script stops if it finds both
  ascending and descending products, or several relative orbits.
- If two products have the same date pair, the first one is kept and the
  other is reported.
- Stacks that cross the 180° meridian are handled, with longitudes written as 0–360°.
- Run the same command again after an interruption or a failure: only missing
  files are processed.

---

## License

[MIT](LICENSE)
