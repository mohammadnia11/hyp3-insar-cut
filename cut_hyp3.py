#!/usr/bin/env python3
"""
cut_hyp3.py - clip a HyP3 Sentinel-1 InSAR stack to the area covered by every
interferogram and reproject it to WGS84 (EPSG:4326), keeping only what is needed
for time-series analysis and LOS decomposition.

Run it from the project folder that contains hyp3/:

    python cut_hyp3.py                                  hyp3/ -> hyp3_cut_WGS84/
    python cut_hyp3.py --dry-run                        coverage KML/PNG only, no rasters
    python cut_hyp3.py --bbox 10.00 45.00 10.50 45.40     also crop to an AOI (W S E N, degrees)
    python cut_hyp3.py --like ../asc/hyp3_cut_WGS84/geometry/<name>_dem.tif
                                                        put this stack on the pixels of another one
    python cut_hyp3.py -h                               all options

hyp3/ may hold unzipped product folders, the downloaded .zip files, or both.
Zip files are read in place through GDAL /vsizip/; nothing is extracted.

Output:
    hyp3_cut_WGS84/
      <product>/<product>_unw_phase.tif, _corr.tif (+ _conncomp.tif for burst products)
      <product>/<product>.txt                 HyP3 metadata: dates, Bperp, heading, ...
      <product>/<product>_quicklook.png
      geometry/<ref>_dem.tif, _lv_theta.tif, _lv_phi.tif, _inc_map*.tif, _water_mask.tif
      geometry/<ref>.txt, geometry_quicklook.png    (stored once for the whole stack)
      coverage.kml       area covered by all interferograms + clip extent (Google Earth)
      coverage.png
      cut_summary.json   grid definition, product list, settings

Grid: EPSG:4326 with the native HyP3 pixel size in metres (about square on the
ground), snapped to a fixed lattice, so another stack of the same area lands on
the same pixels. --like forces the grid of an existing file.

Not copied (add with --extra if wanted): amplitude, wrapped phase, LOS/vertical
displacement (scaled copies of unw_phase), browse PNG/KMZ, README files.

Needs GDAL (osgeo) + numpy; matplotlib (+ Pillow) for the PNG quicklooks.
Running the same command again resumes: finished files on the same grid are skipped.
"""
from __future__ import annotations

import argparse
import fnmatch
import importlib.util
import io
import json
import math
import multiprocessing as mp
import os
import re
import shutil
import sys
import time
import warnings
import zipfile
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from xml.sax.saxutils import escape

import numpy as np
from osgeo import gdal, ogr, osr

gdal.UseExceptions()
ogr.UseExceptions()
osr.UseExceptions()
gdal.SetConfigOption('GDAL_PAM_ENABLED', 'NO')                     # never write .aux.xml files
gdal.SetConfigOption('GDAL_DISABLE_READDIR_ON_OPEN', 'EMPTY_DIR')  # fast opens in large folders

VERSION = '1.0'
OUT_SUFFIX = '_cut_WGS84'
FOOTPRINT_STEP_M = 500.0      # sampling of the unw_phase mask when tracing each footprint

# Kept for every interferogram (when present in the product)
PAIR_LAYERS = ('unw_phase', 'corr', 'conncomp')
# Optional per-interferogram layers (--extra)
EXTRA_LAYERS = ('wrapped_phase', 'amp', 'los_disp', 'vert_disp')
# Same for all pairs of one track -> stored once in geometry/
STATIC_LAYERS = ('dem', 'lv_theta', 'lv_phi', 'inc_map', 'inc_map_ell', 'water_mask')
KNOWN_LAYERS = PAIR_LAYERS + EXTRA_LAYERS + STATIC_LAYERS
# HyP3 marks missing data in these layers with 0 (used when the file has no nodata tag)
ZERO_IS_NODATA = {'unw_phase', 'corr', 'conncomp', 'wrapped_phase', 'amp', 'los_disp', 'vert_disp'}
ANGLE_LAYERS = {'lv_theta', 'lv_phi', 'inc_map', 'inc_map_ell'}

# Resampling: (output pixel up to 1.5x native, output pixel coarser than that)
RESAMPLING = {
    'unw_phase':     ('near',     'average'),  # keeps original values; no mixing across unwrapping jumps
    'corr':          ('bilinear', 'average'),
    'conncomp':      ('near',     'mode'),     # region labels
    'wrapped_phase': ('near',     'near'),     # wrapped phase must not be interpolated
    'amp':           ('bilinear', 'average'),
    'los_disp':      ('near',     'average'),
    'vert_disp':     ('near',     'average'),
    'dem':           ('bilinear', 'average'),
    'lv_theta':      ('bilinear', 'average'),
    'lv_phi':        ('near',     'near'),     # close to +-pi on ascending tracks: never average across the wrap
    'inc_map':       ('bilinear', 'average'),
    'inc_map_ell':   ('bilinear', 'average'),
    'water_mask':    ('near',     'mode'),     # 1 = land, 0 = water
}

# --quantize: absolute rounding step. Powers of two zero the trailing mantissa bits,
# which DEFLATE then compresses well. Errors are far below InSAR noise.
QUANTUM = {
    'unw_phase':     2.0 ** -10,   # ~0.001 rad  (~0.004 mm LOS at C-band)
    'wrapped_phase': 2.0 ** -10,
    'corr':          2.0 ** -8,    # ~0.004
    'los_disp':      2.0 ** -17,   # ~0.008 mm
    'vert_disp':     2.0 ** -17,
}

UNW = '_unw_phase.tif'
DATE_RE = re.compile(r'(?<!\d)((?:19|20)\d{6})(?!\d)')
_ENC = (getattr(sys.stdout, 'encoding', '') or '').lower().replace('-', '').replace('_', '')
UTF8 = _ENC == 'utf8'
BAR = ('█', '░') if UTF8 else ('#', '.')


# ---------------------------------------------------------------------------
# Printing helpers
# ---------------------------------------------------------------------------

def info(msg=''):
    print(msg, flush=True)


def warn(msg):
    print(f'  ! {msg}', flush=True)


def die(msg):
    print(f'\nERROR: {msg}', file=sys.stderr, flush=True)
    sys.exit(1)


def stage(i, title):
    info(f'\n[{i}/5] {title}')


def hms(sec):
    if sec is None or not math.isfinite(sec):
        return '--:--:--'
    sec = int(round(sec))
    return f'{sec // 3600:02d}:{sec % 3600 // 60:02d}:{sec % 60:02d}'


def size_str(n):
    for unit in ('B', 'KB', 'MB', 'GB'):
        if n < 1024:
            return f'{n:.0f} {unit}' if unit == 'B' else f'{n:.1f} {unit}'
        n /= 1024
    return f'{n:.2f} TB'


def folder_size(path):
    total = 0
    for root, _, files in os.walk(path):
        for f in files:
            try:
                total += os.path.getsize(os.path.join(root, f))
            except OSError:
                pass
    return total


def fmt_date(d):
    return f'{d[:4]}-{d[4:6]}-{d[6:]}'


class Progress:
    """One line per finished item: bar, percent, count, item, elapsed and estimated time left."""

    def __init__(self, total, width=24):
        self.total, self.width, self.done = total, width, 0
        self.t0 = time.time()
        self.nw = len(str(total))

    def step(self, label, status='ok', show=True):
        self.done += 1
        if not show:
            return
        frac = self.done / self.total
        elapsed = time.time() - self.t0
        left = elapsed / self.done * (self.total - self.done)
        n = int(round(frac * self.width))
        bar = BAR[0] * n + BAR[1] * (self.width - n)
        info(f'  {bar} {frac * 100:5.1f}%  {self.done:>{self.nw}}/{self.total}  {label:<17}  '
             f'{status:<4}  elapsed {hms(elapsed)}  left ~{hms(left)}')


def run_parallel(func, jobs, workers, every=1):
    """Run func on every job (in separate processes when workers > 1) and print progress."""
    results = []
    if not jobs:
        return results
    prog = Progress(len(jobs))

    def report(r):
        ok = r.get('error') is None
        last = prog.done + 1 == len(jobs)
        prog.step(r['label'], 'ok' if ok else 'FAIL', show=(not ok) or last or (prog.done + 1) % every == 0)
        results.append(r)

    if workers <= 1:
        for job in jobs:
            report(func(job))
        return results

    ex = ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context('spawn'))
    try:
        futures = {ex.submit(func, job): job for job in jobs}
        for fut in as_completed(futures):
            try:
                r = fut.result()
            except Exception as e:                       # a worker process died
                job = futures[fut]
                name = job['name'] if isinstance(job, dict) else job[0]
                label = job['label'] if isinstance(job, dict) else job[1]
                r = {'name': name, 'label': label, 'error': f'{type(e).__name__}: {e}'}
            report(r)
    except KeyboardInterrupt:
        ex.shutdown(wait=False, cancel_futures=True)
        raise
    ex.shutdown()
    return results


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------

def m_per_deg(lat):
    """Metres per degree of longitude and of latitude on the WGS84 ellipsoid."""
    p = math.radians(lat)
    m_lon = 111412.84 * math.cos(p) - 93.5 * math.cos(3 * p) + 0.118 * math.cos(5 * p)
    m_lat = 111132.92 - 559.82 * math.cos(2 * p) + 1.175 * math.cos(4 * p) - 0.0023 * math.cos(6 * p)
    return m_lon, m_lat


def wgs84():
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(4326)
    srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)   # lon, lat order
    return srs


def crs_label(srs):
    code = srs.GetAuthorityCode(None)
    name = srs.GetName() or 'unknown CRS'
    return f'{name} (EPSG:{code})' if code else name


def rect(w, s, e, n, step=0.01):
    """Lon/lat rectangle, densified so its edges follow parallels and meridians."""
    g = ogr.CreateGeometryFromWkt(
        f'POLYGON (({w:.12f} {s:.12f},{e:.12f} {s:.12f},{e:.12f} {n:.12f},{w:.12f} {n:.12f},{w:.12f} {s:.12f}))')
    g.Segmentize(step)
    return g


def exterior_rings(geom):
    """List of (xs, ys) for the outer ring of every polygon in geom."""
    name = geom.GetGeometryName()
    if name == 'POLYGON':
        polys = [geom]
    elif name in ('MULTIPOLYGON', 'GEOMETRYCOLLECTION'):
        polys = [geom.GetGeometryRef(i) for i in range(geom.GetGeometryCount())]
    else:
        return []
    out = []
    for p in polys:
        if p.GetGeometryName() == 'POLYGON' and p.GetGeometryCount():
            pts = p.GetGeometryRef(0).GetPoints()
            out.append(([q[0] for q in pts], [q[1] for q in pts]))
    return out


def area_km2(geom):
    minx, maxx, miny, maxy = geom.GetEnvelope()
    m_lon, m_lat = m_per_deg(0.5 * (miny + maxy))
    return geom.GetArea() * m_lon * m_lat / 1e6


def needs_360(fps):
    """True if the footprints straddle the 180 deg meridian."""
    envs = [g.GetEnvelope() for _, g in fps]
    return (any(e[1] - e[0] > 180 for e in envs)
            or max(e[1] for e in envs) - min(e[0] for e in envs) > 180)


def shift_lon(geom):
    """Copy of a polygon with negative longitudes moved to 180..360."""
    g = geom.Clone()
    for i in range(g.GetGeometryCount()):
        ring = g.GetGeometryRef(i)
        for k in range(ring.GetPointCount()):
            x, y = ring.GetX(k), ring.GetY(k)
            if x < 0:
                ring.SetPoint_2D(k, x + 360.0, y)
    return g


def intersect_all(fps):
    """Running intersection of all footprints -> (common, prefix list, product that broke it)."""
    prefix, cur = [], None
    for name, g in fps:
        cur = g.Clone() if cur is None else cur.Intersection(g)
        if cur is None or cur.IsEmpty() or cur.GetArea() <= 0:
            return None, prefix, name
        prefix.append(cur)
    return cur, prefix, None


def limiting_products(fps, prefix, common_area, threshold=0.05):
    """Products whose removal would enlarge the common area by more than `threshold`."""
    n = len(fps)
    if n < 3:
        return []
    suffix, cur = [None] * n, None
    for i in range(n - 1, -1, -1):
        cur = fps[i][1].Clone() if cur is None else cur.Intersection(fps[i][1])
        suffix[i] = cur
    out = []
    for i in range(n):
        if i == 0:
            loo = suffix[1]
        elif i == n - 1:
            loo = prefix[n - 2]
        else:
            loo = prefix[i - 1].Intersection(suffix[i + 1])
        gain = loo.GetArea() / common_area - 1.0
        if gain > threshold:
            out.append((gain, i))
    return sorted(out, reverse=True)


def make_grid(w, s, e, n, pixel_m, like=None):
    """Output grid in EPSG:4326, snapped to a lattice so that independent runs share pixels."""
    if like is not None:
        xres, yres, x0, y0 = like
        lat_ref = None
    else:
        # Pixel size evaluated at the nearest whole degree of latitude: another stack over the
        # same area gets the same pixel size, and the k*res lattice makes the pixels coincide.
        lat_ref = int(round(0.5 * (s + n)))
        m_lon, m_lat = m_per_deg(lat_ref)
        xres, yres = round(pixel_m / m_lon, 10), round(pixel_m / m_lat, 10)
        x0 = y0 = 0.0
    eps = 1e-7
    i0, i1 = math.floor((w - x0) / xres + eps), math.ceil((e - x0) / xres - eps)
    j0, j1 = math.floor((y0 - n) / yres + eps), math.ceil((y0 - s) / yres - eps)
    return {'xmin': x0 + i0 * xres, 'xmax': x0 + i1 * xres,
            'ymin': y0 - j1 * yres, 'ymax': y0 - j0 * yres,
            'width': i1 - i0, 'height': j1 - j0, 'xres': xres, 'yres': yres,
            'lattice_origin': [x0, y0], 'lat_ref': lat_ref}


def read_like(path):
    p = Path(path).expanduser()
    if not p.is_file():
        die(f'--like file not found: {p}')
    ds = gdal.Open(str(p))
    srs = ds.GetSpatialRef()
    if srs is None or not srs.IsGeographic():
        die('--like must be a GeoTIFF in geographic WGS84 (EPSG:4326), e.g. an output of this script')
    gt = ds.GetGeoTransform()
    return gt[1], -gt[5], gt[0], gt[3]


def normalize_bbox(b, use360):
    w, s, e, n = b
    if s >= n:
        die('--bbox expects W S E N with S < N')
    if use360:
        w, e = w % 360.0, e % 360.0
    if e <= w:                 # box crossing 180 deg
        e += 360.0
    return w, s, e, n


# ---------------------------------------------------------------------------
# Product discovery
# ---------------------------------------------------------------------------

@dataclass
class Product:
    name: str                       # HyP3 product name = file prefix
    kind: str                       # 'folder' or 'zip'
    container: str                  # folder or zip path
    files: dict                     # layer -> GDAL-readable path
    meta_bytes: bytes = b''         # content of <name>.txt
    meta: dict = field(default_factory=dict)
    date1: str = ''
    date2: str = ''

    @property
    def label(self):
        return f'{self.date1}_{self.date2}' if self.date1 else self.name[:17]


def finish_product(p):
    for line in p.meta_bytes.decode('utf-8', 'replace').splitlines():
        if ':' in line:
            k, v = line.split(':', 1)
            p.meta[k.strip()] = v.strip()
    dates = []
    for d in DATE_RE.findall(p.name):
        try:
            datetime.strptime(d, '%Y%m%d')
            dates.append(d)
        except ValueError:
            pass
    if len(dates) >= 2:
        p.date1, p.date2 = dates[0], dates[1]
    return p


def meta_float(p, key):
    try:
        return float(p.meta[key].split()[0])
    except (KeyError, ValueError, IndexError):
        return None


def walk_files(root, suffix):
    """Files ending with suffix below root, following symlinked folders (loop-safe)."""
    seen = set()
    for dirpath, dirnames, filenames in os.walk(root, followlinks=True):
        real = os.path.realpath(dirpath)
        if real in seen:
            dirnames[:] = []
            continue
        seen.add(real)
        dirnames.sort()
        for f in sorted(filenames):
            if f.endswith(suffix):
                yield Path(dirpath) / f


def scan_folders(in_dir):
    found = []
    for unw in walk_files(in_dir, UNW):
        name, d = unw.name[:-len(UNW)], unw.parent
        files = {l: str(d / f'{name}_{l}.tif') for l in KNOWN_LAYERS if (d / f'{name}_{l}.tif').is_file()}
        txt = d / f'{name}.txt'
        found.append(finish_product(Product(name, 'folder', str(d), files,
                                            txt.read_bytes() if txt.is_file() else b'')))
    return found


def scan_zips(in_dir):
    found = []
    for zp in walk_files(in_dir, '.zip'):
        try:
            with zipfile.ZipFile(zp) as z:
                members = set(z.namelist())
                for m in sorted(x for x in members if x.endswith(UNW)):
                    d, _, fname = m.rpartition('/')
                    d = f'{d}/' if d else ''
                    name = fname[:-len(UNW)]
                    files = {l: f'/vsizip/{zp.resolve()}/{d}{name}_{l}.tif'
                             for l in KNOWN_LAYERS if f'{d}{name}_{l}.tif' in members}
                    txt = f'{d}{name}.txt'
                    found.append(finish_product(Product(name, 'zip', str(zp), files,
                                                        z.read(txt) if txt in members else b'')))
        except (zipfile.BadZipFile, OSError) as e:
            warn(f'unreadable zip skipped: {zp.name} ({e})')
    return found


def discover(in_dir, exclude):
    by_name = {p.name: p for p in scan_zips(in_dir)}
    by_name.update({p.name: p for p in scan_folders(in_dir)})       # unzipped folder wins over its zip
    products = sorted(by_name.values(), key=lambda p: (p.date1, p.date2, p.name))
    excluded = [p.name for p in products if any(fnmatch.fnmatch(p.name, pat) for pat in exclude)]
    return [p for p in products if p.name not in excluded], excluded


def drop_duplicate_pairs(products):
    seen, keep, dups = {}, [], []
    for p in products:
        key = (p.date1, p.date2)
        if p.date1 and key in seen:
            dups.append((seen[key], p))
        else:
            seen[key] = p
            keep.append(p)
    return keep, dups


def track_info(products):
    directions = sorted({p.meta.get('Reference Pass Direction', '').upper() for p in products} - {''})
    paths = set()
    for p in products:                     # multi-burst names carry the relative orbit: S1_rrr_...
        tok = p.name.split('_')
        if len(tok) > 2 and tok[0] == 'S1' and re.fullmatch(r'\d{3}', tok[1]):
            paths.add(tok[1])
    return directions, paths


# ---------------------------------------------------------------------------
# Worker jobs (run in separate processes)
# ---------------------------------------------------------------------------

def footprint_job(job):
    """Valid-data footprint of one product: convex hull of its unw_phase mask, as lon/lat WKT."""
    name, label, path = job
    try:
        ds = gdal.Open(path)
        band = ds.GetRasterBand(1)
        nx, ny = ds.RasterXSize, ds.RasterYSize
        gt = ds.GetGeoTransform()
        srs = ds.GetSpatialRef()
        if srs is None:
            raise RuntimeError('file has no coordinate system')
        srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
        if srs.IsProjected():
            pixel_m = abs(gt[1]) * srs.GetLinearUnits()
        else:
            pixel_m = abs(gt[5]) * m_per_deg(gt[3] + gt[5] * ny / 2)[1]
        f = max(1, int(FOOTPRINT_STEP_M // pixel_m))
        bx, by = max(2, nx // f), max(2, ny // f)
        a = band.ReadAsArray(buf_xsize=bx, buf_ysize=by)          # decimated read
        nod = band.GetNoDataValue()
        valid = np.isfinite(a) & (a != (0 if nod is None else nod))
        if valid.sum() < 3:
            raise RuntimeError('no valid unwrapped phase')
        # first/last valid pixel of every row and column -> same convex hull as the full mask
        r, c = np.flatnonzero(valid.any(axis=1)), np.flatnonzero(valid.any(axis=0))
        vr, vc = valid[r], valid[:, c]
        rows = np.concatenate([r, r, vc.argmax(axis=0), by - 1 - vc[::-1].argmax(axis=0)])
        cols = np.concatenate([vr.argmax(axis=1), bx - 1 - vr[:, ::-1].argmax(axis=1), c, c])
        xs = gt[0] + (cols + 0.5) * gt[1] * nx / bx
        ys = gt[3] + (rows + 0.5) * gt[5] * ny / by
        hull = ogr.CreateGeometryFromWkt(
            'MULTIPOINT (' + ','.join(f'({x:.10g} {y:.10g})' for x, y in zip(xs, ys)) + ')').ConvexHull()
        if hull.GetGeometryName() != 'POLYGON' or hull.GetArea() <= 0:
            raise RuntimeError('degenerate footprint')
        x1, y1 = gt[0] + nx * gt[1], gt[3] + ny * gt[5]
        extent = ogr.CreateGeometryFromWkt(
            f'POLYGON (({gt[0]:.10g} {gt[3]:.10g},{x1:.10g} {gt[3]:.10g},{x1:.10g} {y1:.10g},'
            f'{gt[0]:.10g} {y1:.10g},{gt[0]:.10g} {gt[3]:.10g}))')
        ct = osr.CoordinateTransformation(srs, wgs84())
        for g in (hull, extent):
            g.Segmentize(2000.0 if srs.IsProjected() else 0.02)  # densify before reprojecting
            g.Transform(ct)
        return {'name': name, 'label': label, 'wkt': hull.ExportToWkt(), 'extent_wkt': extent.ExportToWkt(),
                'pixel_m': pixel_m, 'crs': crs_label(srs), 'error': None}
    except Exception as e:
        return {'name': name, 'label': label, 'error': f'{type(e).__name__}: {e}'}


def creation_options(gdal_type, threads=1):
    predictor = 3 if gdal_type in (gdal.GDT_Float32, gdal.GDT_Float64) else 2
    return ['COMPRESS=DEFLATE', f'PREDICTOR={predictor}', 'ZLEVEL=6', 'TILED=YES',
            'BLOCKXSIZE=256', 'BLOCKYSIZE=256', 'BIGTIFF=IF_SAFER', f'NUM_THREADS={threads}']


def quantize(a, q, nodata):
    keep = ~np.isfinite(a)
    if nodata is not None:
        keep |= a == nodata
    out = (np.round(a / q) * q).astype(a.dtype)
    if nodata is None or nodata == 0:       # tiny valid values must not collapse onto nodata = 0
        tiny = (out == 0) & (a != 0) & ~keep
        out[tiny] = np.copysign(q, a[tiny]).astype(a.dtype)
    out[keep] = a[keep]
    return out


def warp_layer(src, dst, grid, alg, layer, quantum=None, threads=1):
    """Warp one layer onto the output grid and write a compressed GeoTIFF (atomic rename)."""
    src_ds = gdal.Open(src)
    band0 = src_ds.GetRasterBand(1)
    extra = {}
    if band0.GetNoDataValue() is None:           # give pixels outside the source a proper nodata value
        if layer in ZERO_IS_NODATA:
            extra = {'srcNodata': 0, 'dstNodata': 0}
        elif band0.DataType in (gdal.GDT_Float32, gdal.GDT_Float64):
            extra = {'dstNodata': float('nan')}  # 0 is a valid DEM height / angle
        elif band0.DataType == gdal.GDT_Byte:
            extra = {'dstNodata': 255}           # 0 means water in water_mask
    mem = gdal.Warp('', src_ds, options=gdal.WarpOptions(
        format='MEM', dstSRS='EPSG:4326',
        outputBounds=(grid['xmin'], grid['ymin'], grid['xmax'], grid['ymax']),
        width=grid['width'], height=grid['height'], resampleAlg=alg,
        errorThreshold=0.005,       # transformer error <= 0.005 px (default 0.125 shifts ~7% of nearest picks)
        multithread=threads > 1, warpOptions=[f'NUM_THREADS={threads}'], warpMemoryLimit=256, **extra))
    src_ds = None
    band = mem.GetRasterBand(1)
    nod = band.GetNoDataValue()
    arr = band.ReadAsArray()
    if quantum and arr.dtype.kind == 'f':
        arr = quantize(arr, quantum, nod)
        band.WriteArray(arr)
    tmp = f'{dst}.part'
    gdal.Translate(tmp, mem, options=gdal.TranslateOptions(
        format='GTiff', creationOptions=creation_options(band.DataType, threads)))
    mem = None
    os.replace(tmp, dst)
    return arr, nod


def read_band(path, max_px=None):
    """Band as array (+ nodata); with max_px, a nearest-neighbour preview of at most max_px per side."""
    ds = gdal.Open(str(path))
    b = ds.GetRasterBand(1)
    nx, ny = ds.RasterXSize, ds.RasterYSize
    if max_px and max(nx, ny) > max_px:
        s = max(nx, ny) / max_px
        return b.ReadAsArray(buf_xsize=max(1, int(nx / s)), buf_ysize=max(1, int(ny / s))), b.GetNoDataValue()
    return b.ReadAsArray(), b.GetNoDataValue()


def grid_matches(path, grid):
    """True if path is a finished GeoTIFF on exactly this grid (used to resume)."""
    if not os.path.isfile(path):
        return False
    try:
        ds = gdal.Open(str(path))
        gt = ds.GetGeoTransform()
        return (ds.RasterXSize == grid['width'] and ds.RasterYSize == grid['height']
                and abs(gt[0] - grid['xmin']) < 1e-3 * grid['xres']
                and abs(gt[3] - grid['ymax']) < 1e-3 * grid['yres']
                and abs(gt[1] - grid['xres']) < 1e-6 * grid['xres']
                and abs(-gt[5] - grid['yres']) < 1e-6 * grid['yres'])
    except Exception:
        return False


def missing_layers(task):
    out = Path(task['out_dir'])
    return [l for l, _ in task['layers'] if not grid_matches(out / f"{task['name']}_{l}.tif", task['grid'])]


def pair_job(task):
    """Clip + reproject the per-pair layers of one interferogram, then draw its quicklook."""
    name, out, grid = task['name'], Path(task['out_dir']), task['grid']
    try:
        out.mkdir(parents=True, exist_ok=True)
        arrays, written = {}, 0
        for layer, src in task['layers']:
            dst = out / f'{name}_{layer}.tif'
            if not task['overwrite'] and grid_matches(dst, grid):
                continue
            arr, nod = warp_layer(src, dst, grid, task['alg'][layer], layer,
                                  task['quantum'].get(layer), task['threads'])
            written += 1
            if layer in ('unw_phase', 'corr'):
                arrays[layer] = (arr, nod)
        png = out / f'{name}_quicklook.png'
        if task['png'] and (written or not png.exists()):
            for layer in ('unw_phase', 'corr'):
                f = out / f'{name}_{layer}.tif'
                if layer not in arrays and f.exists():
                    arrays[layer] = read_band(f)
            quicklook_pair(png, arrays, grid, task['title'])
        return {'name': name, 'label': task['label'], 'error': None, 'written': written}
    except Exception as e:
        return {'name': name, 'label': task['label'], 'error': f'{type(e).__name__}: {e}'}


# ---------------------------------------------------------------------------
# Quicklooks (matplotlib, optional)
# ---------------------------------------------------------------------------

def _pyplot():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    return plt


def save_png(fig, path, dpi=110):
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=dpi)
    tmp = f'{path}.part'
    try:                                   # drop the unused alpha channel, recompress losslessly
        from PIL import Image
        buf.seek(0)
        Image.open(buf).convert('RGB').save(tmp, format='PNG', optimize=True)
    except Exception:
        Path(tmp).write_bytes(buf.getvalue())
    os.replace(tmp, path)                  # atomic: an interrupted run never leaves a broken PNG


def plot_panels(png, panels, grid, suptitle, ncol=None):
    plt = _pyplot()
    lat0 = 0.5 * (grid['ymin'] + grid['ymax'])
    aspect = 1.0 / math.cos(math.radians(lat0))
    extent = (grid['xmin'], grid['xmax'], grid['ymin'], grid['ymax'])
    h_over_w = (grid['ymax'] - grid['ymin']) * aspect / (grid['xmax'] - grid['xmin'])
    n = len(panels)
    ncol = ncol or min(n, 3)
    nrow = math.ceil(n / ncol)
    pw = 4.0
    ph = min(max(pw * h_over_w, 2.2), 6.0)
    fig, axes = plt.subplots(nrow, ncol, figsize=(pw * ncol + 0.8, ph * nrow + 0.9),
                             squeeze=False, constrained_layout=True)
    for ax, p in zip(axes.flat, panels):
        a = p['data'].astype(np.float32)
        bad = ~np.isfinite(a)
        if p.get('nodata') is not None:
            bad |= a == p['nodata']
        a[bad] = np.nan
        step = max(1, math.ceil(max(a.shape) / 700))
        if step > 1 and p.get('categorical'):
            a = a[::step, ::step]
        elif step > 1:                                 # block mean: no aliasing of noisy phase
            ny, nx = a.shape[0] // step * step, a.shape[1] // step * step
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                a = np.nanmean(a[:ny, :nx].reshape(ny // step, step, nx // step, step), axis=(1, 3))
        vmin, vmax = p.get('vmin'), p.get('vmax')
        if np.isfinite(a).any():
            if p.get('scale') == 'sym':
                a -= np.nanmedian(a)
                lim = float(np.nanpercentile(np.abs(a), 98)) or 1.0
                vmin, vmax = -lim, lim
            elif p.get('scale') == 'pct':
                vmin, vmax = (float(v) for v in np.nanpercentile(a, [2, 98]))
        im = ax.imshow(a, extent=extent, cmap=p['cmap'], vmin=vmin, vmax=vmax, interpolation='nearest')
        ax.set_aspect(aspect)
        ax.set_title(p['title'], fontsize=9.5)
        ax.tick_params(labelsize=7)
        cb = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.02)
        if p.get('ticks'):
            cb.set_ticks(p['ticks'])
            cb.set_ticklabels(p['ticklabels'])
        cb.ax.tick_params(labelsize=7)
        if p.get('units'):
            cb.set_label(p['units'], fontsize=8)
    for ax in list(axes.flat)[n:]:
        ax.set_axis_off()
    fig.suptitle(suptitle, fontsize=10)
    save_png(fig, png)
    plt.close(fig)


def quicklook_pair(png, arrays, grid, title):
    panels = []
    if 'unw_phase' in arrays:
        a, nod = arrays['unw_phase']
        panels.append(dict(data=a, nodata=0 if nod is None else nod, cmap='RdBu_r', scale='sym',
                           title='Unwrapped phase (median removed)', units='rad'))
    if 'corr' in arrays:
        a, nod = arrays['corr']
        panels.append(dict(data=a, nodata=0 if nod is None else nod, cmap='gray', vmin=0, vmax=1,
                           title='Coherence', units=''))
    if panels:
        plot_panels(png, panels, grid, title, ncol=2)


GEOM_TITLE = {
    'dem':         'DEM',
    'lv_theta':    'Look vector elevation θ',
    'lv_phi':      'Look vector orientation φ (from east)',
    'inc_map':     'Local incidence angle',
    'inc_map_ell': 'Ellipsoid incidence angle',
    'water_mask':  'Water mask',
}


def quicklook_geometry(png, layers, grid, title):
    plt = _pyplot()
    from matplotlib.colors import LinearSegmentedColormap, ListedColormap
    land = LinearSegmentedColormap.from_list('terrain_land', plt.get_cmap('terrain')(np.linspace(0.22, 0.95, 256)))
    panels = []
    for layer, (a, nod) in layers.items():
        p = dict(data=a, nodata=nod, title=GEOM_TITLE[layer], cmap='viridis', scale='pct', units='')
        if layer == 'dem':
            p.update(cmap=land, units='m')
        elif layer == 'water_mask':
            p.update(cmap=ListedColormap(['#2b6ca3', '#e8e8e2']), scale=None, vmin=-0.5, vmax=1.5,
                     ticks=[0, 1], ticklabels=['water', 'land'], categorical=True)
        else:                                   # angles: exact 0 only occurs outside the swath
            bad = ~np.isfinite(a) | (a == 0)
            if nod is not None and np.isfinite(nod):
                bad |= a == nod
            a = a.astype(np.float32)
            v = a[~bad]
            if v.size and np.abs(v).max() <= 2 * np.pi + 1e-3:          # radians -> degrees for display
                a = np.degrees(a)
                p['units'] = '°'
            a[bad] = np.nan
            p.update(data=a, nodata=None)
        panels.append(p)
    if panels:
        plot_panels(png, panels, grid, title)


def plot_coverage(png, fps, common, grid, aoi, area):
    plt = _pyplot()
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    fig, ax = plt.subplots(figsize=(7.6, 6.6), constrained_layout=True)
    for _, g in fps:
        for xs, ys in exterior_rings(g):
            ax.plot(xs, ys, color='#8c8c8c', lw=0.6, alpha=0.55)
    for xs, ys in exterior_rings(common):
        ax.fill(xs, ys, color='#4292c6', alpha=0.30, lw=0)
        ax.plot(xs, ys, color='#08519c', lw=1.8)
    gx = [grid['xmin'], grid['xmax'], grid['xmax'], grid['xmin'], grid['xmin']]
    gy = [grid['ymin'], grid['ymin'], grid['ymax'], grid['ymax'], grid['ymin']]
    ax.plot(gx, gy, color='#d7301f', lw=1.5, ls='--')
    handles = [Line2D([], [], color='#8c8c8c', lw=0.9, label=f'Footprint of each interferogram ({len(fps)})'),
               Patch(facecolor='#4292c6', alpha=0.45, edgecolor='#08519c', label=f'Covered by all ({area:,.0f} km²)'),
               Line2D([], [], color='#d7301f', ls='--', lw=1.5, label='Clip extent of the outputs')]
    if aoi is not None:
        for xs, ys in exterior_rings(aoi):
            ax.plot(xs, ys, color='#238b45', lw=1.4, ls=':')
        handles.append(Line2D([], [], color='#238b45', ls=':', lw=1.4, label='AOI (--bbox)'))
    envs = [g.GetEnvelope() for _, g in fps]
    x0, x1 = min(e[0] for e in envs), max(e[1] for e in envs)
    y0, y1 = min(e[2] for e in envs), max(e[3] for e in envs)
    mx, my = 0.04 * (x1 - x0), 0.04 * (y1 - y0)
    ax.set_xlim(x0 - mx, x1 + mx)
    ax.set_ylim(y0 - my, y1 + my)
    ax.set_aspect(1.0 / math.cos(math.radians(0.5 * (y0 + y1))))
    ax.set_xlabel('Longitude (°)')
    ax.set_ylabel('Latitude (°)')
    ax.grid(color='0.88', lw=0.5)
    ax.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, -0.09), ncol=2,
              fontsize=8, frameon=False)
    ax.set_title('Common coverage of the HyP3 stack', fontsize=11)
    save_png(fig, png)
    plt.close(fig)


# ---------------------------------------------------------------------------
# KML
# ---------------------------------------------------------------------------

def write_kml(path, common, grid, aoi, fps, area, n):
    def lon180(x):
        return x - 360.0 if x > 180.0 else x

    def coords(geom):
        out = []
        for xs, ys in exterior_rings(geom):
            pts = list(zip(xs, ys))
            if sum(x0 * y1 - x1 * y0 for (x0, y0), (x1, y1) in zip(pts, pts[1:])) < 0:
                pts.reverse()                                   # KML wants counter-clockwise rings
            out.append(' '.join(f'{lon180(x):.6f},{y:.6f},0' for x, y in pts))
        return out

    def placemark(name, desc, style, geom, visible=1):
        polys = [f'<Polygon><tessellate>1</tessellate><outerBoundaryIs><LinearRing><coordinates>{c}'
                 f'</coordinates></LinearRing></outerBoundaryIs></Polygon>' for c in coords(geom)]
        body = polys[0] if len(polys) == 1 else f'<MultiGeometry>{"".join(polys)}</MultiGeometry>'
        return (f'  <Placemark><name>{escape(name)}</name><visibility>{visible}</visibility>'
                f'<description>{escape(desc)}</description><styleUrl>#{style}</styleUrl>{body}</Placemark>\n')

    w, e, s, nn = grid['xmin'], grid['xmax'], grid['ymin'], grid['ymax']
    m_lon, m_lat = m_per_deg(0.5 * (s + nn))
    view_range = 2.2 * max((e - w) * m_lon, (nn - s) * m_lat)
    clip = rect(w, s, e, nn)
    kml = ['<?xml version="1.0" encoding="UTF-8"?>\n<kml xmlns="http://www.opengis.net/kml/2.2">\n<Document>\n',
           f'  <name>{escape(Path(path).parent.name)} coverage</name>\n',
           f'  <LookAt><longitude>{lon180(0.5 * (w + e)):.6f}</longitude><latitude>{0.5 * (s + nn):.6f}</latitude>'
           f'<altitude>0</altitude><heading>0</heading><tilt>0</tilt><range>{view_range:.0f}</range></LookAt>\n',
           '  <Style id="common"><LineStyle><color>ff00d7ff</color><width>3</width></LineStyle>'
           '<PolyStyle><color>5500d7ff</color></PolyStyle></Style>\n',
           '  <Style id="clip"><LineStyle><color>ff1f30d7</color><width>2</width></LineStyle>'
           '<PolyStyle><fill>0</fill></PolyStyle></Style>\n',
           '  <Style id="aoi"><LineStyle><color>ff458b23</color><width>2</width></LineStyle>'
           '<PolyStyle><fill>0</fill></PolyStyle></Style>\n',
           '  <Style id="fp"><LineStyle><color>b3ffffff</color><width>1</width></LineStyle>'
           '<PolyStyle><fill>0</fill></PolyStyle></Style>\n',
           placemark(f'Covered by all {n} interferograms',
                     f'Area with valid unwrapped phase in every interferogram: {area:,.0f} km2', 'common', common),
           placemark('Clip extent (output rasters)',
                     f'W {lon180(w):.6f}  S {s:.6f}  E {lon180(e):.6f}  N {nn:.6f}  |  '
                     f'{grid["width"]} x {grid["height"]} px, EPSG:4326', 'clip', clip)]
    if aoi is not None:
        kml.append(placemark('AOI (--bbox)', 'User box', 'aoi', aoi))
    kml.append('  <Folder><name>Footprint of each interferogram</name><visibility>0</visibility>\n')
    kml += [placemark(name, 'valid unwrapped phase', 'fp', g, visible=0) for name, g in fps]
    kml.append('  </Folder>\n</Document>\n</kml>\n')
    Path(path).write_text(''.join(kml), encoding='utf-8')


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

EXAMPLES = """
examples:
  python cut_hyp3.py                                  hyp3/ -> hyp3_cut_WGS84/
  python cut_hyp3.py --dry-run                        only coverage.kml / coverage.png
  python cut_hyp3.py --bbox 10.00 45.00 10.50 45.40     crop to an AOI inside the common area
  python cut_hyp3.py -i hyp3_desc --like hyp3_asc_cut_WGS84/geometry/<name>_dem.tif
                                                      same pixels as the ascending stack
"""


def parse_args():
    ap = argparse.ArgumentParser(
        description='Clip a HyP3 InSAR stack to the area covered by all interferograms, '
                    'reproject to WGS84 (EPSG:4326) and keep only the needed files.',
        epilog=EXAMPLES, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('-i', '--input', default='hyp3',
                    help='folder with HyP3 products: unzipped folders and/or .zip files [hyp3]')
    ap.add_argument('-o', '--output', help=f'output folder [<input>{OUT_SUFFIX}, next to the input]')
    ap.add_argument('--bbox', nargs=4, type=float, metavar=('W', 'S', 'E', 'N'),
                    help='also crop to this lon/lat box (degrees)')
    ap.add_argument('--like', metavar='TIF',
                    help='use the exact grid (pixel size + alignment) of an existing EPSG:4326 GeoTIFF, '
                         'e.g. from the other orbit direction, for decomposition')
    ap.add_argument('--pixel-m', type=float, help='output pixel size in metres [native HyP3 spacing]')
    ap.add_argument('--extra', nargs='+', choices=EXTRA_LAYERS, default=[],
                    help='also keep these per-pair layers')
    ap.add_argument('--exclude', nargs='+', default=[], metavar='PATTERN',
                    help='leave out products whose name matches, e.g. "*20210105*"')
    ap.add_argument('--quantize', action='store_true',
                    help='round phase to 2^-10 rad and coherence to 2^-8 for smaller files')
    ap.add_argument('--workers', type=int, default=min(4, os.cpu_count() or 1),
                    help='parallel processes [%(default)s]')
    ap.add_argument('--no-png', action='store_true', help='do not draw PNG quicklooks')
    ap.add_argument('--overwrite', action='store_true', help='redo files that already exist on the same grid')
    ap.add_argument('--dry-run', action='store_true',
                    help='only compute the common coverage and write KML/PNG/summary (no rasters)')
    return ap.parse_args()


def resolve_dirs(args):
    in_dir = Path(args.input).expanduser()
    if not in_dir.is_dir() and not in_dir.is_absolute():
        alt = Path(__file__).resolve().parent / args.input        # hyp3/ next to the script
        if alt.is_dir():
            in_dir = alt
    in_dir = in_dir.resolve()
    if not in_dir.is_dir():
        die(f'input folder not found: {in_dir}')
    out_dir = (Path(args.output).expanduser().resolve() if args.output
               else in_dir.parent / f'{in_dir.name}{OUT_SUFFIX}')
    if out_dir == in_dir or in_dir in out_dir.parents:
        die('the output folder must not be inside the input folder')
    return in_dir, out_dir


def write_bytes_if_changed(path, data):
    if not (path.is_file() and path.read_bytes() == data):
        path.write_bytes(data)


def main():
    args = parse_args()
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(line_buffering=True, errors='replace')
        except Exception:
            pass
    t_run = time.time()
    in_dir, out_dir = resolve_dirs(args)
    workers = max(1, args.workers)
    threads = max(1, (os.cpu_count() or 1) // workers)
    per_pair = list(PAIR_LAYERS) + [l for l in EXTRA_LAYERS if l in args.extra]
    have_mpl = importlib.util.find_spec('matplotlib') is not None
    make_png = have_mpl and not args.no_png

    rule = ('═' if UTF8 else '=') * 76
    info(rule)
    info(f' HyP3 stack  ->  common coverage + WGS84 (EPSG:4326)              cut_hyp3.py {VERSION}')
    info(rule)
    info(f' input    {in_dir}')
    info(f' output   {out_dir}' + ('    [dry run: no rasters]' if args.dry_run else ''))
    info(f' keep     per pair: {", ".join(per_pair)} + .txt  |  once: {", ".join(STATIC_LAYERS)}')
    if args.quantize:
        info(' quantize phase 2^-10 rad, coherence 2^-8')
    if not have_mpl and not args.no_png:
        info(' note     matplotlib not found: PNG quicklooks are skipped')

    # 1 -- scan ------------------------------------------------------------
    stage(1, f'Scanning {in_dir.name}/')
    products, excluded = discover(in_dir, args.exclude)
    if excluded:
        info(f'  left out by --exclude: {len(excluded)}')
    if not products:
        die(f'no HyP3 products (*{UNW}) found in {in_dir}')
    products, dups = drop_duplicate_pairs(products)
    for kept, skipped in dups:
        warn(f'duplicate pair {skipped.label}: keeping {kept.name}, leaving out {skipped.name}')
    n_zip = sum(p.kind == 'zip' for p in products)
    info(f'  {len(products)} interferograms  ({len(products) - n_zip} folders, {n_zip} zip files read in place)')
    dates = sorted(d for p in products for d in (p.date1, p.date2) if d)
    if dates:
        info(f'  dates {fmt_date(dates[0])} ... {fmt_date(dates[-1])}')
    directions, paths = track_info(products)
    if len(directions) > 1:
        die(f'the folder mixes {" and ".join(directions)} products: put each track in its own folder')
    if len(paths) > 1:
        die(f'the folder mixes relative orbits {", ".join(sorted(paths))}: put each track in its own folder')
    if directions:
        info(f'  pass direction {directions[0]}' + (f', relative orbit {next(iter(paths))}' if paths else ''))
    counts = Counter(l for p in products for l in p.files)
    info('  layers found: ' + ', '.join(f'{l} {counts[l]}' for l in KNOWN_LAYERS if counts[l]))

    # 2 -- footprints, common coverage, grid ---------------------------------
    stage(2, f'Valid-data footprints (unw_phase sampled every ~{FOOTPRINT_STEP_M:.0f} m)')
    jobs = [(p.name, p.label, p.files['unw_phase']) for p in products]
    res = {r['name']: r for r in run_parallel(footprint_job, jobs, workers, every=max(1, len(jobs) // 20))}
    unusable = [p for p in products if res[p.name]['error']]
    for p in unusable:
        warn(f'{p.name}: {res[p.name]["error"]} -> left out')
    products = [p for p in products if not res[p.name]['error']]
    if not products:
        die('no product has a usable unw_phase layer')
    fps = [(p.name, ogr.CreateGeometryFromWkt(res[p.name]['wkt'])) for p in products]
    use360 = needs_360(fps)
    if use360:
        fps = [(name, shift_lon(g)) for name, g in fps]
        info('  footprints cross 180°: longitudes are written as 0...360°')
    pixels = sorted({round(res[p.name]['pixel_m'], 3) for p in products})
    native_m = pixels[-1]
    if len(pixels) > 1:
        warn(f'mixed pixel spacing {pixels} m: using {native_m:g} m')
    crs_set = sorted({res[p.name]['crs'] for p in products})
    info(f'  source: {"; ".join(crs_set)}, {native_m:g} m pixels')

    common, prefix, breaker = intersect_all(fps)
    if common is None:
        die(f'no area is covered by all products (the overlap vanishes at {breaker}). '
            'Check that they come from the same track/frame, or leave some out with --exclude.')
    area = area_km2(common)
    info(f'  covered by all     {area:,.0f} km²  ({len(products)} interferograms)')
    for gain, i in limiting_products(fps, prefix, common.GetArea())[:5]:
        p = products[i]
        pattern = f'*{p.date1}*{p.date2}*' if p.date1 else p.name
        warn(f'{p.label} shrinks the common area: without it, +{gain:.0%}   (--exclude "{pattern}")')

    region, aoi = common, None
    if args.bbox:
        aoi = rect(*normalize_bbox(args.bbox, use360))
        region = common.Intersection(aoi)
        if region is None or region.IsEmpty() or region.GetArea() <= 0:
            die('--bbox does not overlap the area covered by all interferograms '
                '(run with --dry-run and no --bbox to see coverage.kml)')
    minx, maxx, miny, maxy = region.GetEnvelope()
    like = read_like(args.like) if args.like else None
    if like and args.pixel_m:
        warn('--pixel-m is ignored because --like fixes the grid')
    grid = make_grid(minx, miny, maxx, maxy, args.pixel_m or native_m, like)
    m_lon, m_lat = m_per_deg(0.5 * (grid['ymin'] + grid['ymax']))
    px_x, px_y = grid['xres'] * m_lon, grid['yres'] * m_lat
    coarsen = min(px_x, px_y) > 1.5 * native_m
    alg = {l: RESAMPLING[l][1 if coarsen else 0] for l in KNOWN_LAYERS}
    info(f'  clip extent        W {grid["xmin"]:.5f}  S {grid["ymin"]:.5f}  '
         f'E {grid["xmax"]:.5f}  N {grid["ymax"]:.5f}   '
         f'({(grid["xmax"] - grid["xmin"]) * m_lon / 1e3:.1f} × {(grid["ymax"] - grid["ymin"]) * m_lat / 1e3:.1f} km)')
    info(f'  output grid        {grid["width"]:,} × {grid["height"]:,} px, '
         f'{grid["xres"]:.9f}° × {grid["yres"]:.9f}° (≈ {px_x:.1f} × {px_y:.1f} m), '
         + (f'aligned to {Path(args.like).name}' if like else 'aligned to the k·Δ lattice'))
    # static layers: from the product whose raster covers the clip extent best (earliest on ties)
    clip_rect = rect(grid['xmin'], grid['ymin'], grid['xmax'], grid['ymax'])
    cover = {}
    for p in products:
        ext = ogr.CreateGeometryFromWkt(res[p.name]['extent_wkt'])
        ext = shift_lon(ext) if use360 else ext
        cover[p.name] = ext.Intersection(clip_rect).GetArea() / clip_rect.GetArea()
    static_src = {}
    for layer in STATIC_LAYERS:
        cands = [(round(cover[p.name], 4), -i, p) for i, p in enumerate(products) if layer in p.files]
        if cands:
            static_src[layer] = max(cands, key=lambda c: c[:2])[2]

    out_dir.mkdir(parents=True, exist_ok=True)
    write_kml(out_dir / 'coverage.kml', common, grid, aoi, fps, area, len(products))
    if make_png:
        plot_coverage(out_dir / 'coverage.png', fps, common, grid, aoi, area)
    info('  written            coverage.kml' + (', coverage.png' if make_png else ''))

    summary = {
        'created': datetime.now().isoformat(timespec='seconds'),
        'tool': f'cut_hyp3.py {VERSION}',
        'command': ' '.join(sys.argv),
        'input_dir': str(in_dir),
        'grid': {'crs': 'EPSG:4326', 'west': grid['xmin'], 'south': grid['ymin'], 'east': grid['xmax'],
                 'north': grid['ymax'], 'width': grid['width'], 'height': grid['height'],
                 'xres_deg': grid['xres'], 'yres_deg': grid['yres'],
                 'pixel_m_approx': [round(px_x, 2), round(px_y, 2)],
                 'lattice_origin': grid['lattice_origin'],
                 'aligned_to': str(Path(args.like).resolve()) if like else 'k*res lattice',
                 'longitudes': '0..360' if use360 else '-180..180'},
        'common_coverage': {'area_km2': round(area, 1), 'n_interferograms': len(products),
                            'wkt': common.ExportToWkt()},
        'aoi_bbox': args.bbox,
        'pass_direction': directions[0] if directions else None,
        'source_crs': crs_set,
        'native_pixel_m': native_m,
        'layers_per_pair': per_pair,
        'resampling': {l: alg[l] for l in per_pair + list(STATIC_LAYERS)},
        'quantize': {l: QUANTUM[l] for l in per_pair if l in QUANTUM} if args.quantize else None,
        'geometry_from': {l: p.name for l, p in static_src.items()},
        'products': [{'name': p.name, 'date1': p.date1, 'date2': p.date2,
                      'dt_days': ((datetime.strptime(p.date2, '%Y%m%d') -
                                   datetime.strptime(p.date1, '%Y%m%d')).days if p.date1 else None),
                      'bperp_m': meta_float(p, 'Baseline'), 'source': p.kind} for p in products],
        'excluded': excluded,
        'duplicates_left_out': [s.name for _, s in dups],
        'unusable': [p.name for p in unusable],
    }

    def write_summary(extra=None):
        summary.update(extra or {})
        (out_dir / 'cut_summary.json').write_text(json.dumps(summary, indent=1), encoding='utf-8')

    if args.dry_run:
        write_summary({'dry_run': True})
        info(f'\nDry run finished in {hms(time.time() - t_run)}. Check coverage.kml / coverage.png, '
             f'then run again without --dry-run.')
        return

    # 3 -- interferograms ----------------------------------------------------
    stage(3, f'Interferograms -> {out_dir.name}/<product>/')
    for f in out_dir.rglob('*.part'):
        f.unlink(missing_ok=True)
    known = {p.name for p in products} | {'geometry'}
    stale = sorted(d.name for d in out_dir.iterdir() if d.is_dir() and d.name not in known)
    if stale:
        warn(f'{len(stale)} folder(s) in the output are not part of this stack (older run or excluded): '
             f'{", ".join(stale[:3])}{" ..." if len(stale) > 3 else ""}')
    quantum = {l: QUANTUM[l] for l in per_pair if l in QUANTUM} if args.quantize else {}
    tasks = []
    for p in products:
        d = out_dir / p.name
        d.mkdir(exist_ok=True)
        if p.meta_bytes:
            write_bytes_if_changed(d / f'{p.name}.txt', p.meta_bytes)
        parts = []
        if p.date1:
            d1, d2 = datetime.strptime(p.date1, '%Y%m%d'), datetime.strptime(p.date2, '%Y%m%d')
            parts += [f'{d1:%Y-%m-%d}  →  {d2:%Y-%m-%d}', f'{(d2 - d1).days} days']
        bperp = meta_float(p, 'Baseline')
        if bperp is not None:
            parts.append(f'Bperp {bperp:.0f} m')
        tasks.append({'name': p.name, 'label': p.label, 'out_dir': str(d), 'grid': grid,
                      'layers': [(l, p.files[l]) for l in per_pair if l in p.files],
                      'alg': alg, 'quantum': quantum, 'threads': threads,
                      'overwrite': args.overwrite, 'png': make_png,
                      'title': p.name + ('\n' + '   ·   '.join(parts) if parts else '')})
    todo, raw = [], 0
    for t in tasks:
        miss = [l for l, _ in t['layers']] if args.overwrite else missing_layers(t)
        png_missing = make_png and not (Path(t['out_dir']) / f"{t['name']}_quicklook.png").exists()
        if miss or png_missing:
            todo.append(t)
            raw += sum(grid['width'] * grid['height'] * (1 if l == 'conncomp' else 4) for l in miss)
    free = shutil.disk_usage(out_dir).free
    info(f'  to process {len(todo)} of {len(tasks)} (already done on this grid: {len(tasks) - len(todo)}), '
         f'{workers} worker(s) × {threads} thread(s)')
    info(f'  uncompressed size ≤ {size_str(raw)}, free disk {size_str(free)}')
    if raw > free:
        warn('free disk space may not be enough (compression usually saves 30-60 %)')
    results = run_parallel(pair_job, todo, workers, every=1)
    failed = [r for r in results if r['error']]

    # 4 -- geometry, once ----------------------------------------------------
    stage(4, f'Geometry, stored once -> {out_dir.name}/geometry/')
    gdir = out_dir / 'geometry'
    gdir.mkdir(exist_ok=True)
    if not static_src:
        warn('no static layers in the products (request include_dem / include_look_vectors / '
             'include_inc_map in HyP3 if you need them)')
    geo_files = {}
    for layer, p in static_src.items():
        t0 = time.time()
        dst = gdir / f'{p.name}_{layer}.tif'
        for old in gdir.glob(f'*_{layer}.tif'):        # older copy taken from another product
            if old != dst:
                old.unlink()
        try:
            if not args.overwrite and grid_matches(dst, grid):
                status = 'already done'
            else:
                warp_layer(p.files[layer], dst, grid, alg[layer], layer, None, os.cpu_count() or 1)
                status = 'ok'
            geo_files[layer] = dst
            if p.meta_bytes:
                write_bytes_if_changed(gdir / f'{p.name}.txt', p.meta_bytes)
        except Exception as e:
            status = 'FAIL'
            failed.append({'name': f'geometry/{layer}', 'label': layer, 'error': f'{type(e).__name__}: {e}'})
        info(f'  {layer:<12} from {p.label:<17} (covers {cover[p.name]:.0%} of the clip extent)  '
             f'{status:<12} {time.time() - t0:5.1f} s')
    used = {p.name for p in static_src.values()}
    for t in gdir.glob('*.txt'):
        if t.stem not in used:
            t.unlink()
    if make_png and geo_files:
        ref = next(iter(static_src.values()))
        quicklook_geometry(gdir / 'geometry_quicklook.png',
                           {l: read_band(f, max_px=1400) for l, f in geo_files.items()}, grid,
                           f'Geometry of the stack (from {ref.name})')

    # 5 -- summary -----------------------------------------------------------
    stage(5, 'Summary')
    out_size, in_size = folder_size(out_dir), folder_size(in_dir)
    info(f'  output size        {size_str(out_size)}'
         + (f'   (input folder {size_str(in_size)}; output = {out_size / in_size:.1%} of it)' if in_size else ''))
    info(f'  interferograms     {len(tasks) - sum(1 for r in failed if r["name"] in known)} of {len(tasks)} complete')
    info(f'  geometry           {", ".join(static_src) or "none"}')
    write_summary({'failed': [{'name': r['name'], 'error': r['error']} for r in failed]})
    info('  files              coverage.kml, ' + ('coverage.png, ' if make_png else '') + 'cut_summary.json')
    if failed:
        for r in failed:
            warn(f'{r["label"]}: {r["error"]}')
        info('  Run the same command again to retry only what is missing.')
    info(f'  finished in {hms(time.time() - t_run)}')


if __name__ == '__main__':
    try:
        main()
    except KeyboardInterrupt:
        print('\nInterrupted. Run the same command again to continue where it stopped.',
              file=sys.stderr, flush=True)
        sys.exit(130)
