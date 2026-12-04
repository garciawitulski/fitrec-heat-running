"""Outcome-blind nominal-grid land-mask lookup and bounded coastal diagnostics.

Coordinates denote nominal ERA5-Land regular-grid centres, not exact workout
locations. Distances are spherical great-circle approximations (IUGG mean Earth
radius 6371.0088 km), not ellipsoidal survey distances. No weather is acquired.
"""
from __future__ import annotations

from functools import lru_cache
import json
import numpy as np
import pandas as pd
import xarray as xr

from project_io import output_path, sha256

MASK_PROVENANCE = 'data/external/era5_land_mask/acquisition_provenance.json'
GRID_TOLERANCE_DEGREES = 0.0001
EARTH_MEAN_RADIUS_KM = 6371.0088


def wrap_longitude(value):
    """Canonical half-open [-180, 180) longitude, retaining array shape."""
    value = np.asarray(value, dtype=float)
    if not np.isfinite(value).all():
        raise ValueError('Longitude must be finite')
    return (value + 180.0) % 360.0 - 180.0


def haversine_km(latitude_a, longitude_a, latitude_b, longitude_b):
    """Broadcasted spherical great-circle distance with antimeridian wrapping."""
    la, loa, lb, lob = np.broadcast_arrays(*[
        np.asarray(v, dtype=float) for v in
        (latitude_a, longitude_a, latitude_b, longitude_b)])
    if not all(np.isfinite(v).all() for v in (la, loa, lb, lob)):
        raise ValueError('Distance coordinates must be finite')
    if (np.abs(la) > 90).any() or (np.abs(lb) > 90).any():
        raise ValueError('Latitude outside geographic bounds')
    dlat = np.deg2rad(lb - la)
    dlon = np.deg2rad(wrap_longitude(lob - loa))
    a = np.sin(dlat / 2)**2 + np.cos(np.deg2rad(la)) * np.cos(np.deg2rad(lb)) * np.sin(dlon / 2)**2
    return 2 * EARTH_MEAN_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


class LandMask:
    """Continuous regular 0.1 degree mask with exact nominal-grid matching.

    `lookup(lat, lon)` broadcasts vectors or returns a scalar. It refuses off-grid
    coordinates rather than silently snapping. `provenance` identifies source.
    """

    def __init__(self, latitude, longitude, values, provenance=None):
        self.latitude = np.asarray(latitude, dtype=float)
        self.longitude = np.asarray(longitude, dtype=float)
        self.values = np.asarray(values, dtype=float)
        self.provenance = {} if provenance is None else dict(provenance)
        if (self.latitude.ndim != 1 or self.longitude.ndim != 1
                or self.values.shape != (len(self.latitude), len(self.longitude))):
            raise ValueError('Mask grid dimensions are inconsistent')
        if not np.isfinite(self.latitude).all() or not np.isfinite(self.longitude).all():
            raise ValueError('Mask coordinate axis is not finite')
        if np.abs(self.latitude).max() > 90:
            raise ValueError('Mask latitude outside geographic bounds')
        self._lat_indices = np.rint(self.latitude * 10).astype(int)
        self._lon_indices = np.rint(wrap_longitude(self.longitude) * 10).astype(int)
        if (np.max(np.abs(self.latitude - self._lat_indices/10)) > GRID_TOLERANCE_DEGREES
                or np.max(np.abs(wrap_longitude(self.longitude - self._lon_indices/10))) > GRID_TOLERANCE_DEGREES):
            raise ValueError('Mask axes are not nominal 0.1 degree centres')
        if len(set(self._lat_indices)) != len(self.latitude) or len(set(self._lon_indices)) != len(self.longitude):
            raise ValueError('Mask has duplicate nominal coordinates')
        finite = np.isfinite(self.values)
        if np.isinf(self.values).any() or ((self.values[finite] < 0) | (self.values[finite] > 1)).any():
            raise ValueError('Mask values must be fractions in zero to one or missing')
        self._lat_map = dict(zip(self._lat_indices.tolist(), range(len(self.latitude))))
        self._lon_map = dict(zip(self._lon_indices.tolist(), range(len(self.longitude))))

    def lookup(self, latitude, longitude):
        lat, lon = np.broadcast_arrays(np.asarray(latitude, dtype=float), np.asarray(longitude, dtype=float))
        if not np.isfinite(lat).all() or not np.isfinite(lon).all() or (np.abs(lat) > 90).any():
            raise ValueError('Invalid query coordinates')
        lon = wrap_longitude(lon)
        ilat = np.rint(lat * 10).astype(int)
        ilon = np.rint(lon * 10).astype(int)
        if ((np.abs(lat - ilat/10) > GRID_TOLERANCE_DEGREES).any()
                or (np.abs(wrap_longitude(lon - ilon/10)) > GRID_TOLERANCE_DEGREES).any()):
            raise ValueError('Mask lookup requires exact nominal-grid coordinates')
        try:
            rows = np.array([self._lat_map[int(i)] for i in ilat.ravel()])
            cols = np.array([self._lon_map[int(i)] for i in ilon.ravel()])
        except KeyError as exc:
            raise ValueError('Nominal cell is absent from mask grid') from exc
        result = self.values[rows, cols].reshape(lat.shape)
        return float(result) if result.ndim == 0 else result

    def neighbourhood(self, original_lat, original_lon, rounded_lat, rounded_lon, max_ring=2):
        return neighbourhood(original_lat, original_lon, rounded_lat, rounded_lon, max_ring, mask=self)


@lru_cache(maxsize=1)
def load_mask():
    """Checksum-verify the immutable official published mask once per process."""
    provenance = json.loads(output_path(MASK_PROVENANCE).read_text(encoding='utf-8'))
    path = output_path(provenance['path'])
    if not path.is_relative_to(output_path('data/external/era5_land_mask')) or sha256(path) != provenance['sha256']:
        raise ValueError('Official mask checksum or private containment failed')
    with xr.open_dataset(path, engine='netcdf4') as dataset:
        if 'lsm' not in dataset or dataset.lsm.attrs.get('units') != '(0 - 1)':
            raise ValueError('Official invariant land-sea fraction units missing')
        data = dataset.lsm.squeeze(drop=True)
        if set(data.dims) != {'latitude', 'longitude'}:
            raise ValueError('Unexpected invariant mask dimensions')
        mask = LandMask(data.latitude.values, data.longitude.values,
                        data.transpose('latitude', 'longitude').values, provenance)
    if len(mask.latitude) != 1801 or len(mask.longitude) != 3600:
        raise ValueError('Official global mask shape changed')
    return mask


def neighbourhood(original_lat, original_lon, rounded_lat, rounded_lon, max_ring=2, *, mask=None):
    """Return central/3x3/5x5 mask cells, bounded at poles and wrapping longitude.

    `ring` is Chebyshev grid-index radius. Distances and deltas always start at
    the original stored session GPS proxy (coordinate-wise median), not the rounded central cell. Invalid
    polar rows are omitted; no reflected or artificial pole neighbours are made.
    All cells, including marine and missing-mask cells, remain in this diagnostic.
    """
    if type(max_ring) is not int or max_ring not in (0, 1, 2):
        raise ValueError('Only central, 3x3, or 5x5 neighbourhoods are authorized')
    if not np.isfinite([original_lat, original_lon, rounded_lat, rounded_lon]).all():
        raise ValueError('Neighbourhood inputs must be finite')
    if abs(original_lat) > 90 or abs(rounded_lat) > 90 or abs(original_lon) > 180:
        raise ValueError('Original coordinates outside geographic bounds')
    grid = load_mask() if mask is None else mask
    grid.lookup(rounded_lat, rounded_lon)  # refuses implicit central snapping
    centre_i = int(round(rounded_lat * 10))
    centre_j = int(round(float(wrap_longitude(rounded_lon)) * 10))
    rows = []
    for di in range(-max_ring, max_ring + 1):
        candidate_lat = (centre_i + di) / 10
        if abs(candidate_lat) > 90:
            continue
        for dj in range(-max_ring, max_ring + 1):
            candidate_lon = float(wrap_longitude((centre_j + dj) / 10))
            value = grid.lookup(candidate_lat, candidate_lon)
            rows.append({'candidate_latitude': candidate_lat, 'candidate_longitude': candidate_lon,
                         'lsm': value, 'land_cell': bool(np.isfinite(value) and value > .5),
                         'ring': max(abs(di), abs(dj)),
                         'distance_km': float(haversine_km(original_lat, original_lon, candidate_lat, candidate_lon)),
                         'delta_latitude': candidate_lat - original_lat,
                         'wrapped_delta_longitude': float(wrap_longitude(candidate_lon - original_lon))})
    return pd.DataFrame(rows).sort_values(['ring', 'distance_km', 'candidate_latitude', 'candidate_longitude'], kind='stable').reset_index(drop=True)
