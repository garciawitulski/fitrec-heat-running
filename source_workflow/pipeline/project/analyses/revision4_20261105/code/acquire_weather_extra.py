"""Original extra-weather request constants and validation, extracted without historical CLI orchestration."""
from datetime import date, timedelta
import numpy as np

ROOT = "data/external/revision4_weather_extra"

SOURCE = "era5_land"

PHASE = "a3"

VARIABLES = ["total_precipitation", "surface_solar_radiation_downwards", "surface_thermal_radiation_downwards",
             "10m_u_component_of_wind", "10m_v_component_of_wind", "surface_pressure"]

SHORT = {"tp": "total_precipitation", "ssrd": "surface_solar_radiation_downwards",
         "strd": "surface_thermal_radiation_downwards", "u10": "10m_u_component_of_wind",
         "v10": "10m_v_component_of_wind", "sp": "surface_pressure"}

UNITS = {"tp": {"m"}, "ssrd": {"Jm**-2", "Jm-2", "J/m2", "J/m^2", "Jm^-2"}, "strd": {"Jm**-2", "Jm-2", "J/m2", "J/m^2", "Jm^-2"},
         "u10": {"ms**-1", "ms-1", "m/s", "ms^-1"}, "v10": {"ms**-1", "ms-1", "m/s", "ms^-1"}, "sp": {"Pa"}}

RANGES = {"tp": (-1e-6, 0.3), "ssrd": (-1000.0, 5.5e6), "strd": (-1000.0, 3.0e6), "u10": (-80.0, 80.0), "v10": (-80.0, 80.0),
          "sp": (3.0e4, 1.1e5)}

def validate_extra(files, entry):
    """Structure, coordinates and hourly UTC axis as in stage1c_full_acquire.validate; units and physical ranges of the
    six variables."""
    import xarray as xr
    start, end = date.fromisoformat(entry["start_date"]), date.fromisoformat(entry["end_date"])
    expected = np.arange(np.datetime64(start.isoformat(), "h"), np.datetime64((end + timedelta(days=1)).isoformat(), "h"))
    latitude, longitude = (float(x) for x in entry["cell_key"].split(","))
    values, units, point = {}, {}, None
    for path in files:
        with xr.open_dataset(path, engine="netcdf4", cache=False) as ds:
            name = next((x for x in ("valid_time", "time") if x in ds.coords), None)
            if name is None:
                raise ValueError("Missing time coordinate")
            times = np.asarray(ds[name].values).reshape(-1).astype("datetime64[h]")
            if len(np.unique(times)) != len(times):
                raise ValueError("Duplicate timestamps")
            if not np.array_equal(times, expected):
                raise ValueError("Hourly UTC axis differs from the requested window")
            coords = []
            for coord, target in (("latitude", latitude), ("longitude", longitude)):
                v = np.asarray(ds[coord].values).reshape(-1)
                if v.size != 1 or not np.isfinite(v[0]):
                    raise ValueError("Expected exactly one grid point")
                delta = abs(((float(v[0]) - target + 180) % 360) - 180) if coord == "longitude" else abs(float(v[0]) - target)
                if delta > 1e-3:
                    raise ValueError("Returned grid point differs from the requested cell")
                coords.append(float(v[0]))
            if point is not None and point != coords:
                raise ValueError("Variables returned at different points")
            point = coords
            for short, long in SHORT.items():
                key = next((x for x in (short, long) if x in ds.data_vars), None)
                if key is None:
                    continue
                if short in values:
                    raise ValueError("Duplicate weather variable")
                unit = str(ds[key].attrs.get("units", "")).replace(" ", "")
                if unit not in UNITS[short]:
                    raise ValueError(f"Unexpected units for {short}: {unit}")
                array = np.asarray(ds[key].values, dtype=float).reshape(-1)
                if array.size != expected.size:
                    raise ValueError("Variable length differs from the hourly axis")
                values[short], units[short] = array, unit
    if set(values) != set(SHORT):
        raise ValueError(f"Variables missing: {sorted(set(SHORT) - set(values))}")
    for short, array in values.items():
        if np.isinf(array).any():
            raise ValueError("Infinite values")
        low, high = RANGES[short]
        finite = array[np.isfinite(array)]
        if ((finite < low) | (finite > high)).any():
            raise ValueError(f"Physically implausible values for {short}")
    joint = int(np.logical_and.reduce([np.isfinite(a) for a in values.values()]).sum())
    return {"status": "PASS", "expected_hours": int(expected.size), "joint_finite_hours": joint, "units": units,
            "finite_hours": {k: int(np.isfinite(v).sum()) for k, v in values.items()},
            "provider_all_missing": joint == 0, "partially_missing": 0 < joint < expected.size}
