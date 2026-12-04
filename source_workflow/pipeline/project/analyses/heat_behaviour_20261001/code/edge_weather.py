"""Original missing local-day weather request rule, without sensitivity estimation."""
from datetime import datetime, timezone
import numpy as np
import derive

def required_dates(missing, index):
    """{cell: UTC dates} of every local-day hour not covered by the stored ERA5-Land windows."""
    required = {}
    for key, start, end in zip(missing.cell_10km, missing.day_start_utc, missing.day_end_utc):
        if not isinstance(key, str) or not np.isfinite(start) or not np.isfinite(end):
            continue
        hours = derive.day_hours(start, end)
        covered = np.zeros(len(hours), dtype=bool)
        for first, ts, _ in index.get(key, []):
            position = (hours - first) // 3600
            covered |= (position >= 0) & (position < len(ts))
        dates = {datetime.fromtimestamp(int(h), timezone.utc).date() for h in hours[~covered]}
        if dates:
            required.setdefault(key, set()).update(dates)
    return required
