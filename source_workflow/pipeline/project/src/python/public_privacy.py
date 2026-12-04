"""Public-output privacy policy (DEVIATIONS L030) and its automated scanner.

Private destinations (data/raw, data/external, data/interim, data/processed,
data/metadata/versions and any path containing 'private') may keep full
precision. Every other project file is public and must not carry values that
place a session or an exact grid cell: no latitude/longitude, no decimal
distances, no numeric land-sea fractions, no per-request digests or pseudonyms.
Assignment distances and land fractions are published only as the categories
below. ``project_io.write_text`` calls ``check_public`` for every public write.
"""
from __future__ import annotations

from html.parser import HTMLParser
import csv
import io
import json
import math
import re
from pathlib import PurePosixPath

DISTANCE_CATEGORIES = ("0-5 km", ">5-10 km", ">10-20 km", ">20 km")
LAND_CATEGORIES = ("water-dominant", "coastal/mixed", "land-dominant")
# Land-fraction bands: water-dominant lsm<=0.25; coastal/mixed 0.25<lsm<0.75;
# land-dominant lsm>=0.75. The predeclared exposure rule still uses lsm>0.5
# privately; public outputs report its outcome and rule-class labels only.
LAND_BOUNDS = (0.25, 0.75)
RULE_PARAMETERS = {0.5, 0.25, 0.75, 0.99}  # published thresholds and category bounds, not observed values
CONSTANTS_KM = {"6371.0088"}  # IUGG mean Earth radius used for great-circle distances

# Approved 2026-09-28: a published geographic or temporal category, including every
# cell of a cross table, must pool at least 10 distinct runners.
MIN_PUBLIC_RUNNERS = 10
SUPPRESSED_RUNNERS = "SUPPRESSED_MIN10_RUNNER_RULE"

PRIVATE_PREFIXES = ("data/raw/", "data/external/", "data/interim/", "data/processed/", "data/metadata/versions/", ".tmp/", ".backups/", ".vendor/")
PUBLIC_SUFFIXES = {".json", ".jsonl", ".csv", ".md", ".html", ".htm", ".txt", ".log", ".qmd", ".yaml", ".yml"}


class PublicPrivacyError(ValueError):
    pass


def distance_category(km):
    if km is None or not isinstance(km, (int, float)) or not math.isfinite(km):
        return None
    if km < 0:
        raise ValueError("Distance must be non-negative")
    return DISTANCE_CATEGORIES[0] if km <= 5 else DISTANCE_CATEGORIES[1] if km <= 10 else DISTANCE_CATEGORIES[2] if km <= 20 else DISTANCE_CATEGORIES[3]


def land_category(fraction):
    if fraction is None or not isinstance(fraction, (int, float)) or not math.isfinite(fraction):
        return None
    if not 0 <= fraction <= 1:
        raise ValueError("Land fraction must lie in [0, 1]")
    return LAND_CATEGORIES[0] if fraction <= LAND_BOUNDS[0] else LAND_CATEGORIES[2] if fraction >= LAND_BOUNDS[1] else LAND_CATEGORIES[1]


def category_counts(values, categorize, categories):
    """Counts for every category (zeros kept) plus 'missing' for NaN/None."""
    counts = {c: 0 for c in categories}
    counts["missing"] = 0
    for value in values:
        label = categorize(None if value is None else float(value))
        counts[label if label is not None else "missing"] += 1
    return counts


def runner_gated(counts, runners, all_or_nothing=False):
    """Suppress category cells pooling 1-9 distinct runners (zero cells stay 0).

    When exactly one cell would be suppressed, the smallest other non-zero cell is
    suppressed too, so the hidden value cannot be recovered from a published total.
    all_or_nothing suppresses every cell (zeros included) once any is small; use it for
    small populations (the 24-runner pilot) whose other outputs publish related totals.
    The label is neutral: it covers primary and complementary suppressions alike.
    """
    out = dict(counts)
    small = [k for k in counts if 0 < runners.get(k, 0) < MIN_PUBLIC_RUNNERS]
    if small and all_or_nothing:
        # Suppress every cell, zeros included: published zeros plus a row total would reveal the rest.
        small = list(counts)
    if len(small) == 1:
        others = sorted((counts[k], str(k)) for k in counts if k not in small and counts[k] and not isinstance(counts[k], str))
        if others:
            small.append(next(k for k in counts if str(k) == others[0][1]))
    for key in small:
        out[key] = SUPPRESSED_RUNNERS
    return out


def gated_category_counts(values, runner_ids, categorize, categories, all_or_nothing=False):
    """category_counts with every cell gated by its number of distinct runners."""
    counts = {c: 0 for c in categories}
    counts["missing"] = 0
    runners = {c: set() for c in counts}
    for value, runner in zip(values, runner_ids):
        label = categorize(None if value is None else float(value))
        key = label if label is not None else "missing"
        counts[key] += 1
        runners[key].add(runner)
    return runner_gated(counts, {k: len(v) for k, v in runners.items()}, all_or_nothing)


def is_private_path(relative):
    path = str(relative).replace("\\", "/")
    while path.startswith("./"):
        path = path[2:]
    return path.startswith(PRIVATE_PREFIXES) or "private" in path.lower()


# Key-name rules for structured data (JSON keys, CSV/Markdown/HTML table headers).
COORDINATE_KEY = re.compile(r"(^|_)(lat|lon|lng|latitude|longitude|bbox|bounding_box)(_|$)|geo_(mean|start|end)_[xy]|^(area|location)$", re.I)
LAND_KEY = re.compile(r"(^|_)lsm(_|$)|land_sea|continuous_mask|mask_fraction|mask_value|land_fraction|mask_(min|max|median)|(^|_)(lsm|mask)$", re.I)
DISTANCE_KEY = re.compile(r"distance|(^|_)km(_|$)|displacement", re.I)
IDENTIFIER_KEY = re.compile(r"(^|_)(session_hash|user_hash|clock_user_hash|request_sha256|request_digest|request_id|cell_id|cell_key|pseudonymous_session_identifier|original_request_sha256|gridded_request_sha256|era5_request_sha256|receipt_manifest_sha256)$", re.I)
RUNNER_COUNT_KEY = re.compile(r"(^|_)(runners|distinct_runners|runner_count)$|^runners_(with|in)_", re.I)
COUNT_KEY = re.compile(r"(^|_)(cells|sessions|locations|runners|count|counts|brackets|hours|families|pairs|n)(_|$)|^n_", re.I)
RATIO_KEY = re.compile(r"relative|ratio|jaccard|%|percent|pct|share|fraction", re.I)
PARAMETER_KEY = re.compile(r"(^|_)(caps?|limits?|allowed|thresholds?|parameters?|tolerances?|bounds?|bands?|category|categories|rules?|definition|units?|role|source|sign|notes?|interpretation|caveat|description|status)(_|$)", re.I)

# Free-text rules (Markdown, HTML text, logs, CSV cells, JSON string values).
COORDINATE_PAIR = re.compile(r"(?<![\w.])(-?\d{1,3}\.\d{4,})\s*[,;/]\s*(-?\d{1,3}\.\d{4,})(?![\w.])")
# A decimal (or a list of decimals joined by commas, slashes, 'and', 'to', dashes) followed by km.
DECIMAL_DISTANCE = re.compile(r"(?<![\w.])(\d+[.,]\d+)((?:\s*(?:,|/|and|or|to|–|-)\s*\d+(?:[.,]\d+)?)*)\s?(?:km|kilomet(?:re|er)s?)\b", re.I)
LAND_KEYWORD = re.compile(r"\blsm\b|land[- ]sea(?: mask)?(?: fraction)?|\bmask (?:fraction|value)s?|land fractions?|continuous mask", re.I)
LAND_NUMBER = re.compile(r"(?<![\d.,])(0?[.,]\d{2,}|1[.,]0+)(?![\d])")
SENTENCE_END = re.compile(r"\n|\.\s|;|\|")
ABSOLUTE_USER_PATH = re.compile(r"\b[A-Za-z]:[\\/]+Users[\\/]+[^\\/\s`'\"]+|/home/[^/\s`'\"]+/|/Users/[^/\s`'\"]+/")
CDS_TOKEN_FILE = re.compile(r"\b[0-9a-f]{32}\.(?:zip|nc|grib)\b", re.I)
SECRET = re.compile(r"\b\d{4,}:[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b|\bkey:\s*\S{20,}|FITREC_HASH_SECRET\s*=\s*\S+", re.I)


def _is_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _mask(text):
    text = str(text)
    return text[:3] + "…" if len(text) > 3 else "…"


def _numeric_string(value):
    try:
        return math.isfinite(float(str(value).replace(",", ".")))
    except ValueError:
        return False


def check_value(key, value, where):
    """Violations for one keyed value (JSON leaf or table cell)."""
    key = str(key or "")
    out = []
    numeric = _is_number(value) or (isinstance(value, str) and _numeric_string(value))
    number = float(str(value).replace(",", ".")) if numeric else None
    if COORDINATE_KEY.search(key) and (numeric or (isinstance(value, list) and any(_is_number(v) for v in value))):
        out.append(f"{where}: coordinate-like numeric field '{key}'")
    if (LAND_KEY.search(key) and numeric and not PARAMETER_KEY.search(key) and number not in RULE_PARAMETERS
            and not (COUNT_KEY.search(key) and float(number).is_integer()) and not re.search(r"%|percent|share", key)):
        out.append(f"{where}: numeric land-sea fraction '{key}'")
    if (DISTANCE_KEY.search(key) and numeric and not PARAMETER_KEY.search(key) and not RATIO_KEY.search(key)
            and not float(number).is_integer()):
        out.append(f"{where}: decimal distance '{key}'")
    if (RUNNER_COUNT_KEY.search(key) and numeric and float(number).is_integer() and 0 < number < MIN_PUBLIC_RUNNERS
            and not RATIO_KEY.search(key) and not PARAMETER_KEY.search(key)):
        out.append(f"{where}: runner count below {MIN_PUBLIC_RUNNERS} in '{key}'")
    if IDENTIFIER_KEY.search(key) and isinstance(value, str) and value and value.lower() not in ("none", "nan", "null"):
        out.append(f"{where}: identifier field '{key}' ({_mask(value)})")
    if isinstance(value, str):
        out.extend(check_text(value, where))
    return out


def check_text(text, where="text"):
    out = []
    for m in COORDINATE_PAIR.finditer(text):
        a, b = float(m.group(1)), float(m.group(2))
        if max(abs(a), abs(b)) >= 1 and abs(a) <= 90 and abs(b) <= 180:
            out.append(f"{where}: coordinate pair ({_mask(m.group(0))})")
    for m in DECIMAL_DISTANCE.finditer(text):
        if m.group(1) not in CONSTANTS_KM or m.group(2):
            out.append(f"{where}: decimal distance '{m.group(0)}'")
    for m in LAND_KEYWORD.finditer(text):
        # The rest of the clause after a land-fraction keyword may not carry observed fractions.
        window = text[m.end():m.end() + 120]
        stop = SENTENCE_END.search(window)
        window = window[:stop.start()] if stop else window
        for n in LAND_NUMBER.finditer(window):
            if float(n.group(1).replace(",", ".")) not in RULE_PARAMETERS:
                out.append(f"{where}: land-sea fraction value near '{m.group(0)}'")
    for m in ABSOLUTE_USER_PATH.finditer(text):
        out.append(f"{where}: absolute personal path ({_mask(m.group(0))})")
    for m in CDS_TOKEN_FILE.finditer(text):
        out.append(f"{where}: provider request-token file name ({_mask(m.group(0))})")
    for m in SECRET.finditer(text):
        out.append(f"{where}: secret-like token ({_mask(m.group(0))})")
    return out


def check_json_obj(obj, where="json", key=None):
    out = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            path = f"{where}.{k}"
            if isinstance(v, (dict, list)) and not (isinstance(v, list) and all(_is_number(x) for x in v) and v):
                out.extend(check_json_obj(v, path, k))
            else:
                out.extend(check_value(k, v, path))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            out.extend(check_json_obj(v, f"{where}[{i}]", key) if isinstance(v, (dict, list)) else check_value(key, v, f"{where}[{i}]"))
    else:
        out.extend(check_value(key, obj, where))
    return out


def check_table(header, rows, where):
    out = []
    for r, row in enumerate(rows):
        for key, value in zip(header, row):
            if value is None or str(value).strip() in ("", "None", "nan", "NaN", "null", "—", "-"):
                continue
            out.extend(check_value(str(key).strip().lower().replace(" ", "_"), str(value).strip(), f"{where}[row {r + 1}]"))
    return out


def _markdown_tables(text):
    lines, tables, current = text.splitlines(), [], []
    for line in lines + [""]:
        if line.strip().startswith("|"):
            current.append([c.strip() for c in line.strip().strip("|").split("|")])
        elif current:
            if len(current) >= 2 and set("".join(current[1])) <= set("-: "):
                tables.append((current[0], current[2:]))
            current = []
    return tables


class _HTMLText(HTMLParser):
    def __init__(self):
        super().__init__()
        self.text, self.tables, self._row, self._table, self._cell, self.images = [], [], None, None, None, []

    def handle_starttag(self, tag, attrs):
        if tag == "table":
            self._table = []
        elif tag == "tr" and self._table is not None:
            self._row = []
        elif tag in ("td", "th") and self._row is not None:
            self._cell = []
        elif tag == "img":
            src = dict(attrs).get("src", "")
            if src.startswith("data:"):
                self.images.append(src[:40])

    def handle_endtag(self, tag):
        if tag in ("td", "th") and self._cell is not None and self._row is not None:
            self._row.append(" ".join(self._cell).strip())
            self._cell = None
        elif tag == "tr" and self._row is not None and self._table is not None:
            self._table.append(self._row)
            self._row = None
        elif tag == "table" and self._table is not None:
            if len(self._table) >= 2:
                self.tables.append((self._table[0], self._table[1:]))
            self._table = None

    def handle_data(self, data):
        self.text.append(data)
        if self._cell is not None:
            self._cell.append(data)


def check_public(relative, content):
    """Return privacy violations for a public file's text content."""
    suffix = PurePosixPath(str(relative).replace("\\", "/")).suffix.lower()
    where = str(relative)
    out = []
    if suffix == ".json":
        out.extend(check_json_obj(json.loads(content), where))
    elif suffix == ".jsonl":
        for n, line in enumerate(content.splitlines(), 1):
            if line.strip():
                out.extend(check_json_obj(json.loads(line), f"{where}:{n}"))
    elif suffix == ".csv":
        rows = list(csv.reader(io.StringIO(content)))
        if rows:
            out.extend(check_table([h.strip().lower() for h in rows[0]], rows[1:], where))
    elif suffix in (".html", ".htm"):
        parser = _HTMLText()
        parser.feed(content)
        out.extend(check_text(" ".join(parser.text), where))
        for header, rows in parser.tables:
            out.extend(check_table([h.strip().lower().replace(" ", "_") for h in header], rows, where + " table"))
    else:
        out.extend(check_text(content, where))
        for header, rows in _markdown_tables(content):
            out.extend(check_table([h.strip().lower().replace(" ", "_") for h in header], rows, where + " table"))
    return out


SCAN_EXCLUDED_PREFIXES = ("src/", "tests/", ".git/")


def public_files(root):
    """Every public text file under the project root (source code and tests excluded)."""
    from pathlib import Path
    root = Path(root)
    for path in sorted(root.rglob("*")):
        relative = path.relative_to(root).as_posix()
        if (path.is_file() and path.suffix.lower() in PUBLIC_SUFFIXES and not is_private_path(relative)
                and not relative.startswith(SCAN_EXCLUDED_PREFIXES)):
            yield relative, path


def scan_project(root):
    """{relative path: violations} for public files that fail the policy."""
    return {relative: found for relative, path in public_files(root)
            if (found := check_public(relative, path.read_text(encoding="utf-8-sig")))}


def assert_public(relative, content):
    if is_private_path(relative):
        return
    violations = check_public(relative, content)
    if violations:
        raise PublicPrivacyError(f"{len(violations)} public privacy violation(s); first: {violations[0]}")
