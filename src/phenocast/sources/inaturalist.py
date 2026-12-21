"""Daily observation counts from iNaturalist, optionally filtered by annotation.

Uses the public API's histogram endpoint, so one request returns a whole multi-year
daily record for a taxon in a circle. Responses can be cached to disk, and requests
are paced to stay under iNaturalist's guideline of about one request per second.

Annotation terms (``/v1/controlled_terms``, checked 2026-12-19):

- Life Stage (term 1): adult 2, teneral 3, pupa 4, nymph 5, larva 6, egg 7, juvenile 8
- Flowers and Fruits (term 12): flowers 13, fruits or seeds 14, flower buds 15
- Leaves (term 36): breaking leaf buds 37, green leaves 38, colored leaves 39

Observations are community data: counts reflect when people looked as well as what
was there. See :mod:`phenocast.validate` for how onset dates are derived from them.
"""

from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

import pandas as pd

from .. import __version__

API_URL = "https://api.inaturalist.org/v1"
USER_AGENT = f"phenocast/{__version__} (open-source phenology research)"
MIN_INTERVAL_S = 1.0

ANNOTATIONS: dict[str, tuple[int, int]] = {
    "adult": (1, 2),
    "teneral": (1, 3),
    "pupa": (1, 4),
    "nymph": (1, 5),
    "larva": (1, 6),
    "egg": (1, 7),
    "juvenile": (1, 8),
    "flowers": (12, 13),
    "fruits": (12, 14),
    "flower_buds": (12, 15),
    "breaking_leaf_buds": (36, 37),
    "green_leaves": (36, 38),
    "green_leaves": (36, 38),
    "colored_leaves": (36, 39),
}

_last_request = 0.0


def _fetch(path: str, params: dict, timeout: float) -> dict:
    import requests

    global _last_request
    wait = MIN_INTERVAL_S - (time.monotonic() - _last_request)
    if wait > 0:
        time.sleep(wait)
    response = requests.get(
        f"{API_URL}/{path}", params=params, timeout=timeout, headers={"User-Agent": USER_AGENT}
    )
    _last_request = time.monotonic()
    if response.status_code != 200:
        raise RuntimeError(f"iNaturalist request failed ({response.status_code}): {response.text[:200]}")
    return response.json()


def _cached(path: str, params: dict, cache_dir, timeout: float) -> tuple[dict, Path | None]:
    if cache_dir is None:
        return _fetch(path, params, timeout), None
    key = hashlib.sha1(json.dumps([path, sorted(params.items())], default=str).encode()).hexdigest()[:16]
    file = Path(cache_dir) / f"inat_{key}.json"
    if file.exists():
        return json.loads(file.read_text()), file
    payload = _fetch(path, params, timeout)
    file.parent.mkdir(parents=True, exist_ok=True)
    file.write_text(json.dumps({"request": {"path": path, "params": params}, **payload}))
    return payload, file


def daily_counts(
    taxon_id: int,
    *,
    lat: float,
    lng: float,
    radius_km: float,
    start,
    end,
    annotation: str | None = None,
    quality_grade: str = "research",
    cache_dir=None,
    timeout: float = 60.0,
) -> pd.Series:
    """Observations per day of a taxon within ``radius_km`` of a point.

    Parameters
    ----------
    annotation
        Restrict to observations annotated with this stage, e.g. ``"nymph"`` or
        ``"flowers"`` (see :data:`ANNOTATIONS`). ``None`` counts every observation.
    quality_grade
        ``"research"`` (default), ``"needs_id"``, ``"casual"``, or ``"any"``.
    cache_dir
        Folder for cached responses. Repeating a query reads the cache.

    Returns
    -------
    A Series of integer counts indexed by every day from ``start`` to ``end``.
    """
    params = {
        "taxon_id": int(taxon_id),
        "lat": lat,
        "lng": lng,
        "radius": radius_km,
        "d1": pd.Timestamp(start).strftime("%Y-%m-%d"),
        "d2": pd.Timestamp(end).strftime("%Y-%m-%d"),
        "date_field": "observed",
        "interval": "day",
    }
    if quality_grade != "any":
        params["quality_grade"] = quality_grade
    if annotation is not None:
        if annotation not in ANNOTATIONS:
            raise ValueError(f"unknown annotation {annotation!r}; choose from {sorted(ANNOTATIONS)}")
        params["term_id"], params["term_value_id"] = ANNOTATIONS[annotation]

    payload, cache_file = _cached("observations/histogram", params, cache_dir, timeout)
    days = payload.get("results", {}).get("day", {})
    index = pd.date_range(params["d1"], params["d2"], freq="D")
    counts = pd.Series(days, dtype="int64")
    counts.index = pd.to_datetime(counts.index)
    counts = counts.reindex(index, fill_value=0)
    counts.name = "observations"
    counts.attrs.update(source="iNaturalist", taxon_id=int(taxon_id), annotation=annotation,
                        lat=lat, lng=lng, radius_km=radius_km, quality_grade=quality_grade,
                        request_url=f"{API_URL}/observations/histogram", request_params=params,
                        cache_file=None if cache_file is None else str(cache_file))
    return counts
