"""Onset dates from USA-NPN Nature's Notebook (https://www.usanpn.org/data).

Nature's Notebook observers revisit marked plants and record each phenophase as yes/no.
"Individual phenometrics" summarise that as the first "yes" per plant, phenophase and
year, along with how many days earlier the last "no" was recorded. A short gap means
the onset date is pinned down; a long or missing gap (-9999) means the plant may have
started earlier than anyone noticed.

Data are free to use with attribution; cite USA-NPN and the date of access
(https://www.usanpn.org/terms). Species ids: ``/npn_portal/species/getSpecies.json``.
"""

from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .. import __version__

API_URL = "https://services.usanpn.org/npn_portal"
USER_AGENT = f"phenocast/{__version__} (open-source phenology research)"
MIN_INTERVAL_S = 1.0
_last_request = 0.0


def _fetch(path: str, params: list[tuple[str, str]], timeout: float):
    import requests

    global _last_request
    wait = MIN_INTERVAL_S - (time.monotonic() - _last_request)
    if wait > 0:
        time.sleep(wait)
    response = requests.get(f"{API_URL}/{path}", params=params, timeout=timeout,
                            headers={"User-Agent": USER_AGENT})
    _last_request = time.monotonic()
    if response.status_code != 200:
        raise RuntimeError(f"USA-NPN request failed ({response.status_code}): {response.text[:200]}")
    return response.json()


def individual_phenometrics(
    species_ids,
    start,
    end,
    *,
    states=None,
    cache_dir=None,
    timeout: float = 120.0,
) -> pd.DataFrame:
    """First/last "yes" per plant, phenophase and year.

    Returns one row per record with columns including ``site_id``, ``latitude``,
    ``longitude``, ``state``, ``individual_id``, ``species_id``,
    ``phenophase_description``, ``first_yes`` (date), ``first_yes_year`` and
    ``numdays_since_prior_no`` (NaN where there was no prior "no").
    """
    species_ids = [int(s) for s in np.atleast_1d(species_ids)]
    params = [("request_src", "phenocast"),
              ("start_date", pd.Timestamp(start).strftime("%Y-%m-%d")),
              ("end_date", pd.Timestamp(end).strftime("%Y-%m-%d"))]
    params += [(f"species_id[{i}]", str(s)) for i, s in enumerate(species_ids, 1)]
    params += [(f"state[{i}]", s) for i, s in enumerate(states or [], 1)]

    path = "observations/getSummarizedData.json"
    file = None
    if cache_dir is not None:
        key = hashlib.sha1(json.dumps([path, params]).encode()).hexdigest()[:16]
        file = Path(cache_dir) / f"npn_{key}.json"
        if file.exists():
            records = json.loads(file.read_text())["records"]
        else:
            records = _fetch(path, params, timeout)
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_text(json.dumps({"request": {"path": path, "params": params}, "records": records}))
    else:
        records = _fetch(path, params, timeout)

    df = pd.DataFrame(records)
    df.attrs.update(source="USA-NPN Nature's Notebook", request_url=f"{API_URL}/{path}",
                    request_params=params, cache_file=None if file is None else str(file))
    if df.empty:
        return df
    df["phenophase_description"] = df["phenophase_description"].str.strip()
    df["first_yes"] = pd.to_datetime(
        dict(year=df.first_yes_year, month=df.first_yes_month, day=df.first_yes_day), errors="coerce"
    )
    for col in ("numdays_since_prior_no", "latitude", "longitude"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df.loc[df["numdays_since_prior_no"] < 0, "numdays_since_prior_no"] = np.nan
    return df


def site_onsets(
    records: pd.DataFrame,
    phenophase: str,
    *,
    max_prior_no_days: int = 14,
    first_record_only: bool = True,
) -> pd.DataFrame:
    """Onset date per site and year from individual phenometrics.

    Keeps records whose previous "no" was at most ``max_prior_no_days`` earlier, so the
    onset is known to within that many days; takes each plant's first onset of the year
    (a plant can flower twice); then the median date across plants at a site.

    Returns columns ``site``, ``site_id``, ``season``, ``onset``, ``latitude``,
    ``longitude``, ``n_individuals``.
    """
    df = records[records["phenophase_description"].str.lower() == phenophase.lower()]
    df = df[df["numdays_since_prior_no"].notna() & (df["numdays_since_prior_no"] <= max_prior_no_days)]
    if df.empty:
        return pd.DataFrame(columns=["site", "site_id", "season", "onset", "latitude", "longitude", "n_individuals"])
    if first_record_only:
        df = df.sort_values("first_yes").groupby(["individual_id", "first_yes_year"], as_index=False).first()
    rows = []
    for (site_id, year), g in df.groupby(["site_id", "first_yes_year"]):
        doy = g["first_yes"].dt.day_of_year.median()
        onset = pd.Timestamp(int(year), 1, 1) + pd.Timedelta(days=float(np.round(doy)) - 1)
        rows.append({"site": f"npn:{site_id}", "site_id": int(site_id), "season": int(year), "onset": onset,
                     "latitude": g["latitude"].iloc[0], "longitude": g["longitude"].iloc[0],
                     "n_individuals": int(g["individual_id"].nunique())})
    return pd.DataFrame(rows)
