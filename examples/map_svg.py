"""Self-contained HTML dot map of county forecast dates (no external scripts or tiles).

One dot per county interior point, coloured by the week of its median date on a single-hue
sequential ramp (light = early, dark = late), with a hover tooltip, a legend, and a table
view. Light and dark modes use their own ramp steps.
"""

from __future__ import annotations

import html
import math

import pandas as pd

# Sequential blue ramp from the dataviz reference palette. Ordinal use: on the light
# surface start no lighter than step 250; on the dark surface go no darker than step 600.
# Five steps, spaced apart so neighbouring bins stay distinguishable.
LIGHT_STEPS = ["#84b9f3", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]  # 250, 400, 500, 600, 700
DARK_STEPS = ["#cce3fd", "#84b9f3", "#519ced", "#2370cd", "#1757ac"]   # 100, 250, 350, 500, 600


def _bins(dates: pd.Series) -> list[tuple[pd.Timestamp, pd.Timestamp]]:
    """Five bins: three weeks (Monday-Sunday) around the middle date, open-ended either side."""
    mid = dates.median().normalize()
    week0 = mid - pd.Timedelta(days=mid.dayofweek) - pd.Timedelta(weeks=1)
    edges = [week0 + pd.Timedelta(weeks=i) for i in range(4)]
    far = pd.Timedelta(days=3650)
    return ([(edges[0] - far, edges[0] - pd.Timedelta(days=1))]
            + [(edges[i], edges[i + 1] - pd.Timedelta(days=1)) for i in range(3)]
            + [(edges[3], edges[3] + far)])


def _bin_of(d: pd.Timestamp, bins) -> int:
    for i, (_, hi) in enumerate(bins):
        if d <= hi:
            return i
    return len(bins) - 1


def county_dot_map(df: pd.DataFrame, season: int, as_of: pd.Timestamp, *, title: str, subtitle: str,
                   kind: str | None = None) -> str:
    df = df.dropna(subset=["median"]).copy()
    bins = _bins(df["median"])
    df["bin"] = df["median"].map(lambda d: _bin_of(d, bins))

    lat0 = df.lat.mean()
    kx = math.cos(math.radians(lat0))
    x = (df.lon - df.lon.min()) * kx
    y = df.lat.max() - df.lat
    w, h, pad = 760, 760 * (y.max() / x.max()), 24
    sx = (w - 2 * pad) / x.max()
    df["px"] = pad + x * sx
    df["py"] = pad + y * sx
    height = int(df.py.max() + pad)

    fmt = lambda d: "—" if pd.isna(d) else f"{d:%-d %b}"  # noqa: E731
    dots = []
    for r in df.sort_values("median").itertuples():
        tip = (f"{r.name}, {r.state}|Median {fmt(r.median)}|8 years in 10: {fmt(r.p10)} – {fmt(r.p90)}"
               f"|Chance by 1 May: {r.p_by_1_may:.0%}|Status on {as_of:%-d %b}: {r.status}")
        dots.append(f'<circle class="d b{r.bin}" cx="{r.px:.1f}" cy="{r.py:.1f}" r="5" data-tip="{html.escape(tip)}"/>')
    states = df.groupby("state").agg(px=("px", "mean"), py=("py", "mean"))
    labels = "".join(f'<text class="st" x="{s.px:.0f}" y="{s.py:.0f}">{st}</text>' for st, s in states.iterrows())

    legend = "".join(
        f'<span class="key"><svg width="12" height="12"><circle class="b{i}" cx="6" cy="6" r="5"/></svg>'
        f'{"by " + fmt(hi) if i == 0 else ("from " + fmt(lo) if i == len(bins) - 1 else fmt(lo) + "–" + fmt(hi))}</span>'
        for i, (lo, hi) in enumerate(bins))
    rows = "".join(
        f"<tr><td>{html.escape(r.name)}</td><td>{r.state}</td><td>{fmt(r.p10)}</td><td>{fmt(r.median)}</td>"
        f"<td>{fmt(r.p90)}</td><td>{r.p_by_1_may:.0%}</td><td>{r.status}</td></tr>"
        for r in df.sort_values(["state", "name"]).itertuples())
    css_steps = "\n".join(f".b{i}{{fill:{c}}}" for i, c in enumerate(LIGHT_STEPS))
    css_dark = "\n".join(f".b{i}{{fill:{c}}}" for i, c in enumerate(DARK_STEPS))
    if kind is None:
        kind = ("Outlook from past years (season not started)" if as_of < pd.Timestamp(season, 1, 1)
                else f"Forecast as of {as_of:%-d %B %Y}")

    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(title)} — {season}</title>
<style>
:root{{--surface:#ffffff;--ink:#1f1f1f;--ink2:#5f5f5f;--ring:#ffffff;--line:#e4e4e4}}
@media (prefers-color-scheme: dark){{:root{{--surface:#191919;--ink:#ececec;--ink2:#a3a3a3;--ring:#191919;--line:#333}}
{css_dark}}}
body{{margin:0;background:var(--surface);color:var(--ink);font:14px/1.45 system-ui,-apple-system,Segoe UI,sans-serif}}
main{{max-width:820px;margin:0 auto;padding:24px 16px 40px}}
h1{{font-size:22px;margin:0 0 2px}} .sub{{color:var(--ink2);margin:0 0 14px}}
.legend{{display:flex;flex-wrap:wrap;gap:6px 14px;margin:0 0 6px;color:var(--ink2);font-size:13px}}
.key{{display:inline-flex;align-items:center;gap:5px}}
{css_steps}
svg.map{{width:100%;height:auto;display:block}}
.d{{stroke:var(--ring);stroke-width:2}} .d:hover{{stroke:var(--ink)}}
.st{{fill:var(--ink);font-size:14px;font-weight:700;text-anchor:middle;pointer-events:none;
paint-order:stroke;stroke:var(--surface);stroke-width:4px;stroke-linejoin:round}}
#tip{{position:fixed;pointer-events:none;background:var(--surface);color:var(--ink);border:1px solid var(--line);
border-radius:6px;padding:6px 9px;font-size:13px;box-shadow:0 2px 8px rgba(0,0,0,.15);display:none;max-width:260px}}
#tip b{{display:block}}
.note{{color:var(--ink2);font-size:12.5px;margin-top:14px}}
table{{border-collapse:collapse;width:100%;font-size:13px;margin-top:8px}}
th,td{{text-align:left;padding:3px 8px;border-bottom:1px solid var(--line)}}
details summary{{cursor:pointer;color:var(--ink2);margin-top:12px}}
</style></head><body><main>
<h1>{html.escape(title)} — {season}</h1>
<p class="sub">{html.escape(subtitle)}. {kind}.</p>
<div class="legend" aria-label="Median date, by week">{legend}</div>
<svg class="map" viewBox="0 0 {w} {height}" role="img" aria-label="Map of median forecast dates for {len(df)} counties">
{''.join(dots)}
{labels}
</svg>
<div id="tip" role="tooltip"></div>
<p class="note">Each dot is a county (Census interior point). Dates are when cumulative degree-days
(base 32&nbsp;°F from 1&nbsp;January) reach the calibrated threshold of {df.attrs.get('threshold', 756):g}&nbsp;°F-days:
this season's weather so far, then each of 2001–2025 for the rest of the season, plus the model's own error
(±4&nbsp;days). Only counties in the states and latitudes the threshold was fitted in are shown.
Weather: Open-Meteo.com (CC&nbsp;BY&nbsp;4.0); Daymet V4&nbsp;R1, ORNL&nbsp;DAAC (doi:10.3334/ORNLDAAC/2129).
Observations used to fit: iNaturalist.</p>
<details><summary>Table view ({len(df)} counties)</summary>
<table><thead><tr><th>County</th><th>State</th><th>10%</th><th>Median</th><th>90%</th><th>By 1 May</th><th>Status</th></tr></thead>
<tbody>{rows}</tbody></table></details>
</main>
<script>
const tip=document.getElementById('tip');
document.querySelectorAll('circle.d').forEach(c=>{{
  c.addEventListener('mousemove',e=>{{const p=c.dataset.tip.split('|');
    tip.innerHTML='<b>'+p[0]+'</b>'+p.slice(1).join('<br>');tip.style.display='block';
    const x=Math.min(e.clientX+14,innerWidth-tip.offsetWidth-8);tip.style.left=x+'px';tip.style.top=(e.clientY+14)+'px';}});
  c.addEventListener('mouseleave',()=>tip.style.display='none');
}});
</script></body></html>
"""
