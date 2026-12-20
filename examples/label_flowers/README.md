# Labelling "in flower?" on untagged iNaturalist photos (pilot)

Most iNaturalist photos never get a "Flowering" annotation, so the first-flowering dates in
`species_fit.py` rest on a small tagged subset. For some species and places there are only a few tagged
photos a year, which is too few to estimate a first-flowering date. This pilot trains a small classifier on photos that people *did*
tag and uses it to label the rest. It ran on the bush honeysuckles (*Lonicera maackii*, *L. morrowii*,
*L. tatarica*, *L. × bella*) within 50 km of Madison, Milwaukee and Chicago, 2017–2025.

Results are in [VALIDATION.md](../../VALIDATION.md#labelling-untagged-photos-pilot-2026-12-20).

## How it works

1. `fetch_lists.py train train.csv` lists tagged observations (term 12) from April to July, about 60 per class,
   species and year, **outside** a box around the three sites. `fetch_lists.py target target.csv` lists every
   observation from 1 January to 15 July within 50 km of each site. Only metadata is fetched; it is rate-limited to about one request a second.
2. `embed.py train.csv photos train_emb.npz` (and the same for `target.csv`) downloads the first photo of each
   observation at iNaturalist's "small" size (240 px or less). It embeds the photos with OpenCLIP ViT-B/32 (LAION-2B weights,
   safetensors, about 600 MB on first use). Photos stay in the work folder and are not redistributed.
3. `classify.py` fits a logistic regression on the embeddings and picks the cutoff. The cutoff is the lowest one that keeps
   precision at or above 0.985 when the model is cross-validated by two-degree latitude band, so each band
   is scored by a model trained elsewhere. False "flowering" calls, which are mostly flower buds and fresh spring leaves,
   would drag first-flowering dates early, so precision comes first. The script scores the model on the tagged photos inside the box,
   which it never saw. It then labels the untagged ones; where a person tagged a photo, their tag is used.
4. `onsets.py` (run with phenocast's own environment) computes first-flowering dates the same way as
   `species_fit.py`: the 5th percentile, at least 10 flowering photos a season, and the window ending 15 July. It compares
   dates from people's tags, the model alone and both together, then checks the fitted Amur honeysuckle
   threshold. Where the WIFDN calendar is cached locally, it also compares against that calendar.

Files go to `examples/output/label_flowers/` (git-ignored), or to `$LABEL_DIR`.

```bash
python -m venv .venv-label && .venv-label/bin/pip install -r examples/label_flowers/requirements.txt
```

```bash
cd examples/label_flowers && ../../.venv-label/bin/python fetch_lists.py train train.csv && ../../.venv-label/bin/python fetch_lists.py target target.csv
```

```bash
cd examples/label_flowers && ../../.venv-label/bin/python embed.py train.csv photos train_emb.npz && ../../.venv-label/bin/python embed.py target.csv photos target_emb.npz && ../../.venv-label/bin/python classify.py
```

```bash
.venv/bin/python examples/label_flowers/onsets.py
```
