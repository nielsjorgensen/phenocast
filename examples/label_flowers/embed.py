# Fetch each listed photo (iNaturalist "small", <=240 px) and embed it with OpenCLIP ViT-B/32.
# usage: embed.py <list.csv> <photo_dir> <out.npz>   (paths relative to LABEL_DIR)
import csv, os, sys, urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import open_clip
import torch
from PIL import Image

import os
WORK = os.environ.get("LABEL_DIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "output", "label_flowers"))
os.makedirs(WORK, exist_ok=True)
os.chdir(WORK)

UA = {"User-Agent": "phenocast-research/0.1"}
rows = list(csv.DictReader(open(sys.argv[1])))
pdir, out = sys.argv[2], sys.argv[3]
os.makedirs(pdir, exist_ok=True)


def fetch(r):
    path = os.path.join(pdir, f"{r['id']}.jpg")
    if not os.path.exists(path):
        for _ in range(3):
            try:
                with urllib.request.urlopen(urllib.request.Request(r["photo"], headers=UA), timeout=30) as resp:
                    data = resp.read()
                with open(path, "wb") as f:
                    f.write(data)
                break
            except Exception:
                pass
    return path if os.path.exists(path) else None


ids = sorted({r["id"]: r for r in rows}.values(), key=lambda r: r["id"])
with ThreadPoolExecutor(6) as ex:
    paths = list(ex.map(fetch, ids))
print("photos", sum(p is not None for p in paths), "of", len(ids), flush=True)

dev = "mps" if torch.backends.mps.is_available() else "cpu"
model, _, pre = open_clip.create_model_and_transforms("ViT-B-32", pretrained="laion2b_s34b_b79k")
model = model.to(dev).eval()
tok = open_clip.get_tokenizer("ViT-B-32")
keep, embs = [], []
batch, bid = [], []
def flush():
    with torch.no_grad():
        e = model.encode_image(torch.stack(batch).to(dev)).float()
        embs.append(torch.nn.functional.normalize(e, dim=-1).cpu().numpy())
    keep.extend(bid); batch.clear(); bid.clear()
for r, p in zip(ids, paths):
    if p is None:
        continue
    try:
        batch.append(pre(Image.open(p).convert("RGB"))); bid.append(int(r["id"]))
    except Exception:
        continue
    if len(batch) == 64:
        flush()
if batch:
    flush()
prompts = ["a photo of a shrub covered in flowers", "a close-up photo of honeysuckle flowers",
           "a photo of a shrub with green leaves and no flowers", "a photo of a shrub with berries",
           "a photo of bare winter branches", "a photo of flower buds on a shrub"]
with torch.no_grad():
    t = torch.nn.functional.normalize(model.encode_text(tok(prompts).to(dev)).float(), dim=-1).cpu().numpy()
np.savez_compressed(out, ids=np.array(keep), emb=np.concatenate(embs), text=t, prompts=np.array(prompts))
print("embedded", len(keep), flush=True)
