# Stream every listed photo through OpenCLIP ViT-B/32 without saving it: fetch (rate-limited to stay
# under iNaturalist's ~5 GB/hour media guidance), embed, keep only the 512-number embedding.
# Only photos in iNaturalist's open-data store (openly licensed, about three quarters) are fetched;
# static.inaturalist.org throttles bulk fetching (20-30 s a photo) and is not used.
# Picks up new lists as scale_lists.py writes them; resumable (embeddings are written in shards).
import csv, glob, os, sys, threading, time, urllib.request
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO

import numpy as np
import open_clip
import torch
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get("LABEL_DIR", os.path.join(HERE, "..", "output", "label_flowers", "scale"))
EMB = os.path.join(WORK, "emb")
os.makedirs(EMB, exist_ok=True)
UA = {"User-Agent": "phenocast-research/0.1"}
RATE = 1.3e6          # bytes per second (about 4.7 GB an hour)
SHARD = 4000
lock = threading.Lock()
state = {"bytes": 0, "t0": time.time()}


def fetch(item):
    oid, url = item
    while True:  # token bucket on bytes
        with lock:
            ahead = state["bytes"] - RATE * (time.time() - state["t0"])
        if ahead <= 2e6:
            break
        time.sleep(min(2.0, ahead / RATE))
    for i in range(3):
        try:
            t0, parts = time.time(), []
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=20) as r:
                while True:  # overall deadline: a server trickling bytes must not hang the stream
                    chunk = r.read(65536)
                    if not chunk:
                        break
                    parts.append(chunk)
                    if time.time() - t0 > 45:
                        raise TimeoutError("slow photo")
            data = b"".join(parts)
            with lock:
                state["bytes"] += len(data)
            return oid, data
        except Exception:
            time.sleep(2 * (i + 1))
    return oid, None


def result(fut):
    try:
        return fut.result(timeout=120)
    except Exception:
        return None, None


def done_ids():
    ids = set()
    for f in glob.glob(os.path.join(EMB, "shard_*.npz")):
        ids.update(np.load(f)["ids"].tolist())
    if os.path.exists(os.path.join(WORK, "failed.txt")):
        ids.update(int(x) for x in open(os.path.join(WORK, "failed.txt")).read().split())
    return ids


def wanted():
    urls = {}
    for f in glob.glob(os.path.join(WORK, "lists", "*.csv")) + glob.glob(os.path.join(WORK, "train", "*.csv")):
        for r in csv.DictReader(open(f)):
            if "inaturalist-open-data" in r["photo"]:
                urls[int(r["id"])] = r["photo"]
    return urls


dev = "mps" if torch.backends.mps.is_available() else "cpu"
model, _, pre = open_clip.create_model_and_transforms("ViT-B-32", pretrained="laion2b_s34b_b79k")
model = model.to(dev).eval()
shard_n = len(glob.glob(os.path.join(EMB, "shard_*.npz")))
buf_ids, buf_emb, batch, bid = [], [], [], []


def embed_batch():
    with torch.no_grad():
        e = model.encode_image(torch.stack(batch).to(dev)).float()
    buf_emb.append(torch.nn.functional.normalize(e, dim=-1).cpu().numpy().astype(np.float16))
    buf_ids.extend(bid); batch.clear(); bid.clear()


def write_shard():
    global shard_n
    if batch:
        embed_batch()
    if buf_ids:
        np.savez(os.path.join(EMB, f"shard_{shard_n:04d}.npz"), ids=np.array(buf_ids), emb=np.concatenate(buf_emb))
        shard_n += 1
        buf_ids.clear(); buf_emb.clear()


total = 0
with ThreadPoolExecutor(24) as ex:
    while True:
        have = done_ids()
        todo = sorted(((i, u) for i, u in wanted().items() if i not in have), key=lambda t: t[0])
        if not todo:
            if os.path.exists(os.path.join(WORK, "lists.done")):
                break
            time.sleep(60)
            continue
        print(f"{time.strftime('%H:%M')} {len(todo)} photos to do ({len(have)} done)", flush=True)
        failed = []
        it, inflight = iter(todo), deque()
        for item in it:
            inflight.append(ex.submit(fetch, item))
            if len(inflight) < 1000:
                continue
            while len(inflight) > 500:
                oid, data = result(inflight.popleft())
                if data is None:
                    if oid is not None:
                        failed.append(oid)
                    continue
                try:
                    batch.append(pre(Image.open(BytesIO(data)).convert("RGB"))); bid.append(oid)
                except Exception:
                    failed.append(oid); continue
                if len(batch) == 64:
                    embed_batch()
                if len(buf_ids) >= SHARD:
                    write_shard(); total += SHARD
                    gb = state["bytes"] / 1e9
                    print(f"{time.strftime('%H:%M')} shard {shard_n}: {gb:.2f} GB so far, "
                          f"{gb / ((time.time() - state['t0']) / 3600):.1f} GB/h", flush=True)
        while inflight:
            oid, data = result(inflight.popleft())
            if data is None:
                if oid is not None:
                    failed.append(oid)
                continue
            try:
                batch.append(pre(Image.open(BytesIO(data)).convert("RGB"))); bid.append(oid)
            except Exception:
                failed.append(oid); continue
            if len(batch) == 64:
                embed_batch()
        write_shard()
        with open(os.path.join(WORK, "failed.txt"), "a") as f:
            f.write("".join(f"{i}\n" for i in failed))
print(f"done: {len(done_ids())} photos handled, {state['bytes'] / 1e9:.2f} GB fetched this run", flush=True)
