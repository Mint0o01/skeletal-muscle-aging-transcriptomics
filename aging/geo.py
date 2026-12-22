"""Acquire the two public GEO inputs and check the sample and probe identities."""
import csv
import gzip
import hashlib
import io
import json
import shutil
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RAW = DATA / "raw"
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/"
URLS = {
    "matrix": BASE + "series/GSE25nnn/GSE25941/matrix/GSE25941_series_matrix.txt.gz",
    "annotation": BASE + "platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
}
PANELS = json.loads((DATA / "panels.json").read_text())
RESULTS = ROOT / "results"


def sha256(path):
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def check_gzip(path):
    with gzip.open(path, "rb") as stream:
        while stream.read(1 << 20):
            pass  # read through CRC trailer


def acquire(offline=False):
    RAW.mkdir(parents=True, exist_ok=True)
    paths, fingerprints = {}, {}
    lock = DATA / "sha256.json"
    expected = json.loads(lock.read_text()) if lock.exists() else {}
    for key, url in URLS.items():
        path = RAW / url.rsplit("/", 1)[1]
        if not path.exists():
            if offline:
                raise FileNotFoundError(f"Place {url} at {path} first")
            tmp = path.with_suffix(".part")
            for attempt in range(3):
                try:
                    req = urllib.request.Request(url, headers={"User-Agent": "muscle-aging/1.0"})
                    with urllib.request.urlopen(req, timeout=100) as src, tmp.open("wb") as dst:
                        shutil.copyfileobj(src, dst)
                    check_gzip(tmp)
                    tmp.replace(path)
                    break
                except (OSError, EOFError):
                    tmp.unlink(missing_ok=True)
                    if attempt == 2:
                        raise
                    time.sleep(2 ** attempt)
        check_gzip(path)
        digest = sha256(path)
        if key in expected and digest != expected[key]:
            raise ValueError(f"Changed {key} file. Inspect source before refreshing the lock.")
        paths[key], fingerprints[key] = path, digest
    if not lock.exists():
        lock.write_text(json.dumps(fingerprints, indent=2) + "\n")
    return paths, fingerprints


def block(path, label):
    """Retain only the table and sample metadata. Reject truncated downloads."""
    meta, lines = {}, []
    start = f"!{label}_table_begin"
    end = f"!{label}_table_end"
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as stream:
        for line in stream:
            if line.strip().lower() == start:
                break
            if line.startswith("!Sample_"):
                key, *fields = next(csv.reader([line], delimiter="\t"))
                meta.setdefault(key, []).append(fields)
        else:
            raise ValueError(f"Cannot find {start}")
        for line in stream:
            if line.strip().lower() == end:
                break
            if line.strip():
                lines.append(line)
        else:
            raise ValueError(f"Cannot find {end}")
    frame = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str,
                        keep_default_na=False, quoting=csv.QUOTE_MINIMAL)
    return meta, frame


def verify_samples(meta, columns):
    ids = meta["!Sample_geo_accession"][0]
    titles = meta["!Sample_title"][0]
    ref = pd.read_csv(DATA / "cohort.csv").set_index("gsm")
    if len(ids) != 36 or set(ids) != set(ref.index) or ids != list(columns):
        raise ValueError("Missing, duplicate or misaligned sample identifiers")
    ref = ref.loc[ids]
    if ref.title.tolist() != titles or ref.participant.nunique() != 36:
        raise ValueError("GEO titles or subject identities disagree with the manifest")
    if set(meta["!Sample_platform_id"][0]) != {"GPL570"}:
        raise ValueError("Unexpected platform")
    for i, row in enumerate(ref.itertuples()):
        traits = {}
        for values in meta.get("!Sample_characteristics_ch1", []):
            k, _, v = values[i].partition(":")
            traits[k.strip().lower()] = v.strip().lower()
        age = traits.get("age", "").split()[0:1]
        gender = traits.get("gender", traits.get("sex", ""))
        codes = {"M": {"men", "man", "male", "m"}, "F": {"women", "woman", "female", "f"}}
        if age != [row.age_group.lower()] or gender not in codes[row.sex]:
            raise ValueError(f"Age/sex metadata conflict at {row.Index}: {traits}")
    counts = ref.groupby(["age_group", "sex"]).size().to_dict()
    if counts != {("Young","F"):8, ("Young","M"):7, ("Old","F"):11, ("Old","M"):10}:
        raise ValueError(f"Unexpected cohort {counts}")
    return ref


def read_matrix(path):
    meta, values = block(path, "series_matrix")
    values = values.set_index("ID_REF")
    cohort = verify_samples(meta, values.columns)
    signal = values.apply(pd.to_numeric, errors="raise")
    arr = signal.to_numpy()
    if signal.index.has_duplicates or len(signal) < 50000 or not np.isfinite(arr).all():
        raise ValueError("Incomplete or non-unique probe matrix")
    if arr.min() < 0 or np.quantile(arr, 0.99) < 100:
        raise ValueError("Expected nonnegative, unlogged MAS 5.0 signals")
    return cohort, np.log2(signal + 1.0)


def annotation(path):
    _, ann = block(path, "platform")
    ann.columns = [col.strip().lower().replace("_", " ") for col in ann]
    symbols = ann.set_index("id")["gene symbol"].str.strip()
    if symbols.index.has_duplicates:
        raise ValueError("Repeated GPL570 probe ID")
    # Restrict to a single unambiguous gene symbol per probe set.
    valid = symbols.str.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
    return symbols[valid & ~symbols.index.str.startswith("AFFX-")].str.upper()


def summarize_probes(log_signal, mapping):
    probes = log_signal.index.intersection(mapping.index)
    labels = mapping.loc[probes].rename("gene")
    work = log_signal.loc[probes]
    median = work.groupby(labels).median()
    median = median.loc[median.std(axis=1) > 1e-10]
    # Alternate summary picked without inspecting age effects.
    strongest = work.mean(axis=1).groupby(labels).idxmax()
    alt = work.loc[strongest.values].copy()
    alt.index = strongest.index
    return median, alt.reindex(median.index), labels
