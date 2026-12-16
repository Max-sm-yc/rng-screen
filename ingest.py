"""Discover open-access papers, cache supplements and screen them offline."""
import argparse
import xml.etree.ElementTree as ET
from io import BytesIO
from zipfile import ZipFile, ZipInfo
import hashlib
import json
import re
import time
from datetime import datetime, timezone
from http.client import IncompleteRead
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.error import HTTPError
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen

from screen import Bank, FORMATS, LIMIT, batch, checked

BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest"
DEFAULT_QUERY = 'JOURNAL:"Nat Commun"'
PMCID = re.compile(r"PMC[0-9]{1,12}")


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    tmp.write_bytes(data)
    tmp.replace(path)


def save(path, obj):
    write(path, (json.dumps(obj, indent=2, allow_nan=False) + "\n").encode())


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def fetch(url, limit=LIMIT):
    for attempt in range(3):
        time.sleep(0.5)
        try:
            with urlopen(Request(url, headers={"User-Agent": "rng-screen/1.0"}), timeout=90) as response:
                size = int(response.headers.get("Content-Length", -1))
                if size > limit:
                    raise ValueError("response too large")
                raw = response.read(limit + 1)
                if len(raw) > limit:
                    raise ValueError("response too large")
                if size >= 0 and len(raw) != size:
                    raise IncompleteRead(raw)
                return raw
        except (OSError, IncompleteRead) as exc:
            if attempt == 2:
                raise
            delay = 2 ** (attempt + 1)
            if isinstance(exc, HTTPError):
                if exc.code not in (408, 429, 500, 502, 503, 504):
                    raise
                retry = exc.headers.get("Retry-After", "")
                if retry.isdigit():
                    delay = max(delay, int(retry))
            time.sleep(delay)


def discover(query, limit, get=fetch):
    cursor = "*"
    visited, seen = set(), set()
    while cursor and cursor not in visited:
        visited.add(cursor)
        params = urlencode(dict(query=f"({query}) AND OPEN_ACCESS:Y AND HAS_SUPPL:Y sort_date:y",
                                format="json", pageSize=min(limit, 100),
                                cursorMark=cursor))
        page = json.loads(get(f"{BASE}/search?{params}", 8 << 20))
        rows = page["resultList"]["result"]
        if not rows:
            break
        for row in rows:
            key = row.get("pmcid") or ""
            if not PMCID.fullmatch(key) or key in seen:
                continue
            seen.add(key)
            yield {k: row.get(k) for k in ("pmcid", "doi", "title", "firstPublicationDate")}
            if len(seen) >= limit:
                return
        cursor = page.get("nextCursorMark")


S3 = "https://pmc-oa-opendata.s3.amazonaws.com/"


def supplements(key, get):
    """Request only supported objects from the highest numbered PMC version."""
    listing = S3 + "?list-type=2&prefix=" + key + "."
    url = listing
    versions = {}
    for _ in range(10):
        page = ET.fromstring(get(url, 8 << 20))
        for entry in page.findall("{*}Contents"):
            name = entry.findtext("{*}Key")
            match = re.fullmatch(re.escape(key) + r"\.(\d+)/(.+)", name)
            if not match:
                continue
            files = versions.setdefault(int(match[1]), [])
            if Path(name).suffix.lower() in FORMATS | {".zip"}:
                files.append((name, int(entry.findtext("{*}Size"))))
        if page.findtext("{*}IsTruncated") != "true":
            break
        token = page.findtext("{*}NextContinuationToken")
        if not token:
            raise ValueError("missing continuation token")
        url = listing + "&" + urlencode({"continuation-token": token})
    else:
        raise ValueError("too many listing pages")
    if not versions:
        raise ValueError("no PMC objects")
    files = versions[max(versions)]
    if sum(size for _, size in files) > LIMIT or len(files) > 100:
        raise ValueError("supplement budget exceeded")
    buf = BytesIO()
    with ZipFile(buf, "w") as archive:
        for name, size in files:
            if ".." in name.split("/") or "\\" in name:
                raise ValueError("invalid object name")
            data = get(S3 + quote(name), size)
            if len(data) != size:
                raise ValueError("incomplete object")
            archive.writestr(ZipInfo(name), data)
    return buf.getvalue(), listing


def download(paper, root, refresh, get):
    key = paper["pmcid"]
    if not PMCID.fullmatch(key):
        raise ValueError("invalid PMCID")
    path = root / "cache" / (key + ".zip")
    index = path.with_suffix(".json")
    url = f"{BASE}/{key}/supplementaryFiles?inlineImages=false"
    if not refresh and index.exists() and path.exists() and path.stat().st_size <= LIMIT:
        try:
            meta = json.loads(index.read_text())
            if not isinstance(meta, dict):
                meta = {}
        except (ValueError, OSError):
            meta = {}
        raw = path.read_bytes()
        if digest(raw) == meta.get("sha256") and meta.get("url") in (url, S3 + "?list-type=2&prefix=" + key + "."):
            return raw, dict(meta, cached=True)
    try:
        raw, url = supplements(key, get)
    except (OSError, ValueError, ET.ParseError, IncompleteRead):
        raw = get(url, LIMIT)
    with checked(raw) as archive:
        if archive.testzip() is not None:
            raise ValueError("bad archive CRC")
    meta = dict(url=url, bytes=len(raw), sha256=digest(raw),
                downloaded=datetime.now(timezone.utc).isoformat())
    write(path, raw)
    save(index, meta)
    return raw, dict(meta, cached=False)


def analyze(raw, dest, bank):
    # Never extract untrusted paths. Preserve stable member identities separately.
    members = {}
    with TemporaryDirectory() as tmp, checked(raw) as archive:
        for i, info in enumerate(archive.infolist()):
            ext = Path(info.filename).suffix.lower()
            if info.is_dir() or ext not in FORMATS | {".zip"}:
                continue
            name = re.sub(r"[^A-Za-z0-9_.-]", "_", Path(info.filename).stem)[:100]
            local = f"{i:05d}_{name}{ext}"
            members[local] = info.filename
            (Path(tmp) / local).write_bytes(archive.read(info))
        hits, log = batch(Path(tmp), dest, bank)
    for hit in hits:
        base, sep, nested = hit["file"].partition("!")
        hit["source_member"] = members[base] + sep + nested
    return hits, log, members


def run(query, limit, root, bank, refresh=False, get=fetch, pmcids=None):
    root.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ")
    dest = root / "reports" / stamp
    dest.mkdir(parents=True)
    report = dict(query=query, limit=limit, papers=[], complete=False)
    queue = []
    try:
        papers = (dict(pmcid=k) for k in dict.fromkeys(pmcids)) if pmcids else discover(query, limit, get)
        for paper in papers:
            record = dict(paper)
            report["papers"].append(record)
            try:
                raw, meta = download(paper, root, refresh, get)
                record.update(meta)
                hits, log, members = analyze(raw, dest / paper["pmcid"], bank)
                record.update(members=members, errors=sum("error" in r for r in log),
                              hits=len(hits), scanned=sum("runs" in r for r in log))
                record["status"] = ("partial" if record["errors"] else
                                    "review" if hits else
                                    "no_match" if record["scanned"] else "no_supported_files")
                if hits:
                    queue.append(dict(paper, source=meta["url"], archive_sha256=meta["sha256"],
                                      matched_cells=sum(h["matched_cells"] for h in hits), files=hits))
            except Exception as exc:
                record.update(status="failed", error=f"{type(exc).__name__}: {exc}")
            save(dest / "manifest.json", report)
        report["complete"] = True
    except Exception as exc:
        report["discovery_error"] = f"{type(exc).__name__}: {exc}"
    finally:
        queue.sort(key=lambda p: -p["matched_cells"])
        save(dest / "review.json", queue)
        save(dest / "manifest.json", report)
    failures = sum(bool(p.get("error") or p.get("errors")) for p in report["papers"])
    print(f"{len(report['papers'])} papers, {len(queue)} for review, {failures} paper errors. {dest}")
    if "discovery_error" in report:
        print(report["discovery_error"])
    return int(bool(failures or not report["complete"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pmcid", action="append", help="direct PMC ID, repeatable, bypasses search")
    parser.add_argument("--query", default=DEFAULT_QUERY, help="Europe PMC query")
    parser.add_argument("--limit", type=int, default=10, help="maximum unique papers per run")
    parser.add_argument("--root", type=Path, default=Path("runs"))
    parser.add_argument("--refresh", action="store_true", help="re-fetch cached supplements")
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("limit must be positive")
    raise SystemExit(run(None if args.pmcid else args.query, args.limit, args.root, Bank(), args.refresh, pmcids=args.pmcid))
