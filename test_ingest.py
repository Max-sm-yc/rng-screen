import io
import json
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from ingest import Bank, discover, run, supplements


def archive(name, raw):
    buf = io.BytesIO()
    with ZipFile(buf, "w") as z:
        z.writestr(name, raw)
    return buf.getvalue()


class IngestTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.bank = Bank([42], 32)
        values = np.random.RandomState(42).random(100)
        self.data = archive("../table.csv", "\n".join(map(str, values)).encode())

    def test_paging(self):
        pages = iter([["PMC1", "PMC1", "../bad"], ["PMC2", "PMC3"]])

        def get(url, limit):
            rows = [{"pmcid": v} for v in next(pages)]
            return json.dumps(dict(resultList=dict(result=rows), nextCursorMark="next"))

        self.assertEqual([r["pmcid"] for r in discover("test", 2, get)], ["PMC1", "PMC2"])

    def test_pipeline_and_repair(self):
        calls = []

        def get(url, limit):
            calls.append(url)
            if "/search?" in url:
                return b'{"resultList":{"result":[{"pmcid":"PMC1","doi":"10.1/a"}]}}'
            if "list-type" in url:
                return (f"<ListBucketResult><Contents><Key>PMC1.1/old.csv</Key><Size>8</Size>"
                        f"</Contents><Contents><Key>PMC1.2/table.zip</Key><Size>{len(self.data)}"
                        "</Size></Contents></ListBucketResult>").encode()
            self.assertTrue(url.endswith("PMC1.2/table.zip"))
            return self.data

        self.assertEqual(run("test", 1, self.root, self.bank, get=get), 0)
        result = json.loads(next(self.root.glob("reports/*/review.json")).read_text())
        self.assertEqual(result[0]["matched_cells"], 100)
        self.assertEqual(result[0]["doi"], "10.1/a")
        self.assertEqual(len(calls), 3)
        run("test", 1, self.root, self.bank, get=get)
        self.assertEqual(len(calls), 4)
        (self.root / "cache/PMC1.zip").write_bytes(b"bad")
        run("test", 1, self.root, self.bank, get=get)
        self.assertEqual(len(calls), 7)

    def test_partial_and_fallback(self):
        def get(url, limit):
            if "supplementaryFiles" in url and "PMC2/" in url:
                return self.data
            raise OSError("unavailable")

        self.assertEqual(run(None, 2, self.root, self.bank, get=get, pmcids=["PMC1", "PMC2"]), 1)
        result = json.loads(next(self.root.glob("reports/*/review.json")).read_text())
        self.assertEqual(result[0]["pmcid"], "PMC2")
        self.assertFalse((self.root / "cache/PMC1.zip").exists())

    def test_size_guard(self):
        with self.assertRaises(ValueError):
            supplements("PMC1", lambda *_: b"<ListBucketResult><Contents><Key>PMC1.1/data.csv</Key>"
                        b"<Size>500000000</Size></Contents></ListBucketResult>")

    def test_failed_search(self):
        self.assertEqual(run("query", 1, self.root, self.bank, get=lambda *_: b"invalid"), 1)
        report = json.loads(next(self.root.glob("reports/*/manifest.json")).read_text())
        self.assertFalse(report["complete"])
        self.assertIn("discovery_error", report)
