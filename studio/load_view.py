"""Read-only Studio load views. Build databases exclusively from local completed runs."""
from __future__ import annotations

import csv
import io
from contextlib import closing
import hashlib
import json
from pathlib import Path
import sqlite3
import tempfile
import threading
import uuid

from flaap import load_database as db
from flaap.load_cases import COMPONENTS


def _root(output, name):
    if not isinstance(name, str) or not name or Path(name).name != name or name in (".", ".."):
        raise ValueError("Choose a run from Results.")
    root = (output/name).resolve()
    if root.parent != output.resolve() or root.name != name:
        raise ValueError("Run outside the output library.")
    for key in ("results.txt", "case_manifest.json"):
        if not (root/key).is_file() or (root/key).resolve().parent != root:
            raise ValueError(f"Missing local {key} for {name}. Refresh Results.")
    return root


def _connect(path):
    con = sqlite3.connect(path.resolve().as_uri()+"?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    return closing(con)


class Snapshot:
    """Keep files alive while an active response references this snapshot."""
    def __init__(self, roots):
        self.temp = tempfile.TemporaryDirectory(prefix="flaap_loads_")
        self.path = Path(self.temp.name)/"loads.sqlite"
        self.token = uuid.uuid4().hex
        self.lock = threading.Lock()
        self.roots = roots
        self.n = db.build(self.path, roots)
        self.groups = {}
        with _connect(self.path) as con:
            for r in con.execute("""SELECT family, station, method, axes, basis, net, symmetry, load_scope,
                     mass_source, count(*) AS n FROM vectors GROUP BY family"""):
                self.groups[r["family"]] = dict(r, runs=[], series=0)
            for r in con.execute("SELECT family,run_id FROM series ORDER BY id"):
                g = self.groups[r["family"]]
                g["series"] += 1
                name = roots[r["run_id"]-1].name
                if name not in g["runs"]:
                    g["runs"].append(name)
            self.versions = {i: hashlib.sha256(m.encode()).hexdigest()
                             for i,m in con.execute("SELECT id,manifest FROM runs")}

    def current(self):
        return all(hashlib.sha256((root/"case_manifest.json").read_text(encoding="utf8").encode()).hexdigest()
                   == self.versions[i]
                   for i, root in enumerate(self.roots, 1))

    def envelope(self, pair):
        pair = tuple(pair) if isinstance(pair, list) else ()
        if len(pair) != 2 or any(c not in COMPONENTS for c in pair) or pair[0] == pair[1]:
            raise ValueError("Choose two different load components.")
        with self.lock:
            rows = list(db.hulls(self.path, pair))
            csv = self.csv(pair)
            if not csv.exists():
                db.save_vertices(rows, csv)
        groups = {k: dict(v, vertices=[]) for k,v in self.groups.items()}
        for r in rows:
            point = {k:r[k] for k in ("id", "sample", "t", "V", "H", *COMPONENTS)}
            point["run"] = self.roots[r["run_id"]-1].name
            point["deck"] = bool(json.loads(r["decks"]))
            groups[r["family"]]["vertices"].append(point)
        return dict(token=self.token, samples=self.n, groups=list(groups.values()), pair=pair)

    def csv(self, pair):
        if len(pair) != 2 or any(c not in COMPONENTS for c in pair) or pair[0] == pair[1]:
            raise ValueError("Invalid load components.")
        return self.path.with_name("_".join(pair)+".csv")

    def sample(self, sid, i):
        with _connect(self.path) as con:
            ref = con.execute("SELECT * FROM vectors WHERE id=? AND sample=?", (sid,i)).fetchone()
            if not ref:
                raise ValueError("No such sample.")
            rows = con.execute("""SELECT id,station,axes,method,t,Fx,Fy,Fz,Mx,My,Mz,Mb,Mt
                  FROM vectors WHERE run_id=? AND source=? AND sample=? ORDER BY station, method""",
                               (ref["run_id"], ref["source"], i)).fetchall()
            if any(r["t"] != ref["t"] for r in rows):
                raise ValueError("Time mismatch across stations.")
            return dict(series=sid, sample=i, t=ref["t"], source=ref["source"],
                        conditions=json.loads(ref["conditions"]), config_sha256=ref["config_sha256"],
                        rows=[dict(r) for r in rows])

    def download(self, q):
        kind = q.get("kind")
        if kind == "archive":
            return "FLAAP_loads.sqlite", self.path
        if kind == "csv":
            path = self.csv((q.get("x"),q.get("y")))
            if not path.is_file():
                raise ValueError("Calculate this envelope first.")
            return path.name, path
        if kind == "sample":
            sid, i = int(q.get("series", -1)), int(q.get("sample", -1))
            sample = self.sample(sid, i)
            buf = io.StringIO()
            writer = csv.writer(buf)
            writer.writerow(["source", "sample", "config_sha256", *sample["rows"][0]])
            for row in sample["rows"]:
                writer.writerow([sample["source"], i, sample["config_sha256"], *row.values()])
            return f"simultaneous_{sid}_{i}.csv", buf.getvalue().encode("utf-8-sig")
        if kind == "deck":
            sid, i = int(q.get("series", -1)), int(q.get("sample", -1))
            name, _, content = db.deck_bytes(self.path, sid, i)
            ext = Path(name).suffix.lower()
            if ext not in (".inp", ".bdf"):
                raise ValueError("Unknown deck format.")
            return f"loads_{sid}_{i}{ext}", content
        raise ValueError("Unknown download type.")


class Library:
    def __init__(self):
        self.items = {}
        self.lock = threading.Lock()
        self.build_lock = threading.Lock()

    def lookup(self, token):
        with self.lock:
            snapshot = self.items.pop(str(token), None)
            if not snapshot:
                raise ValueError("Load snapshot expired. Choose Rebuild to read the current results.")
            self.items[snapshot.token] = snapshot
        return snapshot

    def query(self, output, body):
        token = body.get("token")
        if token:
            snap = self.lookup(token)
            if body.get("action") == "combination":
                terms = body.get("terms")
                if not isinstance(terms,list) or any(not isinstance(t,list) or len(t)!=3 or
                        not isinstance(t[0],str) or not isinstance(t[1],str) for t in terms):
                    raise ValueError("Choose a station, component and coefficient per term.")
                rows = db.combinations(snap.path, str(body.get("family")), terms, body.get("extreme"))
                for r in rows:
                    r["run"] = snap.roots[r["run_id"]-1].name
                return dict(rows=rows)
            if body.get("action") == "sample":
                return snap.sample(int(body["series"]), int(body["sample"]))
        else:
            names = body.get("runs")
            if not isinstance(names,list) or not names:
                raise ValueError("Choose a run.")
            roots = [_root(output, n) for n in names]
            with self.build_lock:
                snap = Snapshot(roots)
                if not snap.current():
                    raise ValueError("The runs changed during import. Rebuild the selection.")
                with self.lock:
                    self.items[snap.token] = snap
                    if len(self.items) > 4:
                        self.items.pop(next(iter(self.items)))
        return snap.envelope(body.get("pair", ["Mb","Mt"]))


library = Library()
