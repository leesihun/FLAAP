"""SQLite archive for deterministic FLAAP loads and paired full-history envelopes.

python -m flaap.load_database build loads.sqlite run1 run2
python -m flaap.load_database hull loads.sqlite hull.csv --pair Mb Mt
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sqlite3
import zipfile
from collections import defaultdict
from contextlib import closing, nullcontext
from pathlib import Path

import numpy as np

from .load_cases import COMPONENTS, digest

_SCHEMA = """
CREATE TABLE runs (
    id INTEGER PRIMARY KEY, directory TEXT UNIQUE, model TEXT, mode TEXT,
    config TEXT, config_sha256 TEXT, conditions TEXT, manifest TEXT);
CREATE TABLE series (
    id INTEGER PRIMARY KEY, run_id INTEGER REFERENCES runs, family TEXT, source TEXT,
    station TEXT, method TEXT, axes TEXT, basis TEXT, net INTEGER, symmetry TEXT,
    mass_source TEXT, load_scope TEXT, H REAL, V REAL, cut TEXT,
    UNIQUE(run_id,source,station,method));
CREATE TABLE samples (
    series_id INTEGER REFERENCES series, sample INTEGER, t REAL,
    Fx REAL,Fy REAL,Fz REAL,Mx REAL,My REAL,Mz REAL,Mb REAL,Mt REAL,
    PRIMARY KEY(series_id,sample)) WITHOUT ROWID;
CREATE TABLE decks (sha256 TEXT PRIMARY KEY, content BLOB);
CREATE TABLE hull_decks (
    run_id INTEGER REFERENCES runs, source TEXT, sample INTEGER, deck TEXT,
    sha256 TEXT REFERENCES decks, PRIMARY KEY(run_id,source,sample)) WITHOUT ROWID;
CREATE TABLE peaks (
    series_id INTEGER, sample INTEGER, component TEXT, extreme TEXT, value REAL,
    deck TEXT, deck_sha256 TEXT REFERENCES decks, nodal_resultant REAL,
    PRIMARY KEY(series_id,component,extreme),
    FOREIGN KEY(series_id,sample) REFERENCES samples) WITHOUT ROWID;
CREATE INDEX by_family ON series(family);
CREATE VIEW vectors AS
    SELECT s.*, x.sample,x.t,x.Fx,x.Fy,x.Fz,x.Mx,x.My,x.Mz,x.Mb,x.Mt,
           r.directory,r.config_sha256,r.conditions
    FROM samples x JOIN series s ON x.series_id=s.id JOIN runs r ON s.run_id=r.id;
PRAGMA user_version = 1;
"""


def _artifact(root, name, sha):
    path = (root/name).resolve()
    if path.parent != root or not path.is_file() or digest(path) != sha:
        raise ValueError(f"{root}: missing, changed or external load artifact {name}")
    return path


def _identity(config, data):
    # Conservative grouping. Vary only operating point, excitation and output options.
    skip = {"title", "velocity", "altitude", "mach", "density", "speed_of_sound",
            "gust_gradients", "gust_refine", "fg", "output_dir", "verbose", "plots",
            "loads_all_sets", "loads_hull_sets", "critical_load_sets", "loads_all_gradients", "animation"}
    lines = [s.strip() for s in config.splitlines() if s.strip() and
             not s.lstrip().startswith("%") and s.split()[0] not in skip]
    return [data["model"], data["mode"], data["structure"], sorted(lines),
            {k: v["sha256"] for k, v in data["inputs"].items()},
            data["conditions"].get("aero_method")]


def _family(model, row, cut):
    identity = [model, cut, {k: row[k] for k in (
        "station", "method", "net", "axes", "symmetry", "mass_source", "load_scope", "basis")}]
    return hashlib.sha256(json.dumps(identity, sort_keys=True, allow_nan=False).encode()).hexdigest()


def _check_vector(t, y, peaks):
    if (y.shape != (len(t), len(COMPONENTS)) or np.isinf(y).any() or
            np.any(np.isnan(y).any(0) != np.isnan(y).all(0))):
        raise ValueError("invalid or intermittently missing load components")
    known = [c for c, v in zip(COMPONENTS, y[0]) if np.isfinite(v)]
    expected = {(c, e) for c in known for e in ("max", "min")}
    if not expected or len(peaks) != len(expected):
        raise ValueError("incomplete set of peaks")
    for p in peaks:
        key = (p["component"], p["extreme"])
        if key not in expected:
            raise ValueError(f"duplicate or unknown peak {key}")
        expected.remove(key)
        j = COMPONENTS.index(key[0])
        i = int((np.argmax if key[1] == "max" else np.argmin)(y[:, j]))
        if (p["t"] != t[i] or p["value"] != y[i,j] or
                any(p.get(c) != y[i, COMPONENTS.index(c)] for c in known) or
                set(p).intersection(COMPONENTS) != set(known)):
            raise ValueError(f"inconsistent simultaneous vector at {key}")
        yield i, p


def _insert_run(con, root):
    raw = (root/"case_manifest.json").read_text(encoding="utf8")
    data = json.loads(raw)
    if (data["schema"] != 1 or data["status"] != "ok" or data.get("missing_includes")
            or not all(v is True for v in data["convergence"].values())):
        raise ValueError(f"{root}: failed calculation, missing INCLUDE or inconclusive convergence")
    if not data.get("histories") or not data.get("records"):
        raise ValueError(f"{root}: rerun with loads_output and deterministic station histories")
    config = _artifact(root, "config_resolved.txt", data["config_sha256"]).read_text(encoding="utf8")
    model = _identity(config, data)
    run = con.execute("INSERT INTO runs VALUES(NULL,?,?,?,?,?,?,?)",
                      (str(root), data["model"], data["mode"], config, data["config_sha256"],
                       json.dumps(data["conditions"]), raw)).lastrowid
    groups = defaultdict(list)
    for p in data["records"]:          # totals (trimmed flight + response, loads_total_*) keep no history of their own
        if p["source"] in data["histories"] or not str(p["source"]).startswith("loads_total_"):
            groups[p["source"], p["station"], p["method"]].append(p)
    for source, info in data["histories"].items():
        _artifact(root, source, info["source_sha256"])
        if tuple(info["components"]) != COMPONENTS:
            raise ValueError("unexpected load component ordering")
        with np.load(_artifact(root, info["file"], info["sha256"]), allow_pickle=False) as z:
            t = z["t"]
            if t.ndim != 1 or not t.size or not np.isfinite(t).all() or np.any(np.diff(t) <= 0):
                raise ValueError("invalid load time axis")
            archive = info.get("hull_archive")
            with (zipfile.ZipFile(_artifact(root, archive["file"], archive["sha256"]))
                  if archive else nullcontext()) as zf:
                for deck in info.get("hull_decks", []):
                    i = deck["sample"]
                    if not 0 <= i < len(t) or deck["t"] != t[i]:
                        raise ValueError("wrong hull deck time")
                    content = (zf.read(deck["file"]) if zf else
                               _artifact(root, deck["file"], deck["sha256"]).read_bytes())
                    if hashlib.sha256(content).hexdigest() != deck["sha256"]:
                        raise ValueError("changed hull deck")
                    con.execute("INSERT OR IGNORE INTO decks VALUES(?,?)", (deck["sha256"], content))
                    con.execute("INSERT INTO hull_decks VALUES(?,?,?,?,?)",
                                (run, source, i, deck["file"], deck["sha256"]))
            for entry in info["series"]:
                key = source, entry["station"], entry["method"]
                rows = groups.pop(key, None)
                if not rows:
                    raise ValueError(f"{key}: missing peak metadata")
                y = z[entry["key"]]
                a = rows[0]
                cut = entry["cut"]
                family = _family(model, a, cut)
                if (not a["axes"] or not a["symmetry"] or not a["basis"] or type(a["net"]) is not bool
                        or any(_family(model, p, cut) != family or (a["H"], a["V"]) != (p["H"], p["V"])
                               for p in rows)):
                    raise ValueError(f"{key}: inconsistent or incomplete load basis")
                sid = con.execute("INSERT INTO series VALUES(NULL,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                                  (run, family, *key, a["axes"], a["basis"], a["net"], a["symmetry"],
                                   a["mass_source"], a["load_scope"], a["H"],
                                   a["V"] if a["V"] is not None else data["conditions"].get("velocity"),
                                   json.dumps(cut))).lastrowid
                checked = list(_check_vector(t, y, rows))
                con.executemany("INSERT INTO samples VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                                ((sid, i, float(t[i]), *v.tolist()) for i,v in enumerate(y)))
                for i,p in checked:
                    if p.get("deck"):
                        file = _artifact(root, p["deck"], p["deck_sha256"])
                        con.execute("INSERT OR IGNORE INTO decks VALUES(?,?)", (p["deck_sha256"], file.read_bytes()))
                    con.execute("INSERT INTO peaks VALUES(?,?,?,?,?,?,?,?)",
                                (sid, i, p["component"], p["extreme"], p["value"], p.get("deck"),
                                 p.get("deck_sha256"), p.get("nodal_resultant")))
    if groups:
        raise ValueError("peaks without an associated station history")


def build(target, directories):
    """Create a new archive only. A failed import never leaves a partial result."""
    path = Path(target)
    roots = [Path(d).resolve() for d in directories]
    if not roots or len(set(roots)) != len(roots):
        raise ValueError("expected distinct run directories")
    path.touch(exist_ok=False)
    try:
        with closing(sqlite3.connect(path)) as con, con:
            con.execute("PRAGMA foreign_keys=ON")
            con.executescript(_SCHEMA)
            for root in roots:
                _insert_run(con, root)
            return con.execute("SELECT count(*) FROM samples").fetchone()[0]
    except BaseException:
        path.unlink(missing_ok=True)
        raise

def _vertices(points):
    """Indices of 2-D hull vertices, CCW. Include line endpoints or a singleton."""
    def turn(i, j, k):
        u, v = points[i]
        a, b = points[j]
        x, y = points[k]
        return (a-u)*(y-v) - (b-v)*(x-u)

    def chain(order):
        result = []
        for i in order:
            while len(result) >= 2 and turn(result[-2], result[-1], i) <= 0:
                result.pop()
            result.append(i)
        return result

    order = sorted({p: i for i, p in reversed(list(enumerate(points)))}.values(), key=points.__getitem__)
    if len(order) <= 2:
        return order
    return chain(order)[:-1] + chain(reversed(order))[:-1]


def hulls(db, pair=("Mb", "Mt")):
    """Yield actual sample vectors. A hull segment need not be a flown trajectory."""
    if len(pair) != 2 or len(set(pair)) != 2 or not set(pair) <= set(COMPONENTS):
        raise ValueError("choose two different load components")
    x, y = pair
    with closing(sqlite3.connect(Path(db).resolve().as_uri()+"?mode=ro", uri=True)) as con:
        con.row_factory = sqlite3.Row
        if con.execute("PRAGMA user_version").fetchone()[0] != 1:
            raise ValueError("unsupported load database")
        families = con.execute("SELECT DISTINCT family FROM series ORDER BY family").fetchall()
        for family, in families:
            rows = con.execute(f"""SELECT s.id, x.sample, x.{x}, x.{y}
                FROM series s JOIN samples x ON x.series_id=s.id
                WHERE s.family=? ORDER BY s.id,x.sample""", (family,)).fetchall()
            if any(r[2] is None or r[3] is None for r in rows):
                raise ValueError(f"{family}: missing component in {pair}, cannot form a complete envelope")
            for idx, i in enumerate(_vertices([(r[2],r[3]) for r in rows])):
                sid, sample = rows[i][:2]
                v = con.execute("SELECT * FROM vectors WHERE id=? AND sample=?", (sid,sample)).fetchone()
                decks = [r[0] for r in con.execute(
                    "SELECT DISTINCT deck FROM peaks WHERE series_id=? AND sample=? AND deck IS NOT NULL",
                    (sid, sample))]
                deck = con.execute("SELECT deck FROM hull_decks WHERE run_id=? AND source=? AND sample=?",
                                   (v["run_id"], v["source"], sample)).fetchone()
                if deck:
                    decks.insert(0, deck[0])
                yield dict(vertex=idx, x_axis=x, y_axis=y, **dict(v), decks=json.dumps(decks))


def save_vertices(rows, target):
    if not rows:
        raise ValueError("no station histories")
    with Path(target).open("x", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def write_hulls(db, target, pair=("Mb", "Mt")):
    return save_vertices(list(hulls(db, pair)), target)


def combinations(db, family, terms, extreme="max"):
    """Search every simultaneous sample of one method across one or more stations.

    Each term is (station, component, coefficient). The caller chooses consistent
    units for the coefficients. Each source contributes one governing vector.
    """
    import math
    if extreme not in ("min", "max") or not terms:
        raise ValueError("provide terms and a maximum or minimum")
    weights = {}
    for station, component, weight in terms:
        w = float(weight)
        if component not in COMPONENTS or not math.isfinite(w):
            raise ValueError("unknown component or nonfinite coefficient")
        weights.setdefault(station, np.zeros(len(COMPONENTS)))[COMPONENTS.index(component)] += w
    weights = {s:w for s,w in weights.items() if np.any(w)}
    if not weights:
        raise ValueError("a nonzero combination is required")
    with closing(sqlite3.connect(Path(db).resolve().as_uri()+"?mode=ro", uri=True)) as con:
        con.row_factory = sqlite3.Row
        winners = []
        identities = {}
        for ref in con.execute("SELECT * FROM series WHERE family=? ORDER BY id", (family,)):
            times = None
            value = None
            sources = {}
            for station, w in weights.items():
                s = con.execute("""SELECT * FROM series WHERE run_id=? AND source=?
                        AND station=? AND method=?""",
                        (ref["run_id"], ref["source"], station, ref["method"])).fetchone()
                if (not s or identities.setdefault(station,s["family"]) != s["family"] or
                        any(s[k] != ref[k] for k in ("basis","net","symmetry","mass_source","load_scope"))):
                    raise ValueError(f"{station}: missing or incompatible station history")
                use = np.flatnonzero(w)
                cols = ",".join(COMPONENTS[i] for i in use)
                matrix = np.asarray(con.execute(f"SELECT sample,t,{cols} FROM samples "
                                "WHERE series_id=? ORDER BY sample", (s["id"],)).fetchall(),dtype=float)
                if not matrix.size or not np.isfinite(matrix).all():
                    raise ValueError(f"{station}: missing load component or samples")
                if times is None:
                    times = matrix[:,:2]
                    value = np.zeros(len(times))
                elif not np.array_equal(times,matrix[:,:2]):
                    raise ValueError("inconsistent sample grids")
                value += matrix[:,2:] @ w[use]
                sources[station] = s["id"]
            if not np.isfinite(value).all():
                raise ValueError("nonfinite load combination")
            i = int((np.argmax if extreme=="max" else np.argmin)(value))
            sample, t = int(times[i,0]), float(times[i,1])
            if con.execute("SELECT t FROM samples WHERE series_id=? AND sample=?",
                           (ref["id"], sample)).fetchone()[0] != t:
                raise ValueError("inconsistent reference time")
            deck = con.execute("""SELECT deck FROM hull_decks WHERE run_id=? AND source=? AND sample=?
                     UNION ALL SELECT p.deck FROM peaks p JOIN series s ON p.series_id=s.id
                     WHERE s.run_id=? AND s.source=? AND p.sample=? AND p.deck IS NOT NULL LIMIT 1""",
                    (ref["run_id"], ref["source"], sample)*2).fetchone()
            winners.append(dict(id=ref["id"], run_id=ref["run_id"], source=ref["source"],
                                V=ref["V"], H=ref["H"], t=t, sample=sample,
                                value=float(value[i]), deck=bool(deck), stations=sources))
    if not winners:
        raise ValueError("unknown load family")
    return sorted(winners, key=lambda row:row["value"], reverse=extreme=="max")


def deck_bytes(db, series_id, sample):
    """Export one archived external nodal load set, without reading the original run."""
    with closing(sqlite3.connect(Path(db).resolve().as_uri()+"?mode=ro", uri=True)) as con:
        row = con.execute("""
            SELECT h.deck,d.sha256,d.content FROM series s JOIN hull_decks h
              ON s.run_id=h.run_id AND s.source=h.source JOIN decks d ON h.sha256=d.sha256
            WHERE s.id=? AND h.sample=?
            UNION ALL
            SELECT p.deck,d.sha256,d.content FROM series s JOIN series other
              ON s.run_id=other.run_id AND s.source=other.source
              JOIN peaks p ON p.series_id=other.id JOIN decks d ON p.deck_sha256=d.sha256
            WHERE s.id=? AND p.sample=? LIMIT 1""", (series_id, sample)*2).fetchone()
    if not row:
        raise ValueError("no nodal load set archived for this series and sample")
    name, sha, content = row
    if hashlib.sha256(content).hexdigest() != sha:
        raise ValueError("archived deck checksum mismatch")
    return name, sha, content


def extract_deck(db, series_id, sample, target):
    name, sha, content = deck_bytes(db, series_id, sample)
    if Path(target).suffix.lower() != Path(name).suffix.lower():
        raise ValueError(f"expected an output file with suffix {Path(name).suffix}")
    with Path(target).open("xb") as f:
        f.write(content)
    return sha


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    cmd = parser.add_subparsers(dest="command", required=True)
    create = cmd.add_parser("build")
    create.add_argument("db")
    create.add_argument("directories", nargs="+")
    export = cmd.add_parser("hull")
    export.add_argument("db")
    export.add_argument("csv")
    export.add_argument("--pair", nargs=2, choices=COMPONENTS, default=("Mb", "Mt"))
    extract = cmd.add_parser("extract")
    extract.add_argument("db")
    extract.add_argument("series_id", type=int)
    extract.add_argument("sample", type=int)
    extract.add_argument("target")
    args = parser.parse_args()
    if args.command == "build":
        print(build(args.db, args.directories), "station samples")
    elif args.command == "extract":
        print(extract_deck(args.db, args.series_id, args.sample, args.target))
    else:
        print(write_hulls(args.db, args.csv, args.pair), "vertices")
