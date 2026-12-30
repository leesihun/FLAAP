"""Run the benchmark cases of validation/benchmarks.txt and compare computed with reference values.

    python tools/run_benchmarks.py [--list] [--filter TEXT] [--skip-slow] [--id ID ...] [--json PATH]

Two row kinds (see validation/_benchmarks.py):
  config         each selected config runs once (rows that share a config share the run) through the same launcher
                 call as tools/run_all_configs.py, into output/bench_<id>/ (<id> = first registry row of that
                 run).  The folder is always recomputed, never reused.
  runner script  `python validation/<case>/<script>.py` runs as a child process (timeout 600 s, log in
                 output/bench_<id>/script.log) and the quantity is read from the file the script writes.  The
                 scripts overwrite tracked logs of their case folder, so the top-level files of
                 validation/<case>/output and validation/<case>/input are copied away before the run and
                 restored after the values have been read (files the script created at top level are removed);
                 the names of files that changed are printed and written to the summary.
Prints one line per quantity: id, capability, case, computed, reference, difference %, level, status, seconds.
Status: ok / outside tolerance (tol_basis accuracy), as documented / changed (tol_basis documented deviation),
no tolerance / no reference / failed / skipped (see validation/_benchmarks.py).
Writes output/benchmark_summary.txt (flaap-txt, table benchmarks records) and, with --json PATH, the same
content as JSON.  Exit code 1 if any benchmark failed to run (run error, missing key), 0 otherwise.
"""
from __future__ import annotations

import argparse
import contextlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "validation"))

from _benchmarks import (REGISTRY, evaluate, load_registry, read_source, run_group,  # noqa: E402
                         select_value)
from flaap.io.results_txt import TxtDoc  # noqa: E402

OUT = ROOT / "output"
SUMMARY = OUT / "benchmark_summary.txt"
SCRIPT_TIMEOUT_S = 600
STATUSES = ("ok", "outside tolerance", "as documented", "changed", "no tolerance", "no reference", "failed",
            "skipped")
COLUMNS = ("id", "kind", "task", "capability", "case", "level", "source", "source_loc", "unit", "tol_basis",
           "tol_pct", "doc_diff_pct", "config", "script", "key", "computed", "reference", "diff_pct", "status",
           "detail", "elapsed_s", "output_dir", "n_warnings", "warning", "error", "slow", "note")


def select(rows, filt="", ids=None, skip_slow=False):
    """Split the registry into (selected, skipped-as-slow)."""
    sel, skipped = [], []
    for b in rows:
        if ids and b.id not in ids:
            continue
        hay = " ".join((b.id, b.task, b.capability, b.case, b.where, b.level, b.kind)).lower()
        if filt and filt.lower() not in hay:
            continue
        (skipped if (skip_slow and b.slow) else sel).append(b)
    return sel, skipped


def _fmt(x):
    return "" if x is None else f"{x:.6g}"


def run_one(cfg: Path, outdir: Path):
    """Run one config into outdir (recomputed).  Returns (ok, error text, warnings list).

    The launcher's console lines are captured (kept in <outdir>/log.txt by the launcher itself) so the
    benchmark table stays readable; WARNING lines and ``summary.warnings`` come back as the warnings list."""
    import io

    from flaap.launcher import run_config
    if outdir.exists():
        shutil.rmtree(outdir)
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            res = run_config(cfg, output_dir=outdir, verbose=False)
    except Exception as e:                       # preflight errors raise ValueError
        return False, f"{type(e).__name__}: {e}"[:600], []
    warns = [ln.strip() for ln in buf.getvalue().splitlines() if "WARNING" in ln or "warning:" in ln]
    w = (res.get("summary") or {}).get("warnings") or []
    warns += [w] if isinstance(w, str) else [str(x) for x in w]
    warns = list(dict.fromkeys(warns))
    if res.get("status") != "ok":
        return False, str(res.get("error") or res.get("status"))[:600], warns
    return True, "", warns


# ----------------------------------------------------------------------- runner scripts
@contextlib.contextmanager
def script_sandbox(case_dir: Path):
    """Copy away the top-level files of <case>/output and <case>/input; restore them on exit.

    The script rewrites its tracked logs and figures; the values are read inside the ``with`` block and the
    files are put back at its end (file copy, no git).  Files created at top level are removed.  The yielded
    dict gets ``changed`` (names of top-level files whose content differed after the run, including new
    files) when the block ends.  Run sub-folders are left in place (they are git-ignored)."""
    tmp = Path(tempfile.mkdtemp(prefix="bench_sandbox_", dir=OUT if OUT.exists() else None))
    state: dict = {"changed": []}
    kept = {}
    for sub in ("output", "input"):
        d = case_dir / sub
        if d.is_dir():
            for f in d.iterdir():
                if f.is_file():
                    dst = tmp / sub / f.name
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(f, dst)
                    kept[(sub, f.name)] = dst
    try:
        yield state
    finally:
        changed = []
        for sub in ("output", "input"):
            d = case_dir / sub
            if not d.is_dir():
                continue
            for f in list(d.iterdir()):
                if f.is_file() and (sub, f.name) not in kept:
                    changed.append(f"{sub}/{f.name} (new)")
                    f.unlink()
        for (sub, name), src in kept.items():
            dst = case_dir / sub / name
            if not dst.exists() or dst.read_bytes() != src.read_bytes():
                changed.append(f"{sub}/{name}")
                shutil.copy2(src, dst)
        state["changed"] = sorted(changed)
        shutil.rmtree(tmp, ignore_errors=True)


def run_script(b, outdir: Path):
    """Run the script of row ``b`` as a child process; returns (ok, error text).  Log: <outdir>/script.log."""
    if outdir.exists():
        shutil.rmtree(outdir)
    outdir.mkdir(parents=True)
    argv = b.script_argv
    if not (ROOT / argv[0]).is_file():
        return False, f"script not found: {argv[0]}"
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT)] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
    env["PYTHONIOENCODING"] = "utf-8"
    with open(outdir / "script.log", "w", encoding="utf-8") as fh:
        try:
            p = subprocess.run([sys.executable, *argv], cwd=ROOT, env=env, stdout=fh, stderr=subprocess.STDOUT,
                               timeout=SCRIPT_TIMEOUT_S)
        except subprocess.TimeoutExpired:
            return False, f"timeout after {SCRIPT_TIMEOUT_S} s (script skipped as too slow)"
    if p.returncode != 0:
        tail = (outdir / "script.log").read_text(encoding="utf-8", errors="replace").strip().splitlines()[-3:]
        return False, f"exit code {p.returncode}: " + " | ".join(tail)[:400]
    return True, ""


# ----------------------------------------------------------------------- rows
def table_line(r):
    cap = r["capability"][:34]
    case = r["case"][:30]
    d = "" if r["diff_pct"] is None else f"{r['diff_pct']:+.2f}"
    return (f"{r['id']:<32.32s} {cap:<34s} {case:<30s} {_fmt(r['computed']):>11s} {r['reference']:>11s} "
            f"{d:>8s} {r['level']:<11s} {r['status']:<17s} {r['elapsed_s']:>7.1f}")


def make_row(b, gid, status="failed", secs=None, error=None, warns=()):
    return {"id": b.id, "kind": b.kind, "task": b.task, "capability": b.capability, "case": b.case,
            "level": b.level, "source": b.source, "source_loc": b.source_loc, "unit": b.unit,
            "tol_basis": b.tol_basis, "tol_pct": b.tol_pct, "doc_diff_pct": b.doc_diff_pct,
            "config": b.config, "script": b.script, "key": b.key, "computed": None,
            "reference": b.reference_text, "diff_pct": None, "status": status, "detail": "",
            "elapsed_s": None if secs is None else round(secs, 2),
            "output_dir": None if status == "skipped" else f"output/bench_{gid}",
            "n_warnings": None if status == "skipped" else len(warns),
            "warning": warns[0][:200] if warns else None, "error": error, "slow": b.slow, "note": b.note}


def run_benchmarks(rows, groups, log=print, rewritten=None):
    """Run the selected benchmarks, one run (config or script) at a time; returns the result rows in the order
    of ``rows``.  ``rewritten`` (dict, optional) collects {script group id: [tracked files that changed]}."""
    by_group: dict[str, list] = {}
    for b in rows:
        by_group.setdefault(groups[b.id], []).append(b)
    done = {}
    for gid, grp in by_group.items():
        first = grp[0]
        outdir = OUT / f"bench_{gid}"
        t0 = time.time()
        sandbox = script_sandbox(first.case_dir) if first.is_script else contextlib.nullcontext({"changed": []})
        with sandbox as sb:
            if first.is_script:
                ok, err = run_script(first, outdir)
                warns = []
            else:
                ok, err, warns = run_one(first.config_path, outdir)
            secs = time.time() - t0
            for b in grp:
                r = make_row(b, gid, "failed", secs, err or None, warns)
                if ok:
                    try:
                        doc = read_source(b.result_path(outdir), b.key)
                        r["computed"] = select_value(doc, b.key) * b.scale
                        r.update({k: v for k, v in evaluate(b, r["computed"]).items() if k != "computed"})
                    except (OSError, KeyError, ValueError, IndexError) as e:
                        r["status"] = "failed"
                        r["error"] = f"{type(e).__name__}: {e}"[:300]
                done[b.id] = r
                log(table_line(r) + (f"\n{'':>8s}{str(r['error']).splitlines()[-1][:160]}" if r["error"] else "")
                    + (f"\n{'':>8s}{r['detail']}" if r["status"] in ("changed",) else ""))
        if first.is_script and rewritten is not None:
            rewritten[gid] = sb["changed"]
        if first.is_script and sb["changed"]:
            log(f"{'':>8s}script {first.script}: rewrote {len(sb['changed'])} tracked file(s), restored: "
                + ", ".join(sb["changed"]))
    return [done[b.id] for b in rows]


def write_summary(results, skipped, path=SUMMARY, json_path=None, total_s=None, rewritten=None):
    rows = results + [make_row(b, b.id, "skipped") for b in skipped]
    counts = {s: sum(r["status"] == s for r in rows) for s in STATUSES}
    stamp = time.strftime("%Y-%m-%d %H:%M")
    one = lambda e: str(e).strip().splitlines()[-1][:200] if e else None  # noqa: E731
    for r in rows:
        r["warning"] = one(r.get("warning"))
        r["error"] = one(r.get("error"))
    files = {k: v for k, v in (rewritten or {}).items() if v}
    doc = TxtDoc("benchmark_summary", "benchmark run: computed against reference value (tools/run_benchmarks.py)")
    doc.kv("created", stamp)
    doc.kv("registry", REGISTRY.relative_to(ROOT).as_posix())
    doc.kv("benchmarks", len(rows))
    for st in STATUSES:
        doc.kv("n_" + st.replace(" ", "_"), counts[st])
    if total_s is not None:
        doc.kv("total_s", round(total_s, 1))
    doc.kv("script_files_rewritten", "; ".join(f"{k}: {', '.join(v)}" for k, v in files.items()) or "none")
    cols = {k: [None if r.get(k) == "" else r.get(k) for r in rows] for k in COLUMNS}
    cols["slow"] = [bool(r.get("slow")) for r in rows]
    doc.table("benchmarks", cols, kind="records",
              note="computed = value of `key` in <output_dir>/results.txt (config rows) or in the file named by the\n"
                   "registry result_file (runner script rows) x scale; diff_pct = (computed - reference) / |reference| * 100;\n"
                   "status: ok / outside tolerance (tol_basis accuracy), as documented / changed (documented deviation,\n"
                   "detail = doc -> now, signed percent)")
    Path(path).parent.mkdir(exist_ok=True)
    doc.write(path)
    if json_path:
        Path(json_path).parent.mkdir(parents=True, exist_ok=True)
        payload = {"created": stamp, "registry": REGISTRY.relative_to(ROOT).as_posix(), "total_s": total_s,
                   "counts": counts, "script_files_rewritten": files, "benchmarks": rows}
        Path(json_path).write_text(json.dumps(payload, indent=1, default=str, allow_nan=False), encoding="utf-8")
    return counts


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--list", action="store_true", help="list the selected benchmarks and exit (nothing runs)")
    ap.add_argument("--filter", default="", help="substring of id / task / capability / case / config / level / kind")
    ap.add_argument("--skip-slow", action="store_true", help="skip benchmarks flagged slow (> ~120 s)")
    ap.add_argument("--id", nargs="+", default=None, metavar="ID", help="run only these benchmark ids")
    ap.add_argument("--summary", default=str(SUMMARY), help="summary file to write (default output/benchmark_summary.txt)")
    ap.add_argument("--json", default=None, metavar="PATH", help="also write the summary as JSON (for Studio)")
    a = ap.parse_args(argv)

    rows = load_registry()
    if a.id:
        unknown = [i for i in a.id if i not in {b.id for b in rows}]
        if unknown:
            print("unknown benchmark id(s): " + ", ".join(unknown), file=sys.stderr)
            return 2
    sel, skipped = select(rows, a.filter, set(a.id) if a.id else None, a.skip_slow)
    groups = run_group(rows)

    if a.list:
        print(f"{'id':<32s} {'kind':<13s} {'task':<14s} {'capability':<34s} {'case':<30s} {'ref':>11s} {'level':<11s} "
              f"{'basis':<9s} {'slow':<4s} runs")
        for b in sel + skipped:
            print(f"{b.id:<32.32s} {b.kind:<13s} {b.task:<14s} {b.capability[:34]:<34s} {b.case[:30]:<30s} "
                  f"{b.reference_text:>11s} {b.level:<11s} {b.tol_basis[:9]:<9s} {'slow' if b.slow else '':<4s} "
                  f"{b.where}")
        print(f"{len(sel) + len(skipped)} benchmarks, {len({b.run_key for b in sel + skipped})} runs "
              f"({len({b.config for b in sel + skipped if not b.is_script})} configs, "
              f"{len({b.script for b in sel + skipped if b.is_script})} scripts), "
              f"{sum(b.slow for b in sel + skipped)} flagged slow")
        return 0

    if not sel:
        print("no benchmark selected", file=sys.stderr)
        return 2
    print(f"{'id':<32s} {'capability':<34s} {'case':<30s} {'computed':>11s} {'reference':>11s} {'diff %':>8s} "
          f"{'level':<11s} {'status':<17s} {'sec':>7s}", flush=True)
    t0 = time.time()
    rewritten: dict = {}
    results = run_benchmarks(sel, groups, log=lambda s: print(s, flush=True), rewritten=rewritten)
    for b in skipped:
        print(f"{b.id:<32.32s} skipped (slow)")
    total = time.time() - t0
    count = write_summary(results, skipped, a.summary, a.json, total, rewritten)
    print(f"{len(results)} benchmarks: " + ", ".join(f"{n} {s}" for s, n in count.items() if n and s != "skipped")
          + (f", {len(skipped)} skipped" if skipped else "") + f"; {total:.0f} s -> {a.summary}")
    return 1 if any(r["status"] == "failed" for r in results) else 0


if __name__ == "__main__":
    sys.exit(main())
