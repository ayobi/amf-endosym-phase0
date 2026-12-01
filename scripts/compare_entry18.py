#!/usr/bin/env python3
"""Entry 18 on real data: SSUplex in parts against one SSUplex run (PROTOCOL.md section 10, entry 18).

Takes a run whose route T4 finished with a single SSUplex run (WORKDIR/t4/route/<run>/). Writes its pieces as
FASTA again, as the route does, puts them through SSUplex in parts of --part-reads reads, as
run_stage0a_m.py v0.2 does past 50 million, and compares with the single run: the same bacterial read names
in the same order, the same total and the same reads per origin. --part-reads must be a whole number of
SSUplex's batches (10,000) and below the run's read count, so that the run is cut into parts. Work files go to
WORKDIR/entry18/<run>/ and are removed when the two agree.

Writes entry18/ENTRY18.md in the repository (commit it).

Usage:
  conda activate phase0-reads
  python scripts/compare_entry18.py --workdir ~/phase0-data --run SRR12881897 --part-reads 1000000 --threads 16
"""

import argparse
import datetime as dt
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPTS))
import get_marker_databases as DB  # noqa: E402
import run_stage0a_m as M2         # noqa: E402

__version__ = "0.1"


def compare(args, work, wd, db):
    """Per mate file of the run: the single run's results and those in parts, side by side."""
    a = json.loads((wd / "assign" / args.run / "assign.json").read_text())
    src = wd / "route" / args.run
    if not (src / "route.json").exists():
        raise RuntimeError(f"{src} holds no finished route: pick a run T4 has routed")
    scratch = work / "entry18" / args.run
    shutil.rmtree(scratch, ignore_errors=True)
    scratch.mkdir(parents=True)
    rows = []
    for inp in a["inputs"]:
        p = Path(inp["path"])
        if not p.is_file() or p.stat().st_size != inp["bytes"]:
            raise RuntimeError(f"{p} is missing or is not the file T4 assigned")
        stem = p.name.split(".")[0]
        one = json.loads((src / f"{stem}.ssuplex.json").read_text())
        if one.get("ssuplex_parts", 1) != 1:
            raise RuntimeError(f"T4 ran SSUplex on {stem} in parts: pick a run it ran in one go")
        one_names = M2.read_names(src / f"{stem}.ssu_names.txt")
        fa = scratch / f"{stem}.reads.fasta"
        n_fa = M2.mate_fasta(p, fa, inp["reads"])
        if n_fa != one["reads"]:
            raise RuntimeError(f"{stem}: {n_fa} reads written now, {one['reads']} when T4 ran SSUplex")
        if n_fa <= args.part_reads:
            raise ValueError(f"{stem} has {n_fa:,} reads: give --part-reads below that, so it is cut into parts")
        names, info = M2.ssuplex_names(fa, n_fa, stem, scratch, args, db, scratch / "tools.log", args.part_reads)
        fa.unlink(missing_ok=True)
        moved = sum(1 for x, y in zip(one_names, names) if x != y) + abs(len(one_names) - len(names))
        rows.append({"stem": stem, "reads": n_fa, "parts": info.get("ssuplex_parts", 1),
                     "one": one["per_origin"], "parts_counts": info["per_origin"],
                     "names_same": names == one_names, "names_one": len(one_names), "names_parts": len(names),
                     "only_one": len(set(one_names) - set(names)), "only_parts": len(set(names) - set(one_names)),
                     "moved": moved})
    return rows, scratch


def report(rows, args, versions):
    same = all(r["names_same"] and r["one"] == r["parts_counts"] for r in rows)
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    out = ["# Entry 18: SSUplex in parts against one SSUplex run", "",
           f"Made by compare_entry18.py v{__version__} (run_stage0a_m.py v{M2.__version__}) on {now}, with SSUplex "
           f"{versions['ssuplex']} (HMMER {versions['hmmer']}).", "",
           f"Run: **{args.run}**. The single run is T4's route (`WORKDIR/t4/route/{args.run}/`). In parts: "
           f"{args.part_reads:,} reads each, a whole number of SSUplex's batches of {M2.SSUPLEX_BATCH:,}.", "",
           "| File | Reads | Parts | Bacterial reads, one run | In parts | Same names, same order |",
           "|---|---:|---:|---:|---:|---|"]
    for r in rows:
        out.append(f"| {r['stem']} | {r['reads']:,} | {r['parts']} | {r['names_one']:,} | {r['names_parts']:,} | "
                   + ("yes" if r["names_same"] else
                      f"**no**: {r['only_one']} only in one run, {r['only_parts']} only in parts, "
                      f"{r['moved']} positions differ") + " |")
    out += ["", "Reads per origin:", "", "| File | Origin | One run | In parts |", "|---|---|---:|---:|"]
    for r in rows:
        for k in list(r["one"]) + [x for x in r["parts_counts"] if x not in r["one"]]:
            a, b = r["one"].get(k, 0), r["parts_counts"].get(k, 0)
            out.append(f"| {r['stem']} | {k} | {a:,} | {b:,}" + ("" if a == b else " **differs**") + " |")
    out += ["", f"**Result: {'the same' if same else 'NOT the same'}.**", ""]
    return "\n".join(out), same


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--run", required=True, help="a run T4 has routed with one SSUplex run")
    ap.add_argument("--part-reads", type=int, default=1_000_000, help="reads per part [1000000]")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--work-name", default="t4", help="T4's work files are in WORKDIR/<this> [t4]")
    ap.add_argument("--ssuplex", default="ssuplex")
    ap.add_argument("--conda", default=os.environ.get("CONDA_EXE") or shutil.which("conda"))
    ap.add_argument("--singlem-env", default="phase0-markers")
    ap.add_argument("--out", default="entry18/ENTRY18.md", help="the report to commit [entry18/ENTRY18.md]")
    args = ap.parse_args(argv)
    work = Path(args.workdir).expanduser()
    try:
        if args.part_reads <= 0 or args.part_reads % M2.SSUPLEX_BATCH:
            raise ValueError(f"--part-reads {args.part_reads} is not a whole number of SSUplex's batches "
                             f"of {M2.SSUPLEX_BATCH}")
        db = json.loads((work / "db" / "manifest.json").read_text())
        versions = DB.check_versions(args)
        if versions != db["versions"]:
            raise RuntimeError(f"the tools here ({versions}) are not those get_marker_databases.py checked "
                               f"({db['versions']})")
        rows, scratch = compare(args, work, work / args.work_name, db)
    except (OSError, KeyError, ValueError, RuntimeError, subprocess.CalledProcessError) as e:
        print(f"Cannot check: {e}", file=sys.stderr)
        return 1
    text, same = report(rows, args, versions)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    M2.write_atomic(out, text)
    if same:
        shutil.rmtree(scratch, ignore_errors=True)
    print(f"{args.run}: {'the same' if same else 'NOT the same'} in parts as in one run -> {out}"
          + ("" if same else f" (work files kept in {scratch})"))
    return 0 if same else 1


if __name__ == "__main__":
    sys.exit(main())
