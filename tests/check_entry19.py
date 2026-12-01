"""Check entry 19: placements held in less memory (run_t1.py v0.3, run_t2.py v0.2; PROTOCOL.md section 10,
entry 19).

VSEARCH keeps every tied top hit, and T4's short SSU pieces tie with thousands of SILVA sequences: held one
by one as Python objects, with every placement made before, they filled the memory. Now a top hit equal to
one already read is that one object, and placements made before are read only for the queries asked for.

Checked, on finished batches made here with many ties: run_t1.place gives the hits the old reading gave, for
every query and in the same order; equal hits are one object; the memory falls to under a fifth. run_t2's
read_batches gives what the old one gave; with the queries asked for, exactly those of them that were placed,
with the same hits; a query placed in two folders still takes its hits from the first; a folder given twice
is read once. run_t2.placements returns the same hits as before for queries placed earlier, without running
VSEARCH.

Needs only Python (no tools).
"""
import contextlib
import gc
import io
import random
import shutil
import sys
import tempfile
import tracemalloc
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace

here = Path(__file__).parent
sys.path.insert(0, str(here.parent / "scripts"))
import run_t1 as T   # noqa: E402
import run_t2 as RT  # noqa: E402

fails = []


def check(cond, msg):
    if not cond:
        fails.append(msg)


def old_place_hits(bdir):
    """run_t1.py v0.2's reading of finished batches: a new tuple for every line."""
    hits = defaultdict(list)
    for fa in sorted(bdir.glob("batch_*.fa")):
        for line in open(fa.with_suffix(".tsv")):
            q, t, i = line.rstrip("\n").split("\t")
            hits[q].append((t, float(i)))
    return hits


def old_read_batches(dirs):
    """run_t2.py v0.1's read_batches."""
    done, hits = set(), defaultdict(list)
    for d in dirs:
        if not d.exists():
            continue
        for fa in sorted(d.glob("batch_*.fa")):
            tsv = fa.with_suffix(".tsv")
            if not tsv.exists():
                continue
            ids = [line[1:].strip() for line in open(fa) if line.startswith(">")]
            new = [q for q in ids if q not in done]
            done.update(new)
            new = set(new)
            for line in open(tsv):
                q, t, i = line.rstrip("\n").split("\t")
                if q in new:
                    hits[q].append((t, float(i)))
    return done, hits


def batches(d, queries, rng, start=1, per_batch=10, ties=(800, 1200), targets=300):
    """Finished VSEARCH batches in d: per query, many tied top hits over a few hundred targets."""
    d.mkdir(parents=True, exist_ok=True)
    for b, at in enumerate(range(0, len(queries), per_batch), start):
        chunk = queries[at:at + per_batch]
        (d / f"batch_{b:04d}.fa").write_text("".join(f">{q}\nACGT\n" for q in chunk))
        lines = []
        for q in chunk:
            ident = rng.choice(["100.0", "98.5", "97.0", "94.4"])
            for t in rng.sample(range(targets), rng.randint(*ties) // 4):
                lines.append(f"{q}\tSILVA{t:06d}.1.1500\t{ident}\n")
        (d / f"batch_{b:04d}.tsv").write_text("".join(lines))


def measure(fn, *a):
    T.HITS.clear()
    gc.collect()
    tracemalloc.start()
    out = fn(*a)
    size = tracemalloc.get_traced_memory()[0]
    tracemalloc.stop()
    return out, size


tmp = Path(tempfile.mkdtemp(prefix="check_entry19_"))
try:
    rng = random.Random(19)
    queries = [f"q{n:05d}" for n in range(60)]
    bdir = tmp / "t4" / "place_full" / "batches"
    batches(bdir, queries, rng)
    args = SimpleNamespace(vsearch="/nonexistent/vsearch", silva_fasta="/nonexistent/silva.fasta", threads=1)

    # run_t1.place on finished batches: the same hits, shared, in less memory (and no VSEARCH)
    old, old_size = measure(old_place_hits, bdir)
    with contextlib.redirect_stdout(io.StringIO()) as out:
        new, new_size = measure(T.place, {q: "ACGT" for q in queries}, bdir, args, tmp / "vsearch.log")
    n_hits = sum(len(v) for v in old.values())
    check(n_hits > 10_000, f"the batches hold {n_hits} hits")
    check("placing 0 SSU sequences (60 placed before)" in out.getvalue(), f"place: {out.getvalue()!r}")
    check(dict(new) == dict(old), "place: the same hits for every query, in the same order")
    objs = {id(h) for v in new.values() for h in v}
    check(len(objs) == len({h for v in old.values() for h in v}), f"place: {len(objs)} objects for the distinct hits")
    check(all(type(h) is tuple and type(h[1]) is float for v in new.values() for h in v), "place: (str, float) tuples")
    check(new_size * 5 < old_size, f"place: memory {new_size:,} bytes, against {old_size:,} before")
    check(T.hit("SILVA000001.1.1500", "100.0") is T.hit("SILVA000001.1.1500", "100.0")
          and T.hit("SILVA000001.1.1500", "100.0") == ("SILVA000001.1.1500", 100.0), "hit: one object, equal value")

    # run_t2.read_batches: the same as before; with the queries asked for, only those
    d1, d2 = tmp / "t1" / "place" / "batches", tmp / "t2" / "place_full" / "batches"
    first, second = [f"p{n:05d}" for n in range(40)], [f"p{n:05d}" for n in range(30, 70)]   # p30-p39 in both
    batches(d1, first, rng)
    batches(d2, second, rng, start=1)
    dirs = [d1, d2, tmp / "missing" / "batches", d1]
    o_done, o_hits = old_read_batches(dirs)
    n_done, n_hits_ = RT.read_batches(dirs)
    check(n_done == o_done and dict(n_hits_) == dict(o_hits), "read_batches: the same as before")
    check(o_hits["p00035"] == old_read_batches([d1])[1]["p00035"], "a query in two folders: its hits from the first")
    wanted = {"p00003", "p00035", "p00069", "p09999"}
    w_done, w_hits = RT.read_batches(dirs, wanted)
    check(w_done == wanted & o_done and set(w_hits) == w_done, f"read_batches with wanted: {sorted(w_done)}")
    check(all(w_hits[q] == o_hits[q] for q in w_done), "read_batches with wanted: the same hits")
    _, all_size = measure(old_read_batches, dirs)
    _, want_size = measure(RT.read_batches, dirs, wanted)
    check(want_size * 20 < all_size, f"read_batches with wanted: memory {want_size:,} bytes, all {all_size:,}")

    # run_t2.placements: queries placed earlier come back with their hits; nothing for VSEARCH to do
    asked = {q: "ACGT" for q in ("p00001", "p00035", "p00069")}
    with contextlib.redirect_stdout(io.StringIO()) as out:
        got = RT.placements(asked, tmp / "t4b" / "batches", "/nonexistent/silva.fasta", args, tmp / "v.log",
                            also=[d1, d2, d1])
    check(got == {q: o_hits[q] for q in asked}, "placements: the hits placed earlier")
    check("placing 0 SSU sequences (0 placed before)" in out.getvalue(), f"placements: {out.getvalue()!r}")
    check(T.__version__ == "0.3" and RT.__version__ == "0.2", "run_t1.py v0.3, run_t2.py v0.2")
finally:
    shutil.rmtree(tmp, ignore_errors=True)

if fails:
    print("FAIL")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("PASS: check_entry19 (placements: the same hits, equal hits one object, earlier ones only for the "
      "queries asked)")
