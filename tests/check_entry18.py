"""Check entry 18: SSUplex in parts (run_stage0a_m.py v0.2, compare_entry18.py v0.1; PROTOCOL.md section 10,
entry 18).

Part 1, run_stage0a_m.py. SSUplex holds its whole input in memory. A FASTA of more than SSUPLEX_PART reads goes through it in parts,
each a whole number of its nhmmer batches, and the parts are merged into the files one run writes. The
SSUplex stand-in here scores reads in batches, as SSUplex does, and a read's call depends on its batch (like
an nhmmer E-value, which depends on the size of the batch it is scored in). So the parts give the calls of a
single run only if they keep the batches whole. Batches of 10 reads stand in for SSUplex's 10,000.

Checked: in parts, the same bacterial names in the same order, the same bacteria.fasta byte for byte, the same
total and reads per origin, and the parts recorded; each part is a whole number of batches, and parts that
split batches would give other calls (so the check can fail); a FASTA of exactly SSUPLEX_PART reads, or
fewer, is one run, as before; a part killed on the way (exit -9) writes nothing, and the rerun runs only the
parts not done; parts of another size start again; a part size that is not a whole number of batches, a part
that loses a read and a FASTA longer than its count are refused, with nothing written; a rerun calls no tool.

Part 2, compare_entry18.py on a T4 work folder whose route ran SSUplex once: in parts it reports the same and
removes its work files; a single run whose names are in another order is reported as not the same (exit 1,
work files kept); a part size that is not whole batches or not below the run's reads, a run with no finished
route and a run T4 already did in parts are refused.

Needs only Python (no tools).
"""
import contextlib
import io
import json
import os
import random
import shutil
import stat
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

here = Path(__file__).parent
sys.path.insert(0, str(here.parent / "scripts"))
import get_marker_databases as DB  # noqa: E402
import run_stage0a_m as M2  # noqa: E402
import compare_entry18 as CE  # noqa: E402

fails = []


def check(cond, msg):
    if not cond:
        fails.append(msg)


FAKE_SSUPLEX = r'''#!/usr/bin/env python3
# SSUplex 0.2.0 stand-in: same options, outputs and summary format. Reads are scored in batches of
# FAKE_BATCH, taken in order from the start of the input, and a read's call depends on its batch.
import os, signal, sys
a = sys.argv[1:]
if a == ["--version"]:
    print("ssuplex 0.2.0"); sys.exit(0)
inp, prefix = a[a.index("-i") + 1], a[a.index("-o") + 1]
batch = int(os.environ["FAKE_BATCH"])
counter = os.environ["FAKE_COUNTER"]
n = int(open(counter).read()) + 1 if os.path.exists(counter) else 1
open(counter, "w").write(str(n))
lines = open(inp).read().split("\n")
reads = [(lines[i][1:].split()[0], lines[i + 1]) for i in range(0, len(lines) - 1, 2)]
open(os.environ["FAKE_LOG"], "a").write(f"{os.path.basename(inp)} {len(reads)}\n")
if n == int(os.environ.get("FAKE_FAIL_ON", "0")):
    os.kill(os.getpid(), signal.SIGKILL)
if os.environ.get("FAKE_DROP") == str(n):
    reads = reads[:-1]
MOTIFS = (("ACGTTGCA", "bacteria"), ("GGGCCCAA", "eukaryota"), ("TTTAAACC", "mitochondria"))
calls = []
for b in range(0, len(reads), batch):
    chunk = reads[b:b + batch]
    z = sum(len(s) for _, s in chunk)              # the batch's size, as nhmmer's E-values use it
    for name, s in chunk:
        o = "unclassified"
        for motif, origin in MOTIFS:
            if motif in s:
                if (len(s) * 31 + z) % 3:          # passes the cutoff in this batch, or not
                    o = origin
                break
        calls.append((name, s, o))
out = {}
for name, s, o in calls:
    if o not in out:
        out[o] = open(f"{prefix}.{o}.fasta", "w")
    out[o].write(f">{name} origin={o}\n{s}\n")
for fh in out.values():
    fh.close()
with open(f"{prefix}.extraction.tsv", "w") as fh:
    fh.write("read_id\torigin\n" + "".join(f"{n}\t{o}\n" for n, _, o in calls))
order = ["bacteria", "archaea", "eukaryota", "mitochondria", "chloroplast", "unclassified"]
by = {o: sum(1 for c in calls if c[2] == o) for o in order}
with open(f"{prefix}.summary.txt", "w") as fh:
    fh.write("SSUplex v0.2.0 run summary\n===========================\n")
    fh.write(f"input:          {inp}\noutput prefix:  {prefix}\nthreads:        4\nE-value cutoff: 1e-5\n")
    fh.write("min bit score:  0\nmin domains:    1\n\n")
    fh.write(f"total input reads:  {len(calls)}\nclassified reads:   {len(calls) - by['unclassified']}\n")
    fh.write(f"unclassified reads: {by['unclassified']}\n\nPer-origin counts:\n")
    for o in order:
        fh.write(f"  {o:<14} {by[o]:>10}\n")
'''


def stand_in(path, text):
    path.write_text(text)
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return str(path)


def quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


tmp = Path(tempfile.mkdtemp(prefix="check_entry18_"))
try:
    rng = random.Random(18)
    fq = tmp / "SRRX1_pieces.fastq"
    motifs = ["ACGTTGCA", "GGGCCCAA", "TTTAAACC"]
    with open(fq, "w") as fh:
        for i in range(95):
            s = "".join(rng.choice("ACGT") for _ in range(rng.randint(20, 60)))
            if rng.random() < 0.6:
                m, at = rng.choice(motifs), rng.randint(0, len(s))
                s = s[:at] + m + s[at:]
            if i == 41:
                s = ""                                  # a read of length 0: mate_fasta leaves it out
            fh.write(f"@SRRX1_{i} w:f:1.0\n{s}\n+\n{'I' * len(s)}\n")
    fa = tmp / "SRRX1_pieces.reads.fasta"
    n_fa = M2.mate_fasta(fq, fa, 95)
    check(n_fa == 94, f"mate_fasta wrote {n_fa} reads, not 94")
    stem = "SRRX1_pieces"
    log_calls = tmp / "calls.log"
    os.environ.update({"FAKE_BATCH": "10", "FAKE_LOG": str(log_calls)})
    args = SimpleNamespace(ssuplex=stand_in(tmp / "ssuplex", FAKE_SSUPLEX), threads=4)
    db = {"ssuplex_hmm_dir": str(tmp / "hmm")}
    real_batch, M2.SSUPLEX_BATCH = M2.SSUPLEX_BATCH, 10

    def run(name, part_reads, **env):
        """ssuplex_names in rdir tmp/name; returns (names, info) or the exception, and the calls made."""
        rdir = tmp / name
        rdir.mkdir(exist_ok=True)
        log_calls.write_text("")
        os.environ["FAKE_COUNTER"] = str(tmp / f"{name}.counter")
        Path(os.environ["FAKE_COUNTER"]).unlink(missing_ok=True)
        for k in ("FAKE_FAIL_ON", "FAKE_DROP"):
            os.environ.pop(k, None)
        os.environ.update(env)
        try:
            got = quiet(M2.ssuplex_names, fa, n_fa, stem, rdir, args, db, rdir / "tools.log", part_reads)
        except (OSError, ValueError, RuntimeError) as e:
            got = e
        return got, [line.split() for line in log_calls.read_text().splitlines()]

    def files(name):
        return sorted(p.name for p in (tmp / name).iterdir() if p.name not in ("tools.log", "tmp"))

    # one run, as before (the part size is above the reads)
    (names1, info1), calls1 = run("one", 1000)
    check(calls1 == [["SRRX1_pieces.reads.fasta", "94"]], f"one run: calls {calls1}")
    check("ssuplex_parts" not in info1 and info1["reads"] == 94, f"one run: info {info1}")
    check(0 < len(names1) < 94 and info1["per_origin"]["bacteria"] == len(names1), "one run: bacterial reads")
    check(files("one") == [f"{stem}.ssu_names.txt", f"{stem}.ssuplex.bacteria.fasta", f"{stem}.ssuplex.json",
                           f"{stem}.ssuplex.summary.txt"], f"one run: files {files('one')}")

    # exactly the part size: still one run
    (names_eq, info_eq), calls_eq = run("equal", 94)
    check(len(calls_eq) == 1 and names_eq == names1 and "ssuplex_parts" not in info_eq,
          f"94 reads in parts of 94: one run ({calls_eq})")

    # in parts of 30: 30 + 30 + 30 + 4
    (names2, info2), calls2 = run("parts", 30)
    check(calls2 == [["part1.fasta", "30"], ["part2.fasta", "30"], ["part3.fasta", "30"], ["part4.fasta", "4"]],
          f"parts: calls {calls2}")
    check(names2 == names1, "parts: the same bacterial names, in the same order")
    check(info2["per_origin"] == info1["per_origin"] and info2["reads"] == 94, f"parts: counts {info2}")
    check(info2.get("ssuplex_parts") == 4, f"parts: the parts recorded ({info2})")
    check((tmp / "parts" / f"{stem}.ssuplex.bacteria.fasta").read_bytes() ==
          (tmp / "one" / f"{stem}.ssuplex.bacteria.fasta").read_bytes(), "parts: bacteria.fasta byte for byte")
    check(files("parts") == files("one"), f"parts: files {files('parts')}")
    merged = DB.parse_ssuplex_summary(tmp / "parts" / f"{stem}.ssuplex.summary.txt")
    check(merged == {"total": 94, "per_origin": info1["per_origin"]}, f"parts: merged summary {merged}")
    text = (tmp / "parts" / f"{stem}.ssuplex.summary.txt").read_text()
    check("merged from 4 parts (PROTOCOL.md section 10, entry 18)" in text and f"input:          {fa}" in text,
          "parts: the summary says it is merged, and from which FASTA")
    check("4 parts of up to 30 reads (PROTOCOL.md section 10, entry 18)"
          in (tmp / "parts" / "tools.log").read_text(), "parts: the log says so")

    # a rerun calls no tool
    (names_r, _), calls_r = run("parts", 30)
    check(calls_r == [] and names_r == names1, f"rerun: calls {calls_r}")

    # parts that split batches would give other calls: the check above can fail
    M2.SSUPLEX_BATCH = 5
    (names_x, info_x), calls_x = run("split", 15)
    M2.SSUPLEX_BATCH = 10
    check(len(calls_x) == 7 and (names_x != names1 or info_x["per_origin"] != info1["per_origin"]),
          "parts of 15 reads split the stand-in's batches of 10 and should change some calls")

    # a part killed on the way: nothing written; the rerun runs only the parts not done
    got, calls_k = run("killed", 30, FAKE_FAIL_ON="3")
    check(isinstance(got, RuntimeError) and "part 3 of 4 failed (exit -9)" in str(got), f"killed: {got!r}")
    pdir = tmp / "killed" / f"{stem}.ssuplex_parts"
    check(not (tmp / "killed" / f"{stem}.ssuplex.json").exists() and (pdir / "part2.ssuplex.summary.txt").exists()
          and not (pdir / "part3.ssuplex.summary.txt").exists(), "killed: parts 1 and 2 kept, nothing written")
    check(not (pdir / "part1.fasta").exists() and not (pdir / "part1.ssuplex.unclassified.fasta").exists(),
          "killed: a finished part keeps only its summary and bacteria.fasta")
    (names_k, info_k), calls_k = run("killed", 30)
    check(calls_k == [["part3.fasta", "30"], ["part4.fasta", "4"]], f"killed, rerun: calls {calls_k}")
    check(names_k == names1 and info_k["per_origin"] == info1["per_origin"] and not pdir.exists(),
          "killed, rerun: the calls of one run, and the parts removed")

    # parts of another size: start again
    run("resized", 30, FAKE_FAIL_ON="2")
    (names_s, info_s), calls_s = run("resized", 20)
    check([c[1] for c in calls_s] == ["20", "20", "20", "20", "14"], f"resized: calls {calls_s}")
    check(names_s == names1 and info_s["per_origin"] == info1["per_origin"] and info_s["ssuplex_parts"] == 5,
          "resized: the calls of one run")

    # refusals, with nothing written
    got, calls_b = run("badsize", 25)
    check(isinstance(got, ValueError) and "not a whole number of SSUplex's batches of 10" in str(got)
          and calls_b == [] and not (tmp / "badsize" / f"{stem}.ssuplex.json").exists(), f"part size 25: {got!r}")
    got, _ = run("dropped", 30, FAKE_DROP="2")
    check(isinstance(got, RuntimeError) and "SSUplex read 29 of the 30 reads in part 2" in str(got)
          and not (tmp / "dropped" / f"{stem}.ssuplex.json").exists(), f"a part loses a read: {got!r}")
    longer = tmp / "longer.fasta"
    longer.write_bytes(fa.read_bytes() + b">extra\nACGT\n")
    fa_saved, fa = fa, longer
    got, _ = run("longer", 30)
    fa = fa_saved
    check(isinstance(got, RuntimeError) and "holds more than the 94 reads" in str(got)
          and not (tmp / "longer" / f"{stem}.ssuplex.json").exists(), f"a FASTA longer than its count: {got!r}")
    check(M2.__version__ == "0.2" and M2.SSUPLEX_PART == 50_000_000 and real_batch == 10_000
          and M2.SSUPLEX_PART % real_batch == 0, "run_stage0a_m.py v0.2: parts of 50 million, whole batches of 10,000")

    # ===================================================================== part 2 ===
    # compare_entry18.py on a T4 work folder whose route ran SSUplex once
    work = tmp / "work"
    route = work / "t4" / "route" / "SRRX1"
    route.mkdir(parents=True)
    (work / "t4" / "assign" / "SRRX1").mkdir(parents=True)
    (work / "t4" / "assign" / "SRRX1" / "assign.json").write_text(json.dumps(
        {"inputs": [{"path": str(fq), "reads": 95, "bytes": fq.stat().st_size}]}))
    versions = {"ssuplex": "0.2.0", "hmmer": "3.4", "singlem": "0.21.4"}
    (work / "db").mkdir()
    (work / "db" / "manifest.json").write_text(json.dumps({"versions": versions, **db}))
    os.environ["FAKE_COUNTER"] = str(tmp / "t4.counter")
    for k in ("FAKE_FAIL_ON", "FAKE_DROP"):
        os.environ.pop(k, None)
    quiet(M2.ssuplex_names, fa, n_fa, stem, route, args, db, route / "tools.log", 10 ** 9)    # T4's single run
    (route / "route.json").write_text("{}\n")
    CE.DB.check_versions = lambda a: dict(versions)
    out = tmp / "repo" / "entry18" / "ENTRY18.md"

    def compare(*extra):
        err = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(err):
            code = CE.main(["--workdir", str(work), "--run", "SRRX1", "--threads", "4", "--ssuplex", args.ssuplex,
                            "--out", str(out), *extra])
        return code, err.getvalue()

    code, err = compare("--part-reads", "30")
    text = out.read_text() if out.exists() else ""
    check(code == 0 and "**Result: the same.**" in text and "| SRRX1_pieces | 94 | 4 |" in text
          and f"| SRRX1_pieces | bacteria | {len(names1)} | {len(names1)} |" in text, f"compare: {code} {err!r}")
    check(not (work / "entry18" / "SRRX1").exists(), "compare: work files removed when the same")
    names_p = route / f"{stem}.ssu_names.txt"
    good = names_p.read_text()
    lines = good.splitlines()
    names_p.write_text("\n".join(lines[1:] + lines[:1]) + "\n")       # the same names, in another order
    code, err = compare("--part-reads", "30")
    text = out.read_text()
    check(code == 1 and "**Result: NOT the same.**" in text and "**no**: 0 only in one run, 0 only in parts" in text
          and (work / "entry18" / "SRRX1").exists(), f"names in another order: {code} {text!r}")
    names_p.write_text(good)
    out.unlink()

    def refused(what, want, *extra):
        code, err = compare(*extra)
        check(code == 1 and want in err and not out.exists(), f"{what}: exit {code}, {err!r}")

    refused("a part size of 25", "not a whole number of SSUplex's batches of 10", "--part-reads", "25")
    refused("parts as big as the run", "give --part-reads below that", "--part-reads", "100")
    (route / "route.json").rename(route / "route.json.away")
    refused("no finished route", "holds no finished route", "--part-reads", "30")
    (route / "route.json.away").rename(route / "route.json")
    one_p = route / f"{stem}.ssuplex.json"
    one_text = one_p.read_text()
    one_p.write_text(json.dumps({**json.loads(one_text), "ssuplex_parts": 3}))
    refused("a run T4 did in parts", "pick a run it ran in one go", "--part-reads", "30")
    one_p.write_text(one_text)
finally:
    shutil.rmtree(tmp, ignore_errors=True)

if fails:
    print("FAIL")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("PASS: check_entry18 (SSUplex in parts: the calls of one run, kept batches, resumed parts, refusals; "
      "compare_entry18.py: same, not the same, refusals)")
