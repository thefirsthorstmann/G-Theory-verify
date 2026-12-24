#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.6(iii), with the totals and the values of kappa of Table A.1 at every level from 3 to 84, of
C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.6(iii): at the nineteen levels of Proposition A.5.6(i) other than 128, and at 540, with the
first momentum over 1, and over 1 and N - 1 when 4 divides N, and the other five over every unit, 282,254,049,280
six-tuples, no six-tuple closes; the 2,246,254 that pass the screen are each decided exactly. At every level from 3 to 84
the totals and the values of kappa are those of Table A.1, with a largest measured rounding error of 2.8e-13 against the
stated bound of 1e-11 on which the screen rests.

The method. The program runs
appendix_a_5_second_program_every_word_by_matrices_with_an_exact_decision_in_a_prime_field (the binary compiled from the
.c file beside it), which shares no code with the programs of Proposition A.5.6(i) and (ii), passing the sha256 of the
.c file. Controls: at every level N from 3 to 84 with a record in data/levels_3_to_84/ (the per-level
results of the first program of Proposition A.2.1), the total number of closing six-tuples (the kernel's
count over the representatives of the first unit times phi(N)/|R|) and the histogram of kappa, scaled the same way, are
compared with the record; at 36, 52 and 84 the closing six-tuples with first unit 1 are compared with 1,440, 608 and
448; the largest rounding error must be below 1e-11. Targets: the twenty levels 130, 132, 140, 150, 156, 168, 180, 195,
196, 210, 220, 240, 252, 260, 300, 308, 324, 390, 420 and 540, cheapest first, each continued from its own progress file
in work/ when the program is started again. One line per level is appended to OUTPUT (a path beside the program) as it
finishes; a new start skips the levels already written.
    python3 -B appendix_a_5_second_program_the_twenty_levels.py THREADS OUTPUT

The program writes CONTROL and TARGET lines and a last line, END ... controls all ok True or False, and does not assert
them; it stops with an error if the kernel fails. Runtime of the recorded run with 8 threads: 6 minutes 12 seconds.
"""
import os, sys, json, re, subprocess, hashlib, datetime, math

HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
SRC = os.path.join(HERE, "appendix_a_5_second_program_every_word_by_matrices_with_an_exact_decision_in_a_prime_field.c")
BIN = os.path.join(HERE, "appendix_a_5_second_program_every_word_by_matrices_with_an_exact_decision_in_a_prime_field")
JS = os.path.join(HERE, "data", "levels_3_to_84")
TWENTY = [130, 132, 140, 150, 156, 168, 180, 195, 196, 210, 220, 240, 252, 260, 300, 308, 324, 390, 420, 540]
M1_EXPECTED = {36: 1440, 52: 608, 84: 448}

def phi(n):
    return sum(1 for u in range(1, n) if math.gcd(u, n) == 1)

def now():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

def run(n, threads, progress, sha):
    out = subprocess.run([BIN, str(n), str(threads), progress, sha], capture_output=True, text=True)
    if out.returncode != 0:
        raise SystemExit(f"kernel failed at {n}: exit {out.returncode}: {out.stderr.strip()}")
    line = out.stdout.strip().splitlines()[-1]
    kv = dict(re.findall(r"(\w+)=(\{[^}]*\}|\[[^\]]*\]|[^ ]+)", line))
    hist = {}
    if kv["kappa"] not in ("{}",):
        for part in kv["kappa"].strip("{}").split(","):
            k, c = part.split(":"); hist[int(k)] = int(c)
    return line, kv, hist

def main():
    threads, outname = int(sys.argv[1]), sys.argv[2]
    outpath = os.path.join(HERE, outname)
    sha = hashlib.sha256(open(SRC, "rb").read()).hexdigest()
    seen = set()
    if os.path.exists(outpath):
        for l in open(outpath):
            m = re.match(r"(CONTROL|TARGET) N=(\d+) ", l)
            if m: seen.add(int(m.group(2)))
    out = open(outpath, "a")
    out.write(f"START {now()} threads {threads} kernel sha256 {sha}\n"); out.flush()
    controls = [n for n in range(3, 85) if os.path.exists(os.path.join(JS, f"level_{n:03d}.json"))]
    ok_all = True
    for n in controls:
        if n in seen: continue
        prog = os.path.join(HERE, "work", f"control_{n}.txt")
        if os.path.exists(prog): os.remove(prog)
        line, kv, hist = run(n, threads, prog, sha)
        os.remove(prog)
        r = json.load(open(os.path.join(JS, f"level_{n:03d}.json")))
        u, reps = int(kv["units"]), int(kv["reps"])
        scaled = {k: c * u // reps for k, c in hist.items()}
        ref = {int(k): int(c) for k, c in r["kappa"].items()}
        total_ok = int(kv["total"]) == int(r["closing"])
        hist_ok = scaled == ref
        m1_ok = (int(kv["closing_m1_1"]) == M1_EXPECTED[n]) if n in M1_EXPECTED else True
        err_ok = float(kv["max_err"]) < 1e-11
        ok = total_ok and hist_ok and m1_ok and err_ok   # a near miss (screened, decided not closing) is not a failure
        ok_all = ok_all and ok
        extra = f" m1_1 {kv['closing_m1_1']} expected {M1_EXPECTED[n]}" if n in M1_EXPECTED else ""
        out.write(f"CONTROL N={n} units {u} reps {reps} words {kv['words']} survivors {kv['survivors']} near {kv['near']} "
                  f"total {kv['total']} recorded {r['closing']} kappa equal {hist_ok}{extra} max_err {kv['max_err']} "
                  f"ok {ok} {kv['seconds']} s\n")
        out.flush()
    targets = sorted(TWENTY, key=lambda n: (2 if n % 4 == 0 else 1) * phi(n) ** 5)
    for n in targets:
        if n in seen: continue
        prog = os.path.join(HERE, "work", f"target_{n}.txt")
        line, kv, hist = run(n, threads, prog, sha)
        out.write(f"TARGET N={n} units {kv['units']} reps {kv['reps']} words {kv['words']} survivors {kv['survivors']} "
                  f"near {kv['near']} closing {kv['closing']} kappa {kv['kappa']} first {kv['first']} max_err {kv['max_err']} "
                  f"tasks {kv['tasks']} resumed {kv['resumed']} p {kv['p']} {kv['seconds']} s {now()}\n")
        out.flush()
    out.write(f"END {now()} controls all ok {ok_all}\n"); out.flush()

if __name__ == "__main__":
    main()
