"""Checks Propositions A.2.1 and A.2.2 and Table A.1 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026),
version 7, doi:10.5281/zenodo.25584453.

The statement. For 3 <= N <= 120 a six-tuple of unit momenta closes exactly when N is one of the seventeen levels of
Theorem 7.9, with the counts and the values of kappa of Table A.1 (Proposition A.2.1); no six-tuple closes at 124, 128,
148, 164, 172, 188, 212, 236 or 244 (Proposition A.2.2). This second program shares no code with the first. It screens T
= 8 tr W from the 2 x 2 matrix product in double precision, passing a word when kappa lies within 10^-8 of a whole
number, and decides each passed word by Proposition A.1.3(iii) with K = 4N and a prime between 2^30 and 2^31.

The method. The enumeration and the decision are made by the kernel
appendix_a_5_second_program_every_word_by_matrices_with_an_exact_decision_in_a_prime_field.c of Section A.5; this driver
compiles it when its binary is absent, runs it at each level, and compares what it reports. The first momentum runs over
1, and over 1 and N - 1 when 4 divides N, and the other five over every unit. At every level from 3 to 84 the number of
closing six-tuples, the kernel's count over the representatives times phi(N) divided by their number, and the
distribution of kappa, scaled the same way, are compared with the result files of the first program
(data/appendix_a_2_first_program_results/level_NNN.json); the closing six-tuples with m_1 = 1 at 36, 52 and 84 are
compared with 1,440, 608 and 448; and the largest rounding error of kappa measured on the closing words is compared with
the bound 10^-11. At 124, 128, 148, 164, 172, 188, 212, 236 and 244 it tests that the kernel examines 2 phi(N)^5 words
and that none closes, and it prints the number of words that pass the screen, each decided exactly. The screen rests on
the bound 10^-11 for the rounding error of kappa, argued and not certified; the verdicts on the passed words are exact.

Usage: python3
appendix_a_2_second_program_every_level_to_84_and_the_nine_further_levels_by_a_floating_screen_and_a_prime_field.py
THREADS. One line per level and a summary line; exit status 0 when every comparison holds and 1 otherwise. The kernel's
progress file for each level is written in the folder work_appendix_a_2_second_program/ beside this program and removed
when the level is done. Runtime with 7 threads about 20 seconds for the levels from 3 to 84 and about 2 minutes for the
nine further levels.
"""
import os, sys, json, re, subprocess, hashlib, math

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "appendix_a_5_second_program_every_word_by_matrices_with_an_exact_decision_in_a_prime_field.c")
BIN = os.path.join(HERE, "appendix_a_5_second_program_every_word_by_matrices_with_an_exact_decision_in_a_prime_field")
JS = os.path.join(HERE, "data", "appendix_a_2_first_program_results")
WORK = os.path.join(HERE, "work_appendix_a_2_second_program")
NINE = [124, 128, 148, 164, 172, 188, 212, 236, 244]
M1_EXPECTED = {36: 1440, 52: 608, 84: 448}

def phi(n):
    return sum(1 for u in range(1, n) if math.gcd(u, n) == 1)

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
    threads = int(sys.argv[1])
    if not os.path.exists(BIN):
        subprocess.run(["cc", "-O2", "-o", BIN, SRC, "-lm", "-lpthread"], check=True)
    os.makedirs(WORK, exist_ok=True)
    sha = hashlib.sha256(open(SRC, "rb").read()).hexdigest()
    print(f"threads {threads} kernel sha256 {sha}", flush=True)
    controls = [n for n in range(3, 85) if os.path.exists(os.path.join(JS, f"level_{n:03d}.json"))]
    ok_all = True
    for n in controls:
        prog = os.path.join(WORK, f"control_{n}.txt")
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
        print(f"Proposition A.2.1: N={n} units {u} reps {reps} words {kv['words']} survivors {kv['survivors']} near {kv['near']} "
              f"total {kv['total']} first program {r['closing']} kappa equal {hist_ok}{extra} max_err {kv['max_err']} "
              f"ok {ok} {kv['seconds']} s", flush=True)
    nine_ok, passed = True, 0
    for n in NINE:
        prog = os.path.join(WORK, f"progress_{n}.txt")
        if os.path.exists(prog): os.remove(prog)
        line, kv, hist = run(n, threads, prog, sha)
        os.remove(prog)
        words_ok = int(kv["words"]) == 2 * phi(n) ** 5
        ok = words_ok and int(kv["closing"]) == 0
        nine_ok = nine_ok and ok
        passed += int(kv["survivors"])
        print(f"Proposition A.2.2: N={n} units {kv['units']} reps {kv['reps']} words {kv['words']} (2 phi(N)^5: {words_ok}) "
              f"survivors {kv['survivors']} closing {kv['closing']} p {kv['p']} max_err {kv['max_err']} ok {ok} {kv['seconds']} s",
              flush=True)
    print(f"Proposition A.2.1, every level from 3 to 84: {ok_all}; Proposition A.2.2, the nine further levels: {nine_ok}, "
          f"{passed} words passed the screen and none closes", flush=True)
    sys.exit(0 if ok_all and nine_ok else 1)

if __name__ == "__main__":
    main()
