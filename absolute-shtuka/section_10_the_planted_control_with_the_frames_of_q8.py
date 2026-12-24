"""Checks Remark 10.7 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

It is the planted control of check 4 of section_10_the_octahedral_lattice_realizes_the_least_displacement_at_2.py, from
which it imports its arithmetic and its data; that program is not changed.

The statement. Remark 10.7 states that k letters of the twist move the lattices O^2 and Lambda = O e1 + O (1, 1)/(1 + i)
at a place over 2 by exactly k coroots, for k = d of Proposition 9.4 and for the step, k = 6, at the eight pairs (N, b)
of Proposition 9.4. Check 4 of the octahedral-lattice program tests this over the residue field at 2: with pi = 1 + i,
(1 + i)^k times the matrix of k letters, written in Lambda and in O^2, is nonzero modulo pi for the sixteen elements
(+-1 +-i +-j +-k)/2 (the eight third turns and their negatives) and every unit a. A test of this kind must be able to
fail. The eight frames of the quaternion group Q8, +-1, +-i, +-j and +-k, keep both lattices, but they reduce to the
identity on Lambda/(1 + i)Lambda, and 1 + i times each of them vanishes modulo pi on O^2. With them in place of the
sixteen, only the axial rotation acts on Lambda modulo pi, where it is nilpotent, so every product of two or more
letters vanishes there, and every product vanishes on O^2. Check 4 must therefore fail with the frames of Q8.

The method. The program imports the octahedral-lattice program, which runs its five checks; their output is captured,
and its last line is printed. It then repeats the computation of check 4 as a function of the list of frames, with the
arithmetic of that program: the residue fields F_8 = F_2[y]/(y^3 + y + 1) and F_64 = F_2[y]/(y^6 + y^3 + 1) with their
elements as bit masks, and the reduction of Gaussian integers modulo pi. With the sixteen elements (+-1 +-i +-j +-k)/2
the function must reproduce the imported program's check 4 line for line, and hold; with the eight frames of Q8 it must
fail. The program also checks that the frames of Q8 reduce to the identity on Lambda modulo pi and that 1 + i times each
of them vanishes modulo pi on O^2. It prints, for both lists of frames, the number of zero residues for each pair (N, b)
and each lattice, and a last line PLANTED CONTROL HOLDS or PLANTED CONTROL FAILS. It exits with status 0 exactly when
check 4 holds with the sixteen elements (+-1 +-i +-j +-k)/2, reproducing the imported program, and fails with the frames
of Q8, and with status 1 otherwise.

Command line: python3 section_10_the_planted_control_with_the_frames_of_q8.py, in the folder that holds
section_10_the_octahedral_lattice_realizes_the_least_displacement_at_2.py. Runtime a few seconds.
"""
import contextlib, io, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
captured = io.StringIO()
with contextlib.redirect_stdout(captured):
    import section_10_the_octahedral_lattice_realizes_the_least_displacement_at_2 as o
imported = captured.getvalue().strip().split("\n")
print("section_10_the_octahedral_lattice_realizes_the_least_displacement_at_2.py, imported:", imported[-1])


def check_4(frames):
    """The computation of check 4 of the imported program, with the list of frames as a parameter."""
    ok4 = True; lines = []
    for (N, b), d in o.pairs.items():
        No = N // 2 if N % 2 == 0 else N; two_k = 2 * N // No
        m, f = {7: (0b1011, 3), 9: (0b1001001, 6)}[No]
        c = pow(two_k, -1, No)
        y = 0b10
        rr = min(t for t in range(1, 2 * N) if t % N == b % N and t % 2 == 1 and (N % 2 == 1 or t % 4 == 1))
        worst = {"Lambda": 0, "O2": 0}
        for dd in (d, 6):
            for q in frames:
                F = o.su2(*q)
                FO = [[o.red_gauss(o.gmul((o.Fr(1), o.Fr(1)), F[r][cc])) for cc in range(2)] for r in range(2)]
                FL = [[o.red_gauss(e) for e in row] for row in o.mmul(o.mmul(o.Ainv, F), o.A)]
                for a0 in range(1, 2 * N):
                    if o.sp.gcd(a0, N) != 1: continue
                    PO = [[1, 0], [0, 1]]; PL = [[1, 0], [0, 1]]
                    for j in range(dd):
                        aj = a0 * pow(rr, j, 2 * N) % (2 * N)
                        lam = o.f2pow(y, c * aj % No, m, f); lami = o.f2pow(y, (-c * aj) % No, m, f)
                        PO = o.matmul2(PO, o.matmul2(FO, [[lami, 0], [0, lam]], m, f), m, f)
                        PL = o.matmul2(PL, o.matmul2(FL, [[0, lami ^ lam], [0, 0]], m, f), m, f)
                    if not any(PO[r][cc] for r in range(2) for cc in range(2)): worst["O2"] += 1
                    if not any(PL[r][cc] for r in range(2) for cc in range(2)): worst["Lambda"] += 1
        ok4 = ok4 and worst == {"Lambda": 0, "O2": 0}
        lines.append(f"({N},{b}) d={d} r={rr}: zero residues {worst['Lambda']} in Lambda, {worst['O2']} in O^2")
    return ok4, lines


ok16, lines16 = check_4(o.qh)
same = ok16 == o.ok4 and lines16 == o.lines
print("Check 4 with the 16 elements (+-1 +-i +-j +-k)/2: holds", ok16,
      "| the same lines as the imported program's check 4:", same)
for line in lines16:
    print("    " + line)
okq8, linesq8 = check_4(o.q8)
print("Check 4 with the 8 frames of Q8 (+-1, +-i, +-j, +-k): holds", okq8)
for line in linesq8:
    print("    " + line)
identity = all([[o.red_gauss(e) for e in row] for row in o.mmul(o.mmul(o.Ainv, o.su2(*q)), o.A)] == [[1, 0], [0, 1]]
               for q in o.q8)
vanish = all([[o.red_gauss(o.gmul((o.Fr(1), o.Fr(1)), e)) for e in row] for row in o.su2(*q)] == [[0, 0], [0, 0]]
             for q in o.q8)
print("The frames of Q8 reduce to the identity on Lambda modulo pi:", identity,
      "| 1 + i times each vanishes modulo pi on O^2:", vanish)
control = ok16 and same and not okq8
print("PLANTED CONTROL", "HOLDS" if control else "FAILS",
      "- check 4 holds with the 16 elements (+-1 +-i +-j +-k)/2 and fails with the 8 frames of Q8")
sys.exit(0 if control else 1)
