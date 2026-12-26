"""The tables that decide 28, 44, 52 and 68, transcribed into the paper's notation from the recorded outputs of the
archive's written-proof programs (25 December 2026; necessity at 28, 44, 52 and 68).

The program reads the four recorded outputs (read only) and writes the decisive lines with the paper's symbols:
M -> A (class sums), alpha -> delta (sign datum), nu -> alpha (the constant value of the rational branch), y -> mu (the
character branch), chi -> the Legendre symbol written chi(r), and at 44 the program's set A of the three places of the
class c -> R.  (Corrected 25 December 2026: the first version kept the program's A for that set beside A for the class sums,
and wrote the Legendre symbol as a bare parenthesis.)  It drops the lines that state the programs' own checks and timing, and prints the
SHA-256 of each source so that the transcription can be audited.  Nothing is computed here; the tables are the
archive's, and the archive's programs compute them.
"""
import hashlib, os, re, sys

A = sys.argv[1]
OUT = {
    68: 'section_13_4_necessity_at_68_the_class_sets_of_the_written_proof.out.txt',
    44: 'section_13_4_necessity_at_44_the_written_proof.out.txt',
    52: 'section_13_4_necessity_at_52_the_written_proof.out.txt',
    28: 'section_13_4_necessity_at_28_the_written_proof.out.txt',
}
PRE44 = [(r'\bA = \[', 'R = ['), (r'\bE\(A\)', 'E(R)'), (r'product over A\b', 'product over R')]
SUBS = [(r'\bM\(', 'A('), (r'\balpha\b', 'δ'), (r'M = nu\(4;1\), nu = ', 'A = α·(4; 1), α = '), (r'\bnu\b', 'α'),
        (r'\by = ', 'μ = '), (r'\bkappa\b', 'κ'), (r'CLOSES', 'closes'), (r'\bchi\(', 'χ('), (r'needs nu', 'needs α'),
        (r'M = y chi', 'A = μ·(r/p)'), (r'\bM = ', 'A = '), (r'\bM\b', 'A')]
for level in (68, 44, 52, 28):
    path = os.path.join(A, 'outputs', OUT[level])
    raw = open(path, 'rb').read()
    print(f'### level {level}: transcribed from {OUT[level]} (sha256 {hashlib.sha256(raw).hexdigest()})')
    print('```')
    for line in raw.decode().splitlines():
        if re.match(r'^(real|user|sys|exit) ', line) or line.startswith('ALL HOLD'):
            continue
        if level == 44:
            for a, b in PRE44:
                line = re.sub(a, b, line)
        for a, b in SUBS:
            line = re.sub(a, b, line)
        print(line)
    print('```')
    print()
