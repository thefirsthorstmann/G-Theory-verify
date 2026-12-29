"""27 December 2026. Every Lucas certificate of section_13_4_proposition_13_4_45e_the_order_of_gamma_1_at_821_and_lucas_certificates and section_13_4_proposition_13_4_45e_lucas_certificates_for_the_large_factors_from_701_to_811 rebuilt with the product of the
factorisation of q - 1 re-multiplied and compared with q - 1 (section_13_4_proposition_13_4_45e_the_order_of_gamma_1_at_821_and_lucas_certificates and section_13_4_proposition_13_4_45e_lucas_certificates_for_the_large_factors_from_701_to_811 did not compare it), each prime factor
of q - 1 above 2^64 certified recursively, and below 2^64 sympy.isprime (deterministic there).
The factors are read from the outputs of section_13_4_proposition_13_4_45e_the_order_of_gamma_1_at_821_and_lucas_certificates and section_13_4_proposition_13_4_45e_lucas_certificates_for_the_large_factors_from_701_to_811 (lines "... prime True (Lucas certificate)" and
"factor q (...)") in this folder.
"""
import re, os
from sympy import factorint, isprime
HERE = os.path.dirname(os.path.abspath(__file__))
qs = []
for name in ("section_13_4_proposition_13_4_45e_the_order_of_gamma_1_at_821_and_lucas_certificates.out.txt",
             "section_13_4_proposition_13_4_45e_lucas_certificates_for_the_large_factors_from_701_to_811.out.txt"):
    for line in open(os.path.join(HERE, "outputs", name)):
        m = re.match(r"\s+(\d+): prime True \(Lucas certificate\)", line) or re.match(r"p = \d+: factor (\d+) ", line)
        if m: qs.append(int(m.group(1)))
nodes = 0
def cert(q):
    global nodes
    if q < 2 ** 64: return isprime(q)
    fa = factorint(q - 1); prod = 1
    for r, e in fa.items(): prod *= r ** e
    assert prod == q - 1, q
    if not all(cert(r) for r in fa): return False
    nodes += 1
    return any(pow(a, q - 1, q) == 1 and all(pow(a, (q - 1) // r, q) != 1 for r in fa) for a in range(2, 2000))
res = [(q, cert(q)) for q in qs]
for q, ok in res: print(f"{q} ({len(str(q))} digits): certified {ok}")
print(f"{len(res)} factors, all certified: {all(ok for _, ok in res)}; certificate nodes above 2^64: {nodes}")
