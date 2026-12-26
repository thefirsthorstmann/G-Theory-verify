"""Section 13.2, Proposition 13.2.69: vector bundles on the punctured spectrum of W(R+)
extend over every product of points (version 2, 26 December 2026).

The question: hypothesis H2 of Section 13.2 is exactly [70, Proposition 2.9] for vector bundles
of rank 2 and 4 over products of points; whether Proposition 2.9 is proved in [70] or in the texts
it cites, read at source, and a proof or a counterexample.

Version 2 replaces the last check of part A of version 1 (sha256 90e867d0...). That check asked
that no extraction of certain texts be among the sources; the folder of sources grows, and the
check failed once the extraction of [128] was added to it. Version 2 checks instead what the
texts state, which does not change as the folder grows. Part B and the mathematics are those of
version 1.

Part A reads the statements at source, in plain-text extractions kept in a folder named sources
beside the folder of this program, with line numbers, printed pages and the sha256 of every text
read; it runs when every extraction it reads is there, and otherwise prints one line. It pins:
  - [70] v4, Proposition 2.9 (line 731, p. 10) and v2, Proposition 2.7 (line 1627,
    p. 22) are stated after the sentence "implicitly used and proved in ([SW20, Theorem
    25.1.2])", and no proof follows either before the next numbered statement;
  - [4, Theorem 25.1.2] (printed p. 234) asserts that the factor modules "are bounded in
    N" and says in its footnote 2 that M' = M(X) is not proved a priori;
  - [4, Proposition 14.2.6] (printed p. 119) is the valuation-ring case, scheme form,
    for every open and bounded valuation subring, with Lemma 14.2.3 and Remark 14.2.5;
  - [71, Remark 2.7.5] and [127, Proposition 3.2.2] use the product case through
    [70, v2] and [An22, Prop. 11.5]; the version of [126] read has no Proposition 11.5;
  - [20], ECD (arXiv:1709.07343), [126] v2 and the paper on the nonarchimedean geometry of
    W(R) in Nagoya Math. J. 209 (2013) do not mention products of points;
  - where the extraction of [128] (arXiv:2307.00887v3, sha256 6a5675a4...) is present, its
    closest statement to Proposition 13.2.69 is the rank-one case, with no proof of its own.
    In the proof of its Proposition 7.4(3) (lines 2988 to 3012, pp. 43-44) one sentence
    (lines 3001 to 3003, p. 44) states that the bundles over Spec W(R^o) minus the closed
    set {pi = 0, [varpi] = 0} that carry a phi-action extend uniquely over Spec W(R^o). Its
    only justification is the citation of [126, Theorem 1.1] and of [125, version 2,
    Proposition 2.1.17] (the keys [Ans22] and [Gle21] of its bibliography, lines 4164 to
    4165 and 4217 to 4218), and the next sentence uses it. Here R^o is the ring of
    power-bounded elements: the text sets T = Spa(R, R^o) (Definition 7.1, line 2902) and
    writes a product of points with R+ = R^o = prod O_C_i (Proposition 7.6, line 3020), so
    the factors are the rank-one rings O_C_i. In the whole text a spectrum minus a closed
    set is written once (line 2997), "extends uniquely" occurs once (line 3002) and
    "punctured" occurs only in the title of [Ans22] (line 4165). That no other statement of
    [128] proves Proposition 13.2.69 is a reading of the whole text, which these counts
    support. Where the extraction is absent there is nothing to check, and the program
    says so.

Part B checks, exactly, the two-variable model B = Z[x, y] (x for p, y for the multiplicative
lift [w] of a pseudo-uniformizer w), which has the two properties the proof uses: x, y is a
regular sequence, so B[1/x] and B[1/y] meet in B, and every glueing datum has one denominator.
Pinned, all exact:
  - B1, the monomial family: for 1 <= N <= 8 and 0 <= j, k < N, the glueing matrix
    g = [[1, x^(j-N) y^(k-N)], [0, 1]] factors as g = a b^-1 with a = [[0, x^(j-N)],
    [x^(N-j), y^(N-k)]] over B[1/x] and b over B[1/y], both of determinant -1; x^N a and
    x^N a^-1 lie over B (the sandwich of the proof), and for j = 0 the exponent -N occurs
    in a (the bound is attained);
  - B2, the binomial family: for 2 <= N <= 10, g = [[1, (x^(N-1) + y^(N-1)) / (x y)^N],
    [0, 1]] factors with a = [[x^(1-N), -x^(-N) y^(N-2)], [x y, x^(N-1) - y^(N-1)]], of
    determinant 1; the same sandwich holds and the exponent -N occurs;
  - B3, a presentation by idempotents that are not integral: e = [[1, y/x], [0, 0]],
    f = [[0, 0], [x/y, 1]], glueing unit x^2/y; alpha beta = f and beta alpha = e; the
    denominator exponent of the datum is N = 2; among sections whose first coordinate is
    a monomial x^m the least m is -2 (by B[1/x] meeting B[1/y] in B the module of
    sections is {(h/x^2, 0) : h in B}), so it lies in x^-2 B^2, as the sandwich says.
  An earlier run of a copy of this program, with HERE set to the path of its folder, passed
  every check.

READING, open (may or may not be physics in terms of our current understanding): none
in this program; it pins sources and model identities only.
"""
import hashlib
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.path.dirname(HERE)
SRC = os.path.join(PARENT, "sources")

FAILS = []


def check(cond, msg):
    print(("PASS  " if cond else "FAIL  ") + msg)
    if not cond:
        FAILS.append(msg)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load(rel):
    path = os.path.join(SRC, rel)
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        lines = fh.read().split("\n")
    return path, lines


def page_of(lines, idx):
    """Page marker in force at 0-based line idx."""
    for k in range(idx, -1, -1):
        if lines[k].startswith("=== page "):
            return int(lines[k].split()[2])
    return None


def find(lines, needle, start=0):
    for k in range(start, len(lines)):
        if needle in lines[k]:
            return k
    return None


def anchor(name, lines, needle, want_line=None, want_page=None, offset=0, start=0):
    k = find(lines, needle, start)
    if k is None:
        check(False, "%s: anchor not found: %r" % (name, needle))
        return None
    pg = page_of(lines, k)
    shown = None if pg is None else pg - offset
    ok = True
    if want_line is not None and k + 1 != want_line:
        ok = False
    if want_page is not None and shown != want_page:
        ok = False
    check(ok, "%s: line %d, page %s: %r" % (name, k + 1, shown, needle))
    return k


def exact_line(name, lines, text, want_line, want_page, start=0):
    """Anchor on a line equal to text, after stripping."""
    for k in range(start, len(lines)):
        if lines[k].strip() == text:
            pg = page_of(lines, k)
            check(k + 1 == want_line and pg == want_page,
                  "%s: line %d, page %s: the line %r" % (name, k + 1, pg, text))
            return k
    check(False, "%s: no line equal to %r" % (name, text))
    return None


def no_proof_between(name, lines, k0, k1):
    hits = [k + 1 for k in range(k0 + 1, k1) if lines[k].lstrip().startswith("Proof")]
    check(not hits, "%s: no line beginning 'Proof' between lines %d and %d (found %s)"
          % (name, k0 + 1, k1 + 1, hits))


print("Part A: the statements read at source")
print()

KNOWN = {
    "arxiv-2107.03579v4/2107.03579v4.txt": "c0aebb8c",
    "arxiv-2102.13459/2102.13459.txt": "8d3cccb6",
    "scholze-ecd-arxiv-1709.07343/1709.07343.txt": "6a4a6fe2",
    "scholze-weinstein-berkeley-lectures/Berkeley.txt": "26d846b4",
    "kedlaya-2013-nagoya/Kedlaya-2013-NagoyaMathJ-209-111-165.txt": "431ad484",
}
FILES = [
    "arxiv-2107.03579v4/2107.03579v4.txt",
    "gleason-components-arxiv-2107.03579v2/2107.03579v2.txt",
    "scholze-weinstein-berkeley-lectures/Berkeley.txt",
    "arxiv-2106.08270/2106.08270.txt",
    "pappas-rapoport-arxiv-2204.02829v4/2204.02829v4.txt",
    "arxiv-2102.13459/2102.13459.txt",
    "anschutz-torsors-arxiv-1804.06356v2/1804.06356v2.txt",
    "scholze-ecd-arxiv-1709.07343/1709.07343.txt",
    "kedlaya-2013-nagoya/Kedlaya-2013-NagoyaMathJ-209-111-165.txt",
]
# The extraction of [128]; read where it is present, and only then.
GIZ = "gleason-ivanov-arxiv-2307.00887-2026-12-25/2307.00887.txt"

if all(os.path.exists(os.path.join(SRC, rel)) for rel in FILES):
    TEXT = {}
    for rel in FILES:
        path, lines = load(rel)
        TEXT[rel] = lines
        h = sha(path)
        print("sha256 %s  %s" % (h, rel))
        if rel in KNOWN:
            check(h.startswith(KNOWN[rel]), "hash prefix %s as recorded earlier" % KNOWN[rel])
    print()

    # A1. [70], version 4.
    L = TEXT["arxiv-2107.03579v4/2107.03579v4.txt"]
    anchor("[70] v4 Theorem 2.2", L, "Theorem 2.2. ([Ked20, Theorem 3.8]) Suppose (R, R+) is a perfectoid Huber pair", 638, 9)
    anchor("[70] v4 Theorem 2.7", L, "Theorem 2.7. ([Ked20, Lemma 2.3, Theorem 2.7, Remark 3.11])", 707, 10)
    anchor("[70] v4 Theorem 2.7(2)", L, "(2) If R+ is a valuation ring then j", 713, 10)
    anchor("[70] v4 Definition 2.8", L, "Definition 2.8. Given a set I and a collection of tuples", 718, 10)
    anchor("[70] v4 the sentence before 2.9", L, "The following statement is implicitly used and proved in ([SW20, Theorem 25.1.2]).", 730, 10)
    k29 = anchor("[70] v4 Proposition 2.9", L, "Proposition 2.9. Let Spa(R, R+) be the product of points", 731, 10)
    k210 = anchor("[70] v4 Theorem 2.10", L, "Theorem 2.10. ([Ans22, Theorem 1.1])", 751, 10)
    if k29 is not None and k210 is not None:
        no_proof_between("[70] v4 Proposition 2.9", L, k29, k210)
    anchor("[70] v4 proof of 2.10, the general case", L, "We need to prove that the functor j", 762, 10)
    print()

    # A2. [70], version 2.
    L = TEXT["gleason-components-arxiv-2107.03579v2/2107.03579v2.txt"]
    anchor("[70] v2 the sentence before 2.7", L, "The following statement is implicitly used and proved in ([SW20, Theorem 25.1.2]).", 1626, 22)
    k27 = anchor("[70] v2 Proposition 2.7", L, "Proposition 2.7. Let Spa(R, R+) be the product of points", 1627, 22)
    k28 = anchor("[70] v2 Theorem 2.8", L, "Theorem 2.8. ([Ans22, Proposition 11.5])", 1641, 23)
    if k27 is not None and k28 is not None:
        no_proof_between("[70] v2 Proposition 2.7", L, k27, k28)
    print()

    # A3. [4], the Berkeley lectures (printed page = marker - 10).
    L = TEXT["scholze-weinstein-berkeley-lectures/Berkeley.txt"]
    anchor("[4] Theorem 5.2.8", L, "Theorem 5.2.8 ([KL15, Theorem 2.7.7], [Ked19a]). Let (A, A+) be a sheafy", 2232, 38, offset=10)
    anchor("[4] Lemma 5.2.9", L, "Lemma 5.2.9. Let R be a commutative ring, let f", 2242, 38, offset=10)
    anchor("[4] Proposition 11.2.1", L, "Proposition 11.2.1. If S = Spa(R, R+) is an", 5137, 92, offset=10)
    anchor("[4] Remark 13.1.2", L, "Remark 13.1.2. The same proof shows that Spa W(R)[1/p] is an adic space,", 5916, 109, offset=10)
    anchor("[4] Remark 13.1.2, any perfect ring", L, "where R is any (discrete) perfect ring and W(R) has the p-adic topology.", 5917, 109, offset=10)
    anchor("[4] Lemma 14.2.3", L, "Lemma 14.2.3. Let m", 6340, 117, offset=10)
    anchor("[4] Remark 14.2.5", L, "Remark 14.2.5. In the proof, we did not use that", 6466, 119, offset=10)
    anchor("[4] Proposition 14.2.6", L, "Proposition 14.2.6. Let K be a perfectoid", 6469, 119, offset=10)
    anchor("[4] Proposition 14.2.6, its statement", L, "Then the category of vector bundles on Spec W(K+)", 6471, 119, offset=10)
    anchor("[4] full faithfulness in 14.3", L, "inside S12 is Ainf: this is [KL15, Lemma 5.2.11(c)].", 6494, 120, offset=10)
    anchor("[4] Lemma 14.3.1", L, "Lemma 14.3.1. The natural map gives an isomorphism", 6517, 120, offset=10)
    anchor("[4] Theorem 25.1.2", L, "Theorem 25.1.2. Let G = GLn", 12119, 233, offset=10)
    anchor("[4] Theorem 25.1.2, the boundedness sentence", L, "these components are bounded in N, so their product", 12187, 234, offset=10)
    anchor("[4] Theorem 25.1.2, footnote 2", L, "It follows a posteriori from the theorem that in fact M", 12206, 234, offset=10)
    anchor("[4] Theorem 25.1.2, footnote 2 continued", L, "this a priori.", 12207, 234, offset=10, start=12200)
    print()

    # A4. [71], p-adic shtukas.
    L = TEXT["arxiv-2106.08270/2106.08270.txt"]
    anchor("[71] Theorem 2.1.6", L, "Theorem 2.1.6 (Kedlaya [Ke16]). a) (GAGA)", 1141, 17)
    anchor("[71] Theorem 2.1.6(c), its sources", L, "Part (c) follows from [Ke16, Thm. 2.7], see also [SW20, Prop. 14.2.6].", 1150, 17)
    anchor("[71] Remark 2.7.5, products of points", L, "given in [Gl21, Prop. 2.7].", 2780, 45)
    anchor("[71] reference GI23", L, "I. Gleason, A. B. Ivanov, Meromorphic vector bundles on the Fargues", 7639)
    anchor("[71] reference GI23, identifier", L, "arXiv:2307.00887.", 7640)
    print()

    # A5. [127], integral local Shimura varieties.
    L = TEXT["pappas-rapoport-arxiv-2204.02829v4/2204.02829v4.txt"]
    anchor("[127] Proposition 3.2.2", L, "Proposition 3.2.2. Let (R, R+) be a", 722, 13)
    anchor("[127] Proposition 3.2.2, its proof", L, "the extension follows from [An22, Prop. 11.5]", 730, 13)
    print()

    # A6. [20], the geometrization of the local correspondence.
    L = TEXT["arxiv-2102.13459/2102.13459.txt"]
    anchor("[20] Proposition II.3.2", L, "Proposition II.3.2. Let S be a perfectoid space over Fq and let E be a vector bundle on XS", 3950, 77)
    anchor("[20] Proposition II.3.2, the product of counterexamples", L, "product of all R+", 4003, 77)
    print()

    # A7. Absences, each in a fixed text.
    for rel, label in [
        ("arxiv-2102.13459/2102.13459.txt", "[20]"),
        ("scholze-ecd-arxiv-1709.07343/1709.07343.txt", "ECD"),
        ("anschutz-torsors-arxiv-1804.06356v2/1804.06356v2.txt", "[126] v2"),
        ("kedlaya-2013-nagoya/Kedlaya-2013-NagoyaMathJ-209-111-165.txt", "Nagoya Math. J. 209 (2013)"),
    ]:
        c = sum(1 for s in TEXT[rel] if ("product of points" in s.lower() or "products of points" in s.lower()))
        check(c == 0, "%s: lines mentioning products of points: %d" % (label, c))
    A = TEXT["anschutz-torsors-arxiv-1804.06356v2/1804.06356v2.txt"]
    c = sum(1 for s in A if "Proposition 11.5" in s)
    check(c == 0, "[126] v2: occurrences of 'Proposition 11.5': %d" % c)
    anchor("[126] v2 Theorem 9.10", A, "Theorem 9.10. Let G be a parahoric group scheme over OE.", 1547)
    anchor("[126] v2 Corollary 11.6", A, "Corollary 11.6. Let C be a perfect non-archimedean", 1869)
    print()

    # A8. [128], where its extraction is present: the closest statement is the rank-one
    # case, stated in one sentence of a proof, by citation only.
    if os.path.exists(os.path.join(SRC, GIZ)):
        path, L = load(GIZ)
        h = sha(path)
        print("sha256 %s  %s" % (h, GIZ))
        check(h.startswith("6a5675a4"), "[128]: hash prefix 6a5675a4 as recorded at its first reading")
        npages = sum(1 for s in L if s.startswith("=== page "))
        check(npages == 62, "[128]: %d pages" % npages)
        RO = "\U0001d445\u25e6"           # R followed by a small circle: R^o, the power-bounded elements
        WRO = "\U0001d54e(" + RO + ")"    # W(R^o), double-struck W
        kd = anchor("[128] Definition 7.1", L, "Definition 7.1. Let ", 2902, 42)
        if kd is not None:
            check(("Spa(\U0001d445, " + RO + ")") in L[kd], "[128] Definition 7.1: T = Spa(R, R^o)")
        kp = anchor("[128] Proposition 7.4", L, "Proposition 7.4. Let ", 2964, 43)
        s0 = kp if kp is not None else 0
        anchor("[128] Proposition 7.4(3)", L, "is a product of points, the diagrams", 2969, 43, start=s0)
        kpr = anchor("[128] the proof of Proposition 7.4", L, "Proof. The first claim is [PR24, Proposition 2.1.3]", 2988, 43, start=s0)
        anchor("[128] the proof of 7.4(3) begins", L, "For the third claim,", 2990, 43, start=s0)
        anchor("[128] the proof of 7.4(3), the identification", L, "GAGA [Ked20, Theorem 3.8], we can identify the category", 2991, 43, start=s0)
        kb = anchor("[128] the proof of 7.4(3), the bundles", L, "with the category of ", 2997, 44, start=s0)
        ks = anchor("[128] the proof of 7.4(3), the sentence", L, "is a product of points, by [Ans22,", 3001, 44, start=s0)
        anchor("[128] the sentence, its citations", L, "Theorem 1.1]) (see [Gle21, Proposition 2.1.17]), any such", 3002, 44, start=s0)
        anchor("[128] the sentence, the extension", L, "-bundle extends uniquely to a", 3002, 44, start=s0)
        ku = anchor("[128] the next sentence uses it", L, "This proves that the outer diagram is Cartesian.", 3003, 44, start=s0)
        kq = None
        for k in range(s0, len(L)):
            if L[k].strip() == "\u25a1":
                kq = k
                break
        check(kq is not None and kq + 1 == 3012 and page_of(L, kq) == 44,
              "[128] the end-of-proof box (U+25A1) after Proposition 7.4: line %s, page %s"
              % (None if kq is None else kq + 1, None if kq is None else page_of(L, kq)))
        anchor("[128] Remark 7.5", L, "Remark 7.5. ", 3013, 44, start=s0)
        k76 = anchor("[128] Proposition 7.6", L, "Proposition 7.6. Let ", 3020, 44, start=s0)
        if None not in (kpr, kb, ks, ku, kq, k76):
            check(("Spec " + WRO + " \u29f5({") in L[kb] and "\u2229{[" in L[kb],
                  "[128] line %d: the bundles live over Spec W(R^o) minus ({pi = 0} meet {[varpi] = 0})" % (kb + 1))
            check(L[ku].startswith("Spec " + WRO + ". This proves"),
                  "[128] line %d: the extension is to Spec W(R^o), and the next sentence uses it" % (ku + 1))
            joined = " ".join(L[ks:ku + 1])
            st = joined.find("is a product of points, by [Ans22,")
            i_ans = joined.find("by [Ans22, Theorem 1.1])")
            i_gle = joined.find("(see [Gle21, Proposition 2.1.17])")
            i_ext = joined.find("extends uniquely")
            end = joined.find("Spec " + WRO + ". This proves")
            check(st >= 6 and joined[st - 6:st] == ". As \U0001d446",
                  "[128] the sentence begins 'As S is a product of points'")
            check(0 <= st < i_ans < i_gle < i_ext < end,
                  "[128] its justification, before 'extends uniquely', is the citation of "
                  "[Ans22, Theorem 1.1] and [Gle21, Proposition 2.1.17]")
            check(". " not in joined[st:end],
                  "[128] the citations and the extension are one sentence, which ends at 'Spec W(R^o).'")
            heads = [k + 1 for k in range(kpr + 1, kq)
                     if re.match(r"(Proposition|Lemma|Theorem|Corollary|Remark|Definition|Example|Construction) \d+\.\d+\. ", L[k])]
            check(kpr < ks < kq and not heads,
                  "[128] the sentence lies inside the proof of Proposition 7.4 (lines %d to %d), "
                  "with no numbered statement between (found %s)" % (kpr + 1, kq + 1, heads))
            no_proof_between("[128] the proof of Proposition 7.4", L, kpr, kq)
            check(("be a product of points with \U0001d445+ = " + RO + "= \u220f") in L[k76]
                  and "\U0001d442\U0001d436\U0001d456" in L[k76 + 1],
                  "[128] Proposition 7.6: a product of points with R+ = R^o = prod O_C_i, rank-one factors")
        pts = [k + 1 for k, s in enumerate(L) if "\u29f5" in s and "Spec" in s]
        check(pts == [2997], "[128] a spectrum minus a closed set is written only at line(s) %s" % pts)
        ext = [k + 1 for k, s in enumerate(L) if "extends uniquely" in s.lower() or "extend uniquely" in s.lower()]
        check(ext == [3002], "[128] 'extends uniquely' occurs only at line(s) %s" % ext)
        pun = [k + 1 for k, s in enumerate(L) if "punctured" in s.lower()]
        check(pun == [4165], "[128] 'punctured' occurs only at line(s) %s, in the title of [Ans22]" % pun)
        exact_line("[128] bibliography key [Ans22]", L, "[Ans22]", 4164, 60)
        anchor("[128] [Ans22] is the published [126]", L, "Extending torsors on the punctured Spec", 4165, 60)
        anchor("[128] [Ans22], its volume and pages", L, "2022(783):227", 4165, 60)
        exact_line("[128] bibliography key [Gle21]", L, "[Gle21]", 4217, 61)
        anchor("[128] [Gle21] is [125], version 2, cited on p. 44 only", L, "arXiv:2012.05483v2. 44", 4218, 61)
        print("[128]: that no other statement of it proves Proposition 13.2.69 is a reading of the "
              "whole text, which these counts support")
    else:
        print("[128] (arXiv:2307.00887): the extraction is absent; nothing to check")
    print()
else:
    print("Part A is skipped: it needs the plain-text extractions of the texts it cites in a folder named "
          "sources beside the folder of this program.")
    print()

print("Part B: exact checks in the two-variable model B = Z[x, y]")
print()


class LP:
    """Polynomial in x, y, 1/x and 1/y with integer coefficients: {(i, j): c}."""

    def __init__(self, d=None):
        self.d = {}
        if d:
            for k, v in d.items():
                if v:
                    self.d[k] = self.d.get(k, 0) + v
            self.d = {k: v for k, v in self.d.items() if v}

    @staticmethod
    def mono(i, j, c=1):
        return LP({(i, j): c})

    def __add__(self, o):
        r = dict(self.d)
        for k, v in o.d.items():
            r[k] = r.get(k, 0) + v
        return LP(r)

    def __neg__(self):
        return LP({k: -v for k, v in self.d.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        r = {}
        for (a, b), u in self.d.items():
            for (c, e), v in o.d.items():
                r[(a + c, b + e)] = r.get((a + c, b + e), 0) + u * v
        return LP(r)

    def __eq__(self, o):
        return self.d == o.d

    def minx(self):
        return min((k[0] for k in self.d), default=0)

    def miny(self):
        return min((k[1] for k in self.d), default=0)

    def unit_monomial(self):
        if len(self.d) != 1:
            return None
        (k, v), = self.d.items()
        return (k, v) if v in (1, -1) else None


ZERO = LP()
ONE = LP.mono(0, 0)


def mm(P, Q):
    return [[P[0][0] * Q[0][0] + P[0][1] * Q[1][0], P[0][0] * Q[0][1] + P[0][1] * Q[1][1]],
            [P[1][0] * Q[0][0] + P[1][1] * Q[1][0], P[1][0] * Q[0][1] + P[1][1] * Q[1][1]]]


def det(P):
    return P[0][0] * P[1][1] - P[0][1] * P[1][0]


def inv(P):
    um = det(P).unit_monomial()
    assert um is not None, "determinant is not a unit monomial"
    (i, j), s = um
    dinv = LP.mono(-i, -j, s)
    return [[P[1][1] * dinv, -P[0][1] * dinv], [-P[1][0] * dinv, P[0][0] * dinv]]


def meq(P, Q):
    return all(P[r][c] == Q[r][c] for r in range(2) for c in range(2))


def minx(P):
    return min(P[r][c].minx() for r in range(2) for c in range(2))


def miny(P):
    return min(P[r][c].miny() for r in range(2) for c in range(2))


def over_x_chart(P):
    """Entries in B[1/x]: no negative power of y."""
    return miny(P) >= 0


def over_y_chart(P):
    return minx(P) >= 0


def times_x(P, n):
    return [[P[r][c] * LP.mono(n, 0) for c in range(2)] for r in range(2)]


# B1. The monomial family.
count = 0
attained = 0
ok_all = True
for N in range(1, 9):
    for j in range(N):
        for k in range(N):
            g = [[ONE, LP.mono(j - N, k - N)], [ZERO, ONE]]
            a = [[ZERO, LP.mono(j - N, 0)], [LP.mono(N - j, 0), LP.mono(0, N - k)]]
            b = mm(inv(g), a)
            ok = (meq(mm(g, b), a)
                  and det(a) == LP.mono(0, 0, -1) and det(b) == LP.mono(0, 0, -1)
                  and over_x_chart(a) and over_x_chart(inv(a))
                  and over_y_chart(b) and over_y_chart(inv(b))
                  and minx(times_x(a, N)) >= 0 and minx(times_x(inv(a), N)) >= 0
                  and miny(b) >= -N and miny(inv(b)) >= -N)
            ok_all = ok_all and ok
            count += 1
            if j == 0 and minx(a) == -N:
                attained += 1
check(ok_all, "B1: %d monomial glueings factor as g = a b^-1 with the sandwich x^N a, x^N a^-1 over B" % count)
check(attained == sum(range(1, 9)), "B1: the exponent -N occurs in a whenever j = 0 (%d cases)" % attained)

# B2. The binomial family.
ok_all = True
att = 0
for N in range(2, 11):
    c = LP.mono(-1, -N) + LP.mono(-N, -1)          # (x^(N-1) + y^(N-1)) / (x y)^N
    g = [[ONE, c], [ZERO, ONE]]
    a = [[LP.mono(1 - N, 0), LP.mono(-N, N - 2, -1)],
         [LP.mono(1, 1), LP.mono(N - 1, 0) - LP.mono(0, N - 1)]]
    b = mm(inv(g), a)
    ok = (det(a) == ONE and det(b) == ONE and meq(mm(g, b), a)
          and over_x_chart(a) and over_x_chart(inv(a))
          and over_y_chart(b) and over_y_chart(inv(b))
          and minx(times_x(a, N)) >= 0 and minx(times_x(inv(a), N)) >= 0)
    ok_all = ok_all and ok
    if minx(a) == -N:
        att += 1
check(ok_all, "B2: the binomial glueings for N = 2..10 factor, determinant 1, with the sandwich at exponent N")
check(att == 9, "B2: the exponent -N occurs in a for each of the 9 values of N")

# B3. A presentation by idempotents that are not integral.
yx = LP.mono(-1, 1)      # y/x
xy_ = LP.mono(1, -1)     # x/y
e = [[ONE, yx], [ZERO, ZERO]]
f = [[ZERO, ZERO], [xy_, ONE]]
gl = LP.mono(2, -1)      # the glueing unit x^2 / y
gi = LP.mono(-2, 1)
alpha = [[ZERO, ZERO], [gl, gl * yx]]
beta = [[gi * xy_, gi], [ZERO, ZERO]]
check(meq(mm(e, e), e) and meq(mm(f, f), f), "B3: e and f are idempotent")
check(meq(mm(beta, alpha), e) and meq(mm(alpha, beta), f), "B3: beta alpha = e and alpha beta = f")
check(meq(mm(alpha, e), alpha) and meq(mm(f, alpha), alpha) and meq(mm(e, beta), beta) and meq(mm(beta, f), beta),
      "B3: alpha = f alpha e and beta = e beta f")
# Denominator exponent of the datum: least N with (x y)^N alpha, (x y)^N beta over B,
# x^N e over B and y^N f over B.
def least_N():
    for N in range(0, 10):
        s = LP.mono(N, N)
        ok = all(((s * alpha[r][c]).minx() >= 0 and (s * alpha[r][c]).miny() >= 0
                  and (s * beta[r][c]).minx() >= 0 and (s * beta[r][c]).miny() >= 0
                  and (LP.mono(N, 0) * e[r][c]).minx() >= 0
                  and (LP.mono(0, N) * f[r][c]).miny() >= 0)
                 for r in range(2) for c in range(2))
        if ok:
            return N
    return None
N3 = least_N()
check(N3 == 2, "B3: the denominator exponent of the datum is N = %s" % N3)
# Sections: w in B[1/x]^2 with e w = w and alpha w in B[1/y]^2. e w = w forces w2 = 0;
# alpha w = (0, (x^2/y) w1). For w1 = x^m y^n (n >= 0): in B[1/y] iff m + 2 >= 0.
sec = []
for m in range(-6, 3):
    w1 = LP.mono(m, 0)
    aw = gl * w1
    if aw.minx() >= 0:
        sec.append(m)
check(min(sec) == -2, "B3: the sections have least x-exponent %d, so they are {(h/x^2, 0) : h in B}" % min(sec))
check(min(sec) >= -N3, "B3: the sections lie in x^-N B^2 with N = %d, as the sandwich says" % N3)
print()

if FAILS:
    print("FAILED: %d" % len(FAILS))
    sys.exit(1)
print("all checks passed")
