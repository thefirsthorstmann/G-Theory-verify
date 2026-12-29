"""The case counts of Rules 13.4.6 to 13.4.10 and 13.4.12 of version 8, counted from their wording.

Each case of a rule is coded as it is worded in the paper, and the pairs (classes, S) that satisfy
it are counted over all placements of classes and all 64 sign vectors S.  Places are 0, ..., 5
(place k + 1 of the paper), read cyclically; A is the set of places with S = -1.

Pinned, all exact:
 - level 20 (Rule 13.4.6):  18, 40, 72, 24, 96, 48; total 298;
 - level 36 (Rule 13.4.7):  72, 36, 36, 54, 72; total 270;
 - level 60 (Rule 13.4.8):  12, 24, 96, 48, 48; total 228;
 - level 84 (Rule 13.4.9):  24, 36, 36, 72; total 168;
 - level 28 (Rule 13.4.10): 36, 48, 12, 24, 36, 36, 36, 36, 12, 12; total 288;
 - level 52 (Rule 13.4.12): 24, 72, 36, 24, 72; total 228;
 - no pair satisfies two cases of one rule;
 - where a case names one end a of an axis, or one of the two sets P and Q, the other choice gives
   the same answer.

The program does not decide closing: it counts wordings.  Run time under a minute.
"""
import sys
import time
from collections import Counter
from itertools import permutations, product

t0 = time.time()
ok = True


def check(name, cond):
    global ok
    ok &= bool(cond)
    print(f"   {name}: {bool(cond)}")


SIGNS = list(product((1, -1), repeat=6))
ALL = frozenset(range(6))
ODD = frozenset({0, 2, 4})            # the places 1, 3, 5 of the paper
EVEN = frozenset({1, 3, 5})
AXES = [frozenset({k, k + 3}) for k in range(3)]


def minus_set(S):
    return frozenset(k for k in range(6) if S[k] == -1)


def adjacent(k, l):
    return (k - l) % 6 in (1, 5)


def edges_inside(P):
    return [(k, (k + 1) % 6) for k in range(6) if k in P and (k + 1) % 6 in P]


def labels(P):
    """u, v, x1..x4 of Rule 13.4.6 for a set P that is an edge and an isolated place"""
    Q = ALL - P
    e = edges_inside(P)[0]
    u = [k for k in P if k not in e][0]
    v = [k for k in Q if (k - 1) % 6 in P and (k + 1) % 6 in P][0]
    x1 = [k for k in ((u - 1) % 6, (u + 1) % 6) if k != v][0]
    d = (x1 - u) % 6
    return u, v, [(u + i * d) % 6 for i in (1, 2, 3, 4)]


def plus_exactly_on(S, places):
    return all((S[k] == 1) == (k in places) for k in range(6))


def minus_exactly_on(S, places):
    return all((S[k] == -1) == (k in places) for k in range(6))


def rule_20(P, S):
    P = frozenset(P)
    Q = ALL - P
    A = minus_set(S)
    out = []
    if len(P) in (0, 6) and len(A) == 2 and not adjacent(*sorted(A)):
        out.append("first case")
    if P in (ODD, EVEN) and len(A & P) == len(A & Q):
        out.append("second case")
    if len(P) == 3 and len(edges_inside(P)) == 2:
        a = [k for k in P if (k + 1) % 6 in P and (k + 2) % 6 in P][0]
        s = [S[(a + i) % 6] for i in range(6)]
        e1, e2 = (s[2], s[3]), (s[0], s[5])
        if s[1] == s[4] and e2 in (e1, (-e1[0], -e1[1])) and len({s[2], s[3], s[0], s[5]}) > 1:
            out.append("third case, first alternative")
        if s[1] != s[4] and ((e1 == (s[1], s[1]) and e2 == (1, -1)) or (e2 == (s[1], s[1]) and e1 == (1, -1))):
            out.append("third case, second alternative")
    if len(P) == 3 and len(edges_inside(P)) == 1:
        u, v, x = labels(P)
        sx = [S[k] for k in x]
        alternate = sx[0] != sx[1] and sx[1] != sx[2] and sx[2] != sx[3]
        two_and_two = sx[0] == sx[1] and sx[2] == sx[3] and sx[0] != sx[2]
        if S[u] == S[v] and (alternate or two_and_two):
            out.append("fourth case, first alternative")
        if S[u] != S[v]:
            others = [k for k in x if S[k] != S[u]]
            w = u if S[u] == -1 else v
            if len(others) == 1 and (adjacent(others[0], w) or (others[0] - w) % 6 == 3):
                out.append("fourth case, second alternative")
    return out


def rule_36(j, S):
    A = minus_set(S)
    out = []
    counts = sorted(j.count(c) for c in range(3))
    t222 = counts == [2, 2, 2]
    t51 = False
    p = None
    if counts == [0, 1, 5]:
        b = [c for c in range(3) if j.count(c) == 5][0]
        p = [k for k in range(6) if j[k] != b][0]
        t51 = j[p] == (b + 1) % 3
    balanced = sorted((j[k] + j[(k + 1) % 6]) % 3 for k in range(6)) == [0, 0, 1, 1, 2, 2]
    if len(A) in (0, 6) and t222 and balanced:
        out.append("first case")
    if A in (ODD, EVEN) and t222 and len({j[k] for k in A}) == 3 and balanced:
        out.append("second case")
    if len(A) == 2 and adjacent(*sorted(A)) and t222:
        hits = 0
        for a in A:
            other = [k for k in A if k != a][0]
            d = (a - other) % 6
            seq = [j[(a + i * d) % 6] for i in range(6)]
            c = seq[0]
            hits += seq == [c, c, (c + 1) % 3, (c + 2) % 3, (c + 1) % 3, (c + 2) % 3]
        assert hits <= 1
        if hits == 1:
            out.append("third case")
    if len(A) == 1:
        a = next(iter(A))
        if t51 and (p - a) % 6 in (2, 3, 4):
            out.append("fourth case, type 51")
        if t222:
            hit = False
            for d in (1, 5):
                seq = [j[(a + i * d) % 6] for i in range(6)]
                c = seq[0]
                hit |= seq in ([c, c, (c + 2) % 3, (c + 1) % 3, (c + 1) % 3, (c + 2) % 3],
                               [c, (c + 1) % 3, c, (c + 2) % 3, (c + 2) % 3, (c + 1) % 3])
            if hit:
                out.append("fourth case, type 222")
    return out


Y3_SETS = lambda x: (frozenset({x[1], x[2]}), frozenset({x[0], x[2]}), frozenset({x[1], x[3]}), frozenset(x))


def rule_60(j, S):
    A = minus_set(S)
    out = []
    vals = sorted(set(j))
    if len(vals) == 2 and (vals[1] - vals[0]) % 4 == 2 and j.count(vals[0]) == 3:
        P = frozenset(k for k in range(6) if j[k] == vals[0])
        ne = len(edges_inside(P))
        if ne == 0 and A in AXES:
            out.append("type Y, first case")
        if ne == 2:
            mid = [k for k in P if (k - 1) % 6 in P and (k + 1) % 6 in P][0]
            if A in AXES and mid not in A:
                out.append("type Y, second case")
        if ne == 1:
            good = [A in Y3_SETS(labels(PP)[2]) for PP in (P, ALL - P)]
            assert good[0] == good[1]
            if good[0]:
                out.append("type Y, third case")
    for c in range(4):
        if j.count(c) == 3 and j.count((c + 1) % 4) == 2 and j.count((c - 1) % 4) == 1:
            D = sorted(k for k in range(6) if j[k] == (c + 1) % 4)
            z = j.index((c - 1) % 4)
            zp = (z + 3) % 6
            if adjacent(*D) and zp in D:
                y = [k for k in D if k != zp][0]
                if A == frozenset({y, (y + 3) % 6}):
                    out.append("type X, D an edge")
            if (D[1] - D[0]) % 6 == 3:
                far = [k for k in D if not adjacent(k, z)]
                assert len(far) == 1
                if A == frozenset({z, zp, far[0]}):
                    out.append("type X, D an axis")
    return out


def matching(j):
    return frozenset(frozenset(k for k in range(6) if j[k] % 3 == r) for r in range(3))


def ends_of_axis_with_two_edges(M):
    return [a for a in range(6) if frozenset({a, (a + 3) % 6}) in M and frozenset({(a + 1) % 6, (a + 2) % 6}) in M
            and frozenset({(a + 4) % 6, (a + 5) % 6}) in M]


def same_answer(results):
    assert len(set(results)) <= 1
    return bool(results) and results[0]


def rule_84(j, S):
    out = []
    M = matching(j)
    steps = [(j[(k + 1) % 6] - j[k]) % 6 for k in range(6)]
    if len(set(steps)) == 1 and steps[0] in (1, 5) and len(set(S)) == 1:
        out.append("(i)")
    r1, r2 = [], []
    for a in ends_of_axis_with_two_edges(M):
        t1, t2 = (j[(a + 1) % 6] - j[a]) % 6, (j[(a + 5) % 6] - j[a]) % 6
        first = False
        if {t1, t2} == {2, 4}:
            edge = {(a + 1) % 6, (a + 2) % 6} if t1 == 4 else {(a + 4) % 6, (a + 5) % 6}
            first = plus_exactly_on(S, edge)
        r1.append(first)
        r2.append(((t1 == 4 and t2 % 2 == 1) or (t2 == 4 and t1 % 2 == 1)) and plus_exactly_on(S, {a, (a + 3) % 6}))
    if same_answer(r1):
        out.append("(ii), first alternative")
    if same_answer(r2):
        out.append("(ii), second alternative")
    for a in range(6):
        b = (a + 1) % 6
        if frozenset({a, b}) in M and frozenset({(a + 2) % 6, (a + 4) % 6}) in M and frozenset({(a + 3) % 6, (a + 5) % 6}) in M:
            ta, tb = (j[(a - 1) % 6] - j[a]) % 6, (j[(a + 2) % 6] - j[b]) % 6
            if (ta == 4 and tb % 2 == 1 and minus_exactly_on(S, {a, b, (a + 2) % 6})) or \
               (tb == 4 and ta % 2 == 1 and minus_exactly_on(S, {a, b, (a - 1) % 6})):
                out.append("(iii)")
    return out


def rule_52(j, S):
    out = []
    M = matching(j)
    steps = [(j[(k + 1) % 6] - j[k]) % 6 for k in range(6)]
    if M == frozenset(AXES) and len(set(steps)) == 1 and steps[0] in (1, 5) and len(set(S)) == 1:
        out.append("(i)")
    r1, r2 = [], []
    for a in ends_of_axis_with_two_edges(M):
        t1, t2 = (j[(a + 1) % 6] - j[a]) % 6, (j[(a - 1) % 6] - j[a]) % 6
        first = second = False
        if 2 in (t1, t2):
            edge = {(a + 1) % 6, (a + 2) % 6} if t1 == 2 else {(a + 4) % 6, (a + 5) % 6}
            first = minus_exactly_on(S, edge)
        if {t1, t2} == {4, 5}:
            edge = {(a + 1) % 6, (a + 2) % 6} if t1 == 5 else {(a + 4) % 6, (a + 5) % 6}
            second = plus_exactly_on(S, edge)
        r1.append(first)
        r2.append(second)
    if same_answer(r1):
        out.append("(ii), first alternative")
    if same_answer(r2):
        out.append("(ii), second alternative")
    for a in (0, 1):
        if all(frozenset({(a + 2 * i) % 6, (a + 2 * i + 1) % 6}) in M for i in range(3)):
            inside = [steps[(a + 2 * i) % 6] for i in range(3)]
            between = [steps[(a + 2 * i + 1) % 6] for i in range(3)]
            if all(s == 3 for s in inside) and len(set(between)) == 1 and between[0] in (1, 5) and all(s == -1 for s in S):
                out.append("(iii)")
    r4 = []
    for a in range(6):
        if frozenset({a, (a + 3) % 6}) in M and frozenset({(a - 1) % 6, (a + 1) % 6}) in M and frozenset({(a + 2) % 6, (a + 4) % 6}) in M:
            r4.append(steps[(a + 1) % 6] % 2 == 0 and plus_exactly_on(S, {a, (a + 3) % 6}))
    if same_answer(r4):
        out.append("(iv)")
    return out


def rule_28(j, S):
    """the classes of H_7 = {1, 2, 4} are written 2^e with e in Z/3, so that 2c is e + 1 and 4c is e + 2"""
    out = []
    for c in range(3):
        if j.count(c) == 5 and j.count((c + 1) % 3) == 1:
            x = j.index((c + 1) % 3)
            if S[x] == 1 and S[(x + 3) % 6] == 1 and S[(x + 1) % 6] == -1 and S[(x - 1) % 6] == -1 \
                    and S[(x + 2) % 6] * S[(x - 2) % 6] == -1:
                out.append("(a)")
    if sorted(j.count(c) for c in range(3)) != [2, 2, 2]:
        return out
    places = {c: [k for k in range(6) if j[k] == c] for c in range(3)}
    length = {c: min((places[c][1] - places[c][0]) % 6, (places[c][0] - places[c][1]) % 6) for c in range(3)}
    kinds = sorted(length.values())
    if kinds == [1, 1, 1]:
        if all(S[places[c][0]] == S[places[c][1]] for c in range(3)) and sum(S[places[c][0]] == -1 for c in range(3)) % 2 == 1:
            out.append("(b), an odd number of pairs at -")
        if all(s == 1 for s in S):
            out.append("(b), all +")
        if all(S[k] != S[(k + 1) % 6] for k in range(6)):
            out.append("(b), alternating")
    if kinds == [1, 2, 2]:
        c = [e for e in range(3) if length[e] == 1][0]
        a = [k for k in places[c] if (k + 1) % 6 in places[c]][0]
        two, four = (c + 1) % 3, (c + 2) % 3
        near = [(a + 2) % 6, (a - 1) % 6]
        far = [(a + 3) % 6, (a + 4) % 6]
        two_near = [k for k in near if j[k] == two][0]
        two_far = [k for k in far if j[k] == two][0]
        four_near = [k for k in near if j[k] == four][0]
        end_next = (a + 1) % 6 if four_near == (a + 2) % 6 else a
        if plus_exactly_on(S, {two_far}):
            out.append("(c), + only at the place of 2c not adjacent to the edge")
        if minus_exactly_on(S, {a, (a + 1) % 6, two_near}):
            out.append("(c), - at the edge and the place of 2c adjacent to it")
        if minus_exactly_on(S, {four_near, end_next}):
            out.append("(c), - at the place of 4c adjacent to the edge and the end next to it")
    if kinds == [1, 1, 3]:
        z = [e for e in range(3) if length[e] == 3][0]
        edge = places[(z + 1) % 3]
        if minus_exactly_on(S, {edge[0]}) or minus_exactly_on(S, {edge[1]}):
            out.append("(d)")
    if kinds == [3, 3, 3]:
        if len(set(S)) == 1:
            out.append("(e), constant")
        if all(S[k] != S[(k + 1) % 6] for k in range(6)):
            out.append("(e), alternating")
    return out


def count(rule, placements):
    cnt = Counter()
    double = 0
    for j in placements:
        for S in SIGNS:
            cases = rule(j, S)
            double += len(cases) > 1
            for c in cases:
                cnt[c] += 1
    return cnt, double


def report(level, rule_name, rule, placements, expected):
    cnt, double = count(rule, placements)
    print(f"level {level} ({rule_name})")
    for name, n in expected:
        print(f"      {name}: {cnt[name]} pairs (printed in the rule: {n})")
    check(f"the counts are {', '.join(str(n) for _, n in expected)}, total {sum(n for _, n in expected)}, and no pair satisfies two cases",
          [cnt[name] for name, _ in expected] == [n for _, n in expected] and set(cnt) <= {name for name, _ in expected} and double == 0)


report(20, "Rule 13.4.6", rule_20, [tuple(k for k in range(6) if (mask >> k) & 1) for mask in range(64)],
       [("first case", 18), ("second case", 40), ("third case, first alternative", 72), ("third case, second alternative", 24),
        ("fourth case, first alternative", 96), ("fourth case, second alternative", 48)])
report(36, "Rule 13.4.7", rule_36, list(product(range(3), repeat=6)),
       [("first case", 72), ("second case", 36), ("third case", 36), ("fourth case, type 51", 54), ("fourth case, type 222", 72)])
report(60, "Rule 13.4.8", rule_60, list(product(range(4), repeat=6)),
       [("type Y, first case", 12), ("type Y, second case", 24), ("type Y, third case", 96), ("type X, D an edge", 48),
        ("type X, D an axis", 48)])
report(84, "Rule 13.4.9", rule_84, list(permutations(range(6))),
       [("(i)", 24), ("(ii), first alternative", 36), ("(ii), second alternative", 36), ("(iii)", 72)])
report(28, "Rule 13.4.10", rule_28, list(product(range(3), repeat=6)),
       [("(a)", 36), ("(b), an odd number of pairs at -", 48), ("(b), all +", 12), ("(b), alternating", 24),
        ("(c), + only at the place of 2c not adjacent to the edge", 36), ("(c), - at the edge and the place of 2c adjacent to it", 36),
        ("(c), - at the place of 4c adjacent to the edge and the end next to it", 36), ("(d)", 36), ("(e), constant", 12),
        ("(e), alternating", 12)])
report(52, "Rule 13.4.12", rule_52, list(permutations(range(6))),
       [("(i)", 24), ("(ii), first alternative", 72), ("(ii), second alternative", 36), ("(iii)", 24), ("(iv)", 72)])

print()
print("ALL HOLD:", ok)
print(f"({time.time() - t0:.1f} s)")
sys.exit(0 if ok else 1)
