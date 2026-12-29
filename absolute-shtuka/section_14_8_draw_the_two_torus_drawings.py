"""The two torus drawings of the figure on which the stroke with every switch open crosses at no mark, as SVG (27 December 2026).

Reads data/section_14_8_the_torus_drawings.json (exact rational positions on the flat torus R^2 / Z^2, written by the program
section_14_8_the_torus_drawings_on_which_the_open_stroke_crosses_at_no_mark_data). Nothing is measured from a picture: the positions are those of the data, moved by
an exact translation of the torus chosen for legibility, and the embedding is tested again here in exact arithmetic
by a routine that shares no code with the data program.

How the stroke is shown. With every switch open the forward arc is paired with the nearer chord and the backward arc
with the farther chord. In these two drawings each pair lies side by side round its mark, so the stroke touches
itself at the mark and does not cross. Each mark is opened: the two passes of the stroke are rounded off inside
their own sectors, and the whole figure is then one closed curve that meets itself nowhere.

Format: white ground, black ink, one red (the triangle), no grey; no label lies over a line, which is tested
geometrically below (the least clearance between a label and any stroke is printed).
"""
import json
import math
import sys
from fractions import Fraction as Fr

RED = '#a81810'
S = 560.0
OX, OY = 80.0, 96.0
W, H = 720, 880
FS = 17.0
R_CORNER = 15.0
DELTA = 4.5
WIDTH = {'arc': 2.6, 'line': 1.1, 'triangle': 1.9}
COLOUR = {'arc': '#000000', 'line': '#000000', 'triangle': RED}


def say(*a):
    print(*a, flush=True)


def translate(d, T):
    pos = {int(k): (Fr(v[0]), Fr(v[1])) for k, v in d['pos'].items()}
    new, sh = {}, {}
    for k, (x, y) in pos.items():
        X, Y = x + T[0], y + T[1]
        fx, fy = math.floor(X), math.floor(Y)
        new[k] = (X - fx, Y - fy)
        sh[k] = (fx, fy)
    segs = [(kind, a, b, tx + sh[b][0] - sh[a][0], ty + sh[b][1] - sh[a][1]) for kind, a, b, tx, ty in d['segments']]
    return new, segs


# ------------------------------------------------------------------ the exact test of the embedding (own routine)
def orient(p, q, r):
    v = (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    return (v > 0) - (v < 0)


def on_closed(p, a, b):
    return orient(a, b, p) == 0 and min(a[0], b[0]) <= p[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= p[1] <= max(a[1], b[1])


def meet(a, b, c, d):
    """The closed segments ab and cd share a point."""
    o1, o2, o3, o4 = orient(a, b, c), orient(a, b, d), orient(c, d, a), orient(c, d, b)
    if o1 * o2 < 0 and o3 * o4 < 0:
        return True
    return on_closed(c, a, b) or on_closed(d, a, b) or on_closed(a, c, d) or on_closed(b, c, d)


def exact_defects(pos, segs):
    lifted = [(pos[a], (pos[b][0] + tx, pos[b][1] + ty)) for kind, a, b, tx, ty in segs]
    bad = []
    for i1, (A1, B1) in enumerate(lifted):
        for i2 in range(i1, len(lifted)):
            for i in range(-3, 4):
                for j in range(-3, 4):
                    if i1 == i2 and (i, j) == (0, 0):
                        continue
                    A2 = (lifted[i2][0][0] + i, lifted[i2][0][1] + j)
                    B2 = (lifted[i2][1][0] + i, lifted[i2][1][1] + j)
                    shared = [p for p in (A1, B1) if p in (A2, B2)]
                    if not shared:
                        if meet(A1, B1, A2, B2):
                            bad.append((i1, i2, i, j, 'meet'))
                    else:
                        if len(shared) == 2:
                            bad.append((i1, i2, i, j, 'the same segment twice'))
                            continue
                        p = shared[0]
                        q1 = B1 if A1 == p else A1
                        q2 = B2 if A2 == p else A2
                        if on_closed(q1, A2, B2) or on_closed(q2, A1, B1):
                            bad.append((i1, i2, i, j, 'overlap at a mark'))
    pts = {}
    for k, p in pos.items():
        if p in pts:
            bad.append(('two marks at one point', pts[p], k))
        pts[p] = k
    return bad


# ------------------------------------------------------------------ the picture
def build(d, T, flip, title, caption, fname):
    pos, segs = translate(d, T)
    bad = exact_defects(pos, segs)
    say('  exact test of the straight drawing after the translation (%s, %s): defects %s' % (T[0], T[1], bad))
    assert not bad

    def disp(x, y):
        fx = float(x)
        fy = float(y)
        return (OX + S * (1 - fx) if flip else OX + S * fx, OY + S * (1 - fy))

    def dvec(dx, dy):
        return (-S * float(dx) if flip else S * float(dx), -S * float(dy))

    # the four ends at every mark: role -> (segment index, lattice displacement from the mark)
    ends = {k: {} for k in pos}
    order = {int(k): v for k, v in d['order'].items()}
    for si, (kind, a, b, tx, ty) in enumerate(segs):
        dab = (pos[b][0] + tx - pos[a][0], pos[b][1] + ty - pos[a][1])
        if kind == 'arc':
            fwd = (b - a) % 9 == 1          # the stored order runs forward
            ra, rb = ('F', 'B') if fwd else ('B', 'F')
        else:
            ra = [r for r, far in order[a] if far == b and r in 'NR'][0]
            rb = [r for r, far in order[b] if far == a and r in 'NR'][0]
        ends[a][ra] = (si, dab)
        ends[b][rb] = (si, (-dab[0], -dab[1]))
    assert all(sorted(ends[k]) == ['B', 'F', 'N', 'R'] for k in pos)

    # the open pairing lies side by side at every mark: F and N adjacent in the rotation
    for k in pos:
        ro = [r for r, far in order[k]]
        i = ro.index('F')
        assert ro[(i + 1) % 4] == 'N' or ro[(i - 1) % 4] == 'N', (k, ro)

    seglen = [math.hypot(*dvec(*ends[a][[r for r in ends[a] if ends[a][r][0] == si][0]][1])) for si, (kind, a, b, tx, ty) in enumerate(segs)]
    rc = min(R_CORNER, 0.36 * min(seglen))
    corner = {}                 # (mark, role) -> (A, control, apex), relative to the mark, in pixels
    angles = []
    for k in pos:
        for r1, r2 in (('F', 'N'), ('R', 'B')):
            u1 = dvec(*ends[k][r1][1])
            u2 = dvec(*ends[k][r2][1])
            n1, n2 = math.hypot(*u1), math.hypot(*u2)
            u1 = (u1[0] / n1, u1[1] / n1)
            u2 = (u2[0] / n2, u2[1] / n2)
            bx, by = u1[0] + u2[0], u1[1] + u2[1]
            nb = math.hypot(bx, by)
            ang = math.degrees(math.acos(max(-1.0, min(1.0, u1[0] * u2[0] + u1[1] * u2[1]))))
            angles.append(ang)
            bx, by = bx / nb, by / nb
            A = (rc * u1[0], rc * u1[1])
            C = (rc * u2[0], rc * u2[1])
            Q = (DELTA * bx, DELTA * by)
            apex = ((A[0] + 2 * Q[0] + C[0]) / 4, (A[1] + 2 * Q[1] + C[1]) / 4)
            corner[(k, r1)] = (A, ((A[0] + Q[0]) / 2, (A[1] + Q[1]) / 2), apex)
            corner[(k, r2)] = (C, ((C[0] + Q[0]) / 2, (C[1] + Q[1]) / 2), apex)

    # every segment as a path: half a rounded corner, the straight part, half a rounded corner
    paths = []                  # (kind, list of sampled points, svg path string) for every copy that meets the square
    for si, (kind, a, b, tx, ty) in enumerate(segs):
        ra = [r for r in ends[a] if ends[a][r][0] == si][0]
        rb = [r for r in ends[b] if ends[b][r][0] == si][0]
        Pa = disp(*pos[a])
        dv = dvec(*ends[a][ra][1])
        Pb = (Pa[0] + dv[0], Pa[1] + dv[1])
        Aa, ca, xa = corner[(a, ra)]
        Ab, cb, xb = corner[(b, rb)]
        p0 = (Pa[0] + xa[0], Pa[1] + xa[1])
        c0 = (Pa[0] + ca[0], Pa[1] + ca[1])
        p1 = (Pa[0] + Aa[0], Pa[1] + Aa[1])
        p2 = (Pb[0] + Ab[0], Pb[1] + Ab[1])
        c3 = (Pb[0] + cb[0], Pb[1] + cb[1])
        p3 = (Pb[0] + xb[0], Pb[1] + xb[1])
        for i in range(-3, 4):
            for j in range(-3, 4):
                off = dvec(i, j)
                q = [(p[0] + off[0], p[1] + off[1]) for p in (p0, c0, p1, p2, c3, p3)]
                pts = []
                for t in range(9):
                    s = t / 8.0
                    pts.append(((1 - s) ** 2 * q[0][0] + 2 * s * (1 - s) * q[1][0] + s * s * q[2][0], (1 - s) ** 2 * q[0][1] + 2 * s * (1 - s) * q[1][1] + s * s * q[2][1]))
                n = max(2, int(math.hypot(q[3][0] - q[2][0], q[3][1] - q[2][1]) / 1.5))
                for t in range(1, n + 1):
                    s = t / float(n)
                    pts.append((q[2][0] + s * (q[3][0] - q[2][0]), q[2][1] + s * (q[3][1] - q[2][1])))
                for t in range(1, 9):
                    s = t / 8.0
                    pts.append(((1 - s) ** 2 * q[3][0] + 2 * s * (1 - s) * q[4][0] + s * s * q[5][0], (1 - s) ** 2 * q[3][1] + 2 * s * (1 - s) * q[4][1] + s * s * q[5][1]))
                inside = [p for p in pts if OX - 1 <= p[0] <= OX + S + 1 and OY - 1 <= p[1] <= OY + S + 1]
                if not inside:
                    continue
                svg = 'M %.2f %.2f Q %.2f %.2f %.2f %.2f L %.2f %.2f Q %.2f %.2f %.2f %.2f' % (q[0][0], q[0][1], q[1][0], q[1][1], q[2][0], q[2][1], q[3][0], q[3][1], q[4][0], q[4][1], q[5][0], q[5][1])
                paths.append((kind, inside, svg, si))

    # the two passes of the stroke at a mark keep apart: least distance between sampled points of different strands
    least_gap = 1e9
    for k in pos:
        Pk = disp(*pos[k])
        s1 = [(Pk[0] + corner[(k, r)][2][0], Pk[1] + corner[(k, r)][2][1]) for r in ('F', 'R')]
        least_gap = min(least_gap, math.hypot(s1[0][0] - s1[1][0], s1[0][1] - s1[1][1]))

    # where segments cross the sides of the square, to keep the arrowheads clear of them
    def side_crossings(vertical):
        out = []
        for kind, pts, svg, si in paths:
            for p, q in zip(pts, pts[1:]):
                for edge in ((OX, OX + S) if vertical else (OY, OY + S)):
                    a, b = (p[0], q[0]) if vertical else (p[1], q[1])
                    if (a - edge) * (b - edge) <= 0 and a != b:
                        s = (edge - a) / (b - a)
                        out.append((p[1] + s * (q[1] - p[1]) - OY) / S if vertical else (p[0] + s * (q[0] - p[0]) - OX) / S)
        return out

    def free_place(cross):
        best = None
        for t in range(8, 93):
            u = t / 100.0
            dmin = min([abs(u - c) for c in cross] + [1.0])
            if best is None or dmin > best[0] + 1e-9:
                best = (dmin, u)
        return best

    gv, uv = free_place(side_crossings(True))
    gh, uh = free_place(side_crossings(False))

    arrow_points = [(OX, OY + S * uv), (OX + S, OY + S * uv), (OX + S * uh - 5, OY), (OX + S * uh + 5, OY), (OX + S * uh - 5, OY + S), (OX + S * uh + 5, OY + S)]

    # labels
    def clearance(box):
        x0, y0, x1, y1 = box
        m = 1e9
        for kind, pts, svg, si in paths:
            hw = WIDTH[kind] / 2
            for p in pts:
                dx = max(x0 - p[0], 0.0, p[0] - x1)
                dy = max(y0 - p[1], 0.0, p[1] - y1)
                m = min(m, math.hypot(dx, dy) - hw)
        m = min(m, x0 - OX, OX + S - x1, y0 - OY, OY + S - y1)
        for ax, ay in arrow_points:          # the arrowheads on the sides, each taken as a disc of radius 8
            dx = max(x0 - ax, 0.0, ax - x1)
            dy = max(y0 - ay, 0.0, ay - y1)
            m = min(m, math.hypot(dx, dy) - 8.0)
        return m

    labels = {}
    for k in sorted(pos):
        Pk = disp(*pos[k])
        w = 0.60 * FS * len(str(k)) + 2.0
        h = 0.74 * FS
        best = None
        for rho in (16, 18, 20, 22, 25, 28, 32):
            for deg in range(0, 360, 5):
                cx = Pk[0] + rho * math.cos(math.radians(deg))
                cy = Pk[1] + rho * math.sin(math.radians(deg))
                box = (cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2)
                c = clearance(box)
                for k2, (b2, _) in labels.items():
                    dx = max(b2[0] - box[2], 0.0, box[0] - b2[2])
                    dy = max(b2[1] - box[3], 0.0, box[1] - b2[3])
                    c = min(c, math.hypot(dx, dy))
                key = (min(c, 6.0), -rho, c)
                if best is None or key > best[0]:
                    best = (key, box, (cx, cy))
        labels[k] = (best[1], best[2])
        assert best[0][2] >= 2.5, ('label too close to a line', k, best[0])
    least_label = min(clearance(b) for b, _ in labels.values())

    # ---------------------------------------------------------------- write the SVG
    o = []
    o.append('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d">' % (W, H, W, H))
    o.append('<rect x="0" y="0" width="%d" height="%d" fill="#ffffff"/>' % (W, H))
    o.append('<clipPath id="square"><rect x="%.2f" y="%.2f" width="%.2f" height="%.2f"/></clipPath>' % (OX, OY, S, S))
    o.append('<g clip-path="url(#square)" fill="none" stroke-linecap="butt" stroke-linejoin="round">')
    for kind in ('line', 'triangle', 'arc'):
        for kd, pts, svg, si in paths:
            if kd == kind:
                o.append('<path d="%s" stroke="%s" stroke-width="%.1f"/>' % (svg, COLOUR[kind], WIDTH[kind]))
    o.append('</g>')
    # white outside the square, for a renderer that does not clip
    o.append('<path d="M 0 0 H %d V %d H 0 Z M %.2f %.2f V %.2f H %.2f V %.2f Z" fill="#ffffff" fill-rule="evenodd"/>' % (W, H, OX, OY, OY + S, OX + S, OY))
    o.append('<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="none" stroke="#000000" stroke-width="0.8" stroke-dasharray="1.5 4"/>' % (OX, OY, S, S))
    o.append('<text x="%.1f" y="46" font-family="DIN Condensed, DIN Alternate, Avenir Next, sans-serif" font-weight="bold" font-size="25" fill="#000000">%s</text>' % (OX, title[0]))
    o.append('<text x="%.1f" y="72" font-family="DIN Condensed, DIN Alternate, Avenir Next, sans-serif" font-weight="bold" font-size="19" fill="#000000">%s</text>' % (OX, title[1]))
    # arrowheads: one on the left and right sides, two on the top and bottom sides
    yv = OY + S * uv
    for x in (OX, OX + S):
        o.append('<path d="M %.2f %.2f L %.2f %.2f L %.2f %.2f Z" fill="#000000"/>' % (x, yv - 7, x - 4.5, yv + 5, x + 4.5, yv + 5))
    xh = OX + S * uh
    for y in (OY, OY + S):
        for dx in (-5.0, 5.0):
            o.append('<path d="M %.2f %.2f L %.2f %.2f L %.2f %.2f Z" fill="#000000"/>' % (xh + dx + 6, y, xh + dx - 5, y - 4.5, xh + dx - 5, y + 4.5))
    for k in sorted(pos):
        box, (cx, cy) = labels[k]
        o.append('<text x="%.2f" y="%.2f" text-anchor="middle" font-family="DIN Alternate, Avenir Next, sans-serif" font-weight="bold" font-size="%.0f" fill="#000000">%d</text>' % (cx, cy + 0.37 * FS, FS, k))
    # legend and caption, under the square; each sample stroke stands to the left of its words
    y = OY + S + 34
    x = OX
    for kind, words in (('arc', 'the circle'), ('line', 'the line 1-4-2-8-5-7'), ('triangle', 'the triangle 3-6-9')):
        o.append('<path d="M %.1f %.1f L %.1f %.1f" stroke="%s" stroke-width="%.1f" fill="none"/>' % (x, y - 4.5, x + 34, y - 4.5, COLOUR[kind], WIDTH[kind]))
        o.append('<text x="%.1f" y="%.1f" font-family="Avenir Next, sans-serif" font-size="13" fill="#000000">%s</text>' % (x + 42, y, words))
        x += 42 + 7.4 * len(words) + 30
    for i, ln in enumerate(caption):
        o.append('<text x="%.1f" y="%.1f" font-family="Avenir Next, sans-serif" font-size="13" fill="#000000">%s</text>' % (OX, y + 26 + 19 * i, ln))
    o.append('</svg>')
    with open(fname, 'w') as fh:
        fh.write('\n'.join(o) + '\n')
    say('  written %s | corner radius %.1f px | angle of a pass of the stroke at a mark: from %.1f to %.1f degrees | least gap between the two passes %.1f px'
        % (fname, rc, min(angles), max(angles), least_gap))
    say('  least clearance between a label and any stroke or the square: %.1f px | arrowheads clear of crossings by %.3f and %.3f of a side'
        % (least_label, gv, gh))
    say('  labels (centre of each, in pixels):', {k: (round(c[0], 1), round(c[1], 1)) for k, (bx, c) in sorted(labels.items())})
    say('  positions in the square, exact (x to the %s, y upward):' % ('left' if flip else 'right'))
    for k in sorted(pos):
        say('    mark %d: (%s, %s)' % (k, pos[k][0], pos[k][1]))
    say('  segments with the lattice vector to be added at the second mark:',
        ' '.join('%s %d-%d%s' % (kind, a, b, '' if (tx, ty) == (0, 0) else '(%+d,%+d)' % (tx, ty)) for kind, a, b, tx, ty in segs))
    try:
        import fitz
        doc = fitz.open(fname)
        pix = doc[0].get_pixmap(dpi=96)
        pix.save(fname.replace('.svg', '.preview.png'))
        say('  preview written:', fname.replace('.svg', '.preview.png'))
    except Exception as exc:        # the preview is a convenience only
        say('  no preview:', exc)


data = {(d['line'], d['drawing']): d for d in json.load(open('data/section_14_8_the_torus_drawings.json'))}
args = dict(a.split('=') for a in sys.argv[1:] if '=' in a)
# the translations and the handedness, chosen for legibility: in the first drawing the circle and in the second the
# line lie whole inside the square, and the marks run clockwise as in the flat figure
T1 = tuple(Fr(x) for x in args.get('T1', '9/20,3/10').split(','))
T2 = tuple(Fr(x) for x in args.get('T2', '7/16,0').split(','))
F1 = args.get('F1', '1') == '1'
F2 = args.get('F2', '1') == '1'

say('arguments:', sys.argv[1:])
say('DRAWING 1: the circle bounds a disc and the line winds')
build(data[('1-4-2-8-5-7', 1)], T1, F1,
      ('THE FIGURE ON A TORUS, FIRST DRAWING', 'THE CIRCLE BOUNDS A DISC AND THE LINE WINDS'),
      ['Opposite sides of the square are joined. Every mark is the mean of its four neighbours.',
       'The stroke with every switch open passes each mark twice and crosses itself nowhere;',
       'each mark is opened to show the two passes.',
       'Inside the circle: the chords 1-4, 2-4, 5-7 and 5-8. Across the sides: the triangle and the chords 2-8, 1-7.',
       'The mirror of the figure (1 with 8, 2 with 7, 3 with 6, 4 with 5) is the reflection in the diagonal through 9.'],
      'data/section_14_8_figure_on_a_torus_first_drawing_the_circle_bounds_a_disc.svg')
say('DRAWING 2: the line bounds a disc, the circle and the triangle wind')
build(data[('1-4-2-8-5-7', 2)], T2, F2,
      ('THE FIGURE ON A TORUS, SECOND DRAWING', 'THE LINE BOUNDS A DISC, THE CIRCLE AND THE TRIANGLE WIND'),
      ['Opposite sides of the square are joined. Every mark is the mean of its four neighbours.',
       'The stroke with every switch open passes each mark twice and crosses itself nowhere;',
       'each mark is opened to show the two passes.',
       'Inside the line: the arcs 1-2 and 7-8. The circle and the triangle each pass once round the torus.',
       'The mirror of the figure (1 with 8, 2 with 7, 3 with 6, 4 with 5) is the half turn about the mark 9.'],
      'data/section_14_8_figure_on_a_torus_second_drawing_the_line_bounds_a_disc.svg')
