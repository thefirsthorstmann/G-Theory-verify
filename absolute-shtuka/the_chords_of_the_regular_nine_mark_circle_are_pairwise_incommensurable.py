"""The chords of the regular nine-mark circle are pairwise incommensurable (24 December 2026; Proposition 14.6(3)).
On a circle with nine equally spaced marks the chord over k steps is 2 sin(k pi / 9), k = 1..4. Checked exactly by
minimal polynomials: every chord against the diameter, and every two distinct chords against each other, have a ratio
whose minimal polynomial has degree above one, so no ratio is rational. Only equal chords share a measure. The counts
(marks, steps, crossings) depend on the cyclic order alone and stay whole under any respacing; the irrationality
belongs to the regular rendering."""
import sympy as sp
x = sp.symbols("x"); c = {k: 2 * sp.sin(k * sp.pi / 9) for k in range(1, 5)}
for k in range(1, 5):
    p = sp.minimal_polynomial(c[k] / 2, x); print("chord %d / diameter: minimal polynomial %s (degree %d)" % (k, p, sp.degree(p, x)))
for j in range(1, 5):
    for k in range(j + 1, 5):
        p = sp.minimal_polynomial(sp.simplify(c[k] / c[j]), x); print("chord %d / chord %d: degree %d  %s" % (k, j, sp.degree(p, x), p))
