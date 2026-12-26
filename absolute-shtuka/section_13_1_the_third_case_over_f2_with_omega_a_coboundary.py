"""Over F_2, the third case of the line with omega of coboundary form, omega = s1^4 + s1^3 = s1^2 (psi(s1) + s1):
phi = 1, phi' = s1 + s1^3 + s1^4, and (y0, y0') = (1, 0), (0, 1), (1, 1): the item of Remark 13.1.43 on the third
case over F_2 (25 December 2026).  First-order solution space at k = 1 (the functions of
section_13_1_the_third_case_at_the_first_order_one_modulo_a_large_prime_and_over_f2.py, which it imports)."""
import section_13_1_the_third_case_at_the_first_order_one_modulo_a_large_prime_and_over_f2 as L
L.P = 2
for y0, y0p in ((1, 0), (0, 1), (1, 1)):
    hom, dim, dnon, ex = L.first_order_space([1], [0, 1, 0, 1, 1], y0, y0p, 6)
    print(f'F_2, omega = s1^4 + s1^3, (y0, y0\') = ({y0}, {y0p}): homogeneous {hom}; dimension {dim}; '
          f'non-separated part {dnon}', flush=True)
    if ex:
        print('    example:', ex)
