"""Independent numerical regression checks for the two geometry families.

Finite-precision image sums here do not establish global minimality.
Run python -B -m unittest discover -s tests -v from the repository root.
"""
import math
import unittest
from decimal import Decimal as D, localcontext
from fractions import Fraction

import chains_check as cert


def energy(points, s):
    """Sum physical pairs in the central cell and ten neighboring cells."""
    total = D(0)
    for i, x in enumerate(points):
        for j, y in enumerate(points):
            sign = 1 if (i - j) % 2 else -1
            for image in range(-5, 6):
                if image or i != j:
                    total += sign * (-s * (x - y + image) ** 2).exp()
    return total / len(points)


h = D('0.001')
r = D('0.2499989024548')
A = (-h, D(0), h, D('0.499'), D('0.5'), D('0.501'))
B = (-h, D(0), h, r, D('0.5'), 1-r)


class RealSpaceChecks(unittest.TestCase):
    def test_bracket_in_position_space(self):
        with localcontext() as ctx:
            ctx.prec = 52
            for arg, lower, upper in [
                ('21.7705678424', '-8.0e-13', '-7.5e-13'),
                ('21.7705678425', '1.1e-12', '1.2e-12'),
            ]:
                delta = energy(A, D(arg)) - energy(B, D(arg))
                self.assertLess(D(lower), delta)
                self.assertLess(delta, D(upper))

    def test_two_endpoint_trials(self):
        self.assertLess(energy(A, D(9)), energy(B, D(9)))
        self.assertGreater(energy(A, D(22)), energy(B, D(22)))

    def test_translation_reflection_and_cyclic_shift(self):
        with localcontext() as ctx:
            ctx.prec = 48
            for points in (A, B):
                e = energy(points, D(15))
                for copy in (
                    tuple(x + D('0.123') for x in points),
                    tuple(-x for x in reversed(points)),
                    points[1:] + (points[0] + 1,),
                ):
                    self.assertLess(abs(energy(copy, D(15)) - e), D('1e-42'))

    def test_first_harmonic_and_extrema(self):
        H, S = cert.H, cert.S
        lo, hi = cert.cr(-H // 9, H // 8)
        self.assertEqual(hi, S)
        self.assertAlmostEqual(lo / S, math.sqrt(0.5), places=14)
        self.assertEqual(cert.cr(H // 4, 3 * H // 4)[0], -S)
        self.assertEqual(cert.cr(-H, H), (-S, S))

    def test_q_bounds_and_score_orientation(self):
        for s, sign in [('21.7705678424', -1), ('21.7705678425', 1)]:
            q = cert.qinterval(Fraction(s))
            self.assertLessEqual(q[0], q[1])
            self.assertLessEqual(q[1] - q[0], 2)
            lo, hi, bound = cert.compare(q, int(r * cert.H))
            self.assertLessEqual(lo, hi)
            self.assertGreater(sign * (lo if sign > 0 else hi), 0)
            self.assertLess(bound * 10**8, cert.S)


if __name__ == '__main__':
    unittest.main()
