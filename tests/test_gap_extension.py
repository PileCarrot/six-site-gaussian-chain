"""Finite-precision checks in direct space, separate from the proof logic."""
import csv
import math
import unittest
from decimal import Decimal as Dec, localcontext
from pathlib import Path

import gap_cover
from phase_table import data
from test_real_space import energy


def points(label, h, t=None):
    half = Dec('.5')
    if label == 'A':
        return -h, Dec(0), h, half-h, half, half+h
    if label == 'B':
        return -h, Dec(0), h, t, half, 1-t
    if label == 'C':
        return -3*h/2, -h/2, h/2, 3*h/2, t, 1-t
    if label == 'D':
        return -2*h, -h, Dec(0), h, 2*h, half
    raise ValueError(label)


class VariableGapChecks(unittest.TestCase):
    def test_triple_energies_and_free_directions(self):
        # These inputs are approximations. No calls to the interval solver.
        for h, s, r, z, shared in [
            ('.05627897709342176', '20.99059899778593',
             '.241808852535366', '.339227061792334', 'ABC'),
            ('.05731881695127893', '20.853407338668372',
             '.240814678745518', '.339534604743460', 'ACD')
        ]:
            with localcontext() as ctx:
                ctx.prec = 42
                vals = {}
                for label, t in zip('ABCD', [None, Dec(r), Dec(z), None]):
                    x = points(label, Dec(h), t)
                    v = vals[label] = energy(x, Dec(s))
                    gaps = [b-a for a, b in zip(x, x[1:]+(x[0]+1,))]
                    self.assertEqual(min(gaps), Dec(h))
                    if t is not None:
                        for sign in (-1, 1):
                            alt = points(label, Dec(h), t+sign*Dec('1e-6'))
                            self.assertGreater(energy(alt, Dec(s)), v)
                for label, v in vals.items():
                    if label in shared:
                        self.assertLess(abs(v-vals['A']), Dec('1e-14'))
                    else:
                        self.assertGreater(v-vals['A'], Dec('1e-5'))

    def test_csv_in_direct_space(self):
        # Only the free coordinates are taken from the floating-point routine.
        # Check the energy differences by summing images, with no q or P_n.
        src = Path(__file__).resolve().parents[1]/'results'/'transitions.csv'
        with src.open(encoding='utf-8') as f, localcontext() as ctx:
            ctx.prec = 32
            rows = list(csv.DictReader(f))
            self.assertEqual(len(rows), 31)
            for row in rows:
                h = Dec(row['min_gap'])
                for key, sign in [('s_lower', 1), ('s_upper', -1)]:
                    s = Dec(row[key])
                    values = []
                    for label in [row['before'], row['after']]:
                        t = data(float(h), float(s), label)[1]
                        x = points(label, h, None if t is None else Dec(str(t)))
                        values.append(energy(x, s))
                    self.assertGreater(sign*(values[1]-values[0]), 0, row)

    def test_signed_block_amplitudes(self):
        # Negative high-mode amplitudes are possible for larger gaps.
        H, S = gap_cover.H, gap_cover.S
        for percent in [0, 1, 3, 5, 6]:
            h = percent*H//100
            for b in range(1, 7):
                for n, (raw, _) in enumerate(gap_cover.amplitudes(b, h, h), 1):
                    t = math.tau*n*h/H
                    value = sum((-1)**k*complex(math.cos(x), math.sin(x))
                                for k in range(b) for x in [t*(k-(b-1)/2)])
                    if b % 2 == 0:
                        value *= 1j
                    self.assertAlmostEqual(value.imag, 0, places=12)
                    self.assertAlmostEqual(value.real, sum(raw)/(2*S), places=12)


if __name__ == '__main__':
    unittest.main()
