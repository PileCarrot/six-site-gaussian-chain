"""Sample the phase boundaries. Floating-point guesses only propose brackets.
The saved CSV requires independent outward-rounded endpoint tests. Run from root.
"""
import csv
from math import cos, sin, exp, pi, tau
from fractions import Fraction
from pathlib import Path

T1 = (0.05627897709342176, 20.99059899778593)
T2 = (0.05731881695127893, 20.853407338668372)
SAMPLES = ['0.001', '0.01', '0.02', '0.03', '0.04', '0.05', '0.055',
           '0.056', '0.0563', '0.0565', '0.057', '0.0573', '0.0574',
           '0.0575', '0.058', '0.059', '0.06']


def path(h):
    if h < T1[0]:
        return 'AB'
    if h < T2[0]:
        return 'ACB'
    return 'ADCB'


def data(h, s, label):
    """Approximate Q and, for B and C, the free singleton coordinate."""
    q = exp(-pi*pi/s)
    eta = tau*h
    modes = [(n, q**(n*n-1), cos(n*eta)) for n in range(1, 10)]
    if label == 'A':
        return 2*sum(w*(2*c-1)**2 for n, w, c in modes if n % 2), None
    if label == 'D':
        return sum(w*(1-2*c+2*cos(2*n*eta)-(-1)**n)**2
                   for n, w, c in modes)/2, None
    if label == 'B':
        x = tau*(.25 - 2.5*h*h)
        modes = [(n, w, 2*c-1+(-1)**n) for n, w, c in modes]
    else:
        assert label == 'C'
        x = tau*.339
        modes = [(n, w, -4*c*sin(n*eta/2)) for n, w, c in modes]
    for _ in range(12):
        total = first = second = 0.
        for n, w, base in modes:
            if label == 'B':
                y, dy = -2*cos(n*x), 2*n*sin(n*x)
            else:
                y, dy = 2*sin(n*x), 2*n*cos(n*x)
            v = y + base
            total += w*v*v
            first += w*v*dy
            second += w*(dy*dy-n*n*v*y)
        if abs(first) < 1e-13:
            assert second < 0
            return total/2, x/tau
        x -= first/second
    raise ArithmeticError((label, h, s))


def crossing(h, pair):
    def diff(s):
        return data(h, s, pair[1])[0] - data(h, s, pair[0])[0]
    lo, hi = (20.647 if 'B' in pair else 20.303 if 'C' in pair else 9.), 22.
    assert diff(lo) < 0 < diff(hi), (h, pair)
    for _ in range(39):
        mid = (lo+hi)/2
        if diff(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def checked_rows():
    from gap_curve import H, I, fixed
    for arg in SAMPLES:
        h = float(arg)
        gaps = Fraction(arg)*H
        assert gaps.denominator == 1
        assert h < .05627897709 or .05627897710 < h < .05731881695 or h > .05731881696
        labels = path(h)
        last = 9.
        for pre, post in zip(labels, labels[1:]):
            mid = crossing(h, pre+post)
            lo, hi = (format(mid+d, '.10f') for d in (-1e-8, 1e-8))
            assert last < float(lo) < float(hi) < 22
            for s, winner in [(lo, pre), (hi, post)]:
                scores = dict(zip('ABCD', [I(0)] + fixed(int(gaps), s)))
                assert scores[winner] is not None
                for k, v in scores.items():
                    if v is not None and k != winner:
                        assert (scores[winner]-v).above(0), (arg, s, winner, k)
            last = float(hi)
            yield arg, pre, post, lo, hi


if __name__ == '__main__':
    rows = list(checked_rows())
    with Path('results/transitions.csv').open('w', newline='', encoding='utf-8') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(['min_gap', 'before', 'after', 's_lower', 's_upper'])
        writer.writerows(rows)
    print(len(rows), 'crossing brackets checked across', len(SAMPLES), 'gap values.')
