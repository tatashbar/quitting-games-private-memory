"""Python (Fraction) version of check_fourier_blocks.js, line by line: same constants, same exact
checks, same printed quantities. Usage: python3 check_fourier_blocks.py
Two-by-two Fourier blocks of the scaled singleton matrix for k = 2 at p = 1/100, F = 10^5,
zeta = 10^-7, g = 1, t = 6 (Lemma 6.2; t is gamma): it asserts that every entry of the inverse of the constant
block exceeds the absolute value of the corresponding entry of the inverse of the other block,
the signs and sizes of the two shooting determinants, and the paid scores."""
import json
from fractions import Fraction as Fr


def det(m):
    a, b, c, d = m
    return a * d - b * c


def inv(m):
    a, b, c, d = m
    D = det(m)
    return [d / D, -b / D, -c / D, a / D]


one, two = Fr(1), Fr(2)
p = Fr(1, 100); b = one - p; g = Fr(1); t = Fr(6); F = Fr(100000); z = Fr(1, 10**7); w = Fr(100)
y = one + z; y2 = y * y; y3 = y2 * y; a = one / (two * F); beta = one / y2; ss = two * z * beta
l = ((b * ss + b * beta * p * z * g) - z / F) / (p * z)
h = (beta * p * z * t + beta * b * ss) / ss
sy = [one - a, g - l, one - h, t]
an = [-(one + a), -(l + g), one + h, -t]
isy, ian = inv(sy), inv(an)
for i in range(4):
    assert isy[i] > abs(ian[i]), "positive inverse %d" % i
ds = two * z * ((one - z) / y3); db = -(two * z / y3); sr = ss / z; dr = ds / z
A1 = one / F; A2 = -(b * dr + b * p * g * db); A3 = (l + sr) + beta * p * g; A4 = -(b * beta * g)
C1 = -(beta * b * dr); C2 = h * dr - (p * t + b * sr) * db; C3 = Fr(0); C4 = beta * (sr - t)
sp = det([A1 + A2, A3 + A4, C1 + C2, C3 + C4]); ap = det([A1 - A2, A3 - A4, C1 - C2, C3 - C4])
assert -sp > 4 and ap > 800, "shooting derivative"
named = (one - a) + w * (one - h); anchor = (g - l) + w * t
assert -named > Fr(9, 10), "paid named solo"
assert F * g > l, "strong favorite"
assert -(F * named) > anchor / (two * g), "paid cap"
print(json.dumps({"l": float(l), "h": float(h), "inverse_dets": [float(det(sy)), float(det(an))],
                  "minimum_inverse_sign_reserve": float(min(isy[i] - abs(ian[i]) for i in range(4))),
                  "shooting_dets": [float(sp), float(ap)], "named_paid_score": float(named),
                  "anchor_score": float(anchor)}, indent=2))
