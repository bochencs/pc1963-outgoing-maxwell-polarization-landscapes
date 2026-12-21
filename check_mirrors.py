"""Scalar interval checks for the continuum index-three slab. No mode cutoff."""
from flint import arb, fmpq, ctx
ctx.prec = 144
ell = arb.pi() / 2
indices = [1, 3] * 3 + [3, 1] * 5 + [3]

# (u,u'/k) and its frequency derivative divided by ell, at k=1.
y, p = fmpq(0), fmpq(1)
dy, dp = fmpq(0), fmpq(0)
energy = fmpq(0)
for n in indices:
    assert y * p == 0 and y**2 + p**2 <= 27**2
    assert ell**2 * (dy**2 + dp**2) < 26000**2
    energy += (n * y)**2 + p**2
    s = 1 if n == 1 else -1
    dy, dp = s * (dp / n - n * y), -s * n * (dy + p)
    y, p = s * p / n, -s * n * y

assert (y, p, dy, dp) == (fmpq(-1, 27), 0, 0, fmpq(147521, 3))
assert energy == fmpq(147521, 81)
norm = (ell * energy / 2).sqrt()
slope = dp * ell
assert 37 < norm < 38 and slope > 77000

d = arb("6e-7")
K = 1 + d
theta = arb("2e-12")
L = len(indices) * ell
T = sum(indices) * ell
delta = 8 * K**2 / (16 - K**2)
assert delta < arb(".534")

transfer = 3**9 * (T * d).exp()
remainder = 3**9 * ((T * d).exp() - 1 - T * d)
motion = L.sqrt() * ((26000 + 27 * 3 * ell) * d + remainder)
feedback = 8 * K * L * transfer * 9 * theta
assert transfer < 19684 and remainder < arb(".000011")
assert motion < arb(".082") and feedback < arb(".000076")
Y = (38 + motion) / (1 - feedback)
assert Y < 39

residual = arb(2).sqrt() * (remainder + 8 * K * L.sqrt() * transfer * 9 * theta * Y)
assert residual < arb(".00081")
assert 1 / arb(27) + residual < d * slope
radius = residual / slope
halfwidth = 1 / (27 * slope)
quality = (1 - radius) / (2 * (halfwidth + radius))
assert halfwidth > radius and quality > 1000000

high = 8 * 9 * theta.sqrt() * Y / (1 - delta)
error = 3 * (motion + feedback * Y + high) + 2 * theta.sqrt() * 38
angle = error / norm
assert error < arb(".28") and angle < arb(".008")
A = arb(".008")
dark = ((10 / arb(energy)).sqrt() + A)**2
bright = 729 / arb(energy) - A
odd = (1 - theta) * 1458 / arb(energy) - A
assert dark < arb(".007") and bright > arb(".392")
assert odd > arb(".792") and 1 - A**2 > arb(".9999")

print("slope, norm, transfer bound, second-order tail", slope, norm, transfer, remainder)
print("motion, feedback, zero-order norm, determinant error", motion, feedback, Y, residual)
print("halfwidth, uncertainty, quality lower", halfwidth, radius, quality)
print("field error, angle sine", error, angle)
print("dark upper, each bright lower, odd lower", dark, bright, odd)


# Opposite-direction y radiation coefficients of one actual defect grain.
sinc_lower = 1 - (arb(3).sqrt() * arb.pi() / 8)**2 / 6
odd_amplitude = (27 * (1 - arb("1e-12")) * sinc_lower * 2 * arb(2).sqrt()
                 / (35 * (2 * arb.pi()).sqrt() * 38))
phase_error = (2 - 2 * (1 - A**2).sqrt()).sqrt()
assert (arb(3).sqrt() + 2) * arb.pi() / 8 < arb("1.5")
shift = arb("1.5") * d
amplitude_error = (phase_error + shift) * shift.exp()
assert odd_amplitude > arb(".02114") and phase_error < arb(".00801")
assert amplitude_error < arb(".00802") and odd_amplitude - amplitude_error > arb(".013")
print("single grain odd amplitude lower and error", odd_amplitude, amplitude_error)
