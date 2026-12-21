"""A continuum Maxwell check. Only rational polynomials and scalar balls are used."""
from math import comb, factorial
from flint import fmpq as Q, fmpq_poly as Poly, arb, acb, ctx

ctx.prec = 144
z = Poly([0, 1])
order = 10


def integral(f, left, right):
    F = f.integral()
    return F(right) - F(left)


def apply_coefficient(j, u, intervals):
    """Return A_j u and ||A_j||_HS^2 exactly, split at the kernel diagonal."""
    terms = {i: Q(comb(j + 1, i), factorial(j + 1)) for i in range(1, j + 2, 2)}
    output = [Poly(), Poly()]
    hs_squared = Q(0)
    for h, (left, right) in enumerate(intervals):
        for i, a in terms.items():
            d = j + 1 - i
            F = (z**i * u[h]).integral()
            G = (z**d * u[h]).integral()
            before = F - F(left)
            after = G(right) - G
            if h == 1:
                before += integral(z**i * u[0], *intervals[0])
            else:
                after += integral(z**d * u[1], *intervals[1])
            output[h] += a * (z**d * before + z**i * after)
            for r, a2 in terms.items():
                V = (z**(i + r)).integral()
                inner = V - V(left)
                if h == 1:
                    inner += integral(z**(i + r), *intervals[0])
                hs_squared += 2 * a * a2 * integral(z**(d + j + 1 - r) * inner, left, right)
    return output, hs_squared


def moments(full):
    """Use L^2 z as a real source profile, normalized only after integration."""
    t, b = (Q(1, 2), Q(1, 2)) if full else (Q(11, 75), Q(53, 75))
    intervals = [(Q(0), t), (b, Q(1))]

    def dot(f, g):
        return sum(integral(x * y, *r) for x, y, r in zip(f, g, intervals))

    u = [z, z]
    for _ in range(2):
        u, _ = apply_coefficient(0, u, intervals)
    norm = dot(u, u)
    center = integral(u[0]**2, Q(0), Q(1, 4) if full else t) / norm
    peak_squared = u[1](1)**2 / norm
    if full:
        assert u[0] == u[1]
        overlap = integral(u[0] * u[1](1 - z), Q(0), Q(1)) / norm
        odd = (1 - overlap) / 2
    else:
        odd = Q(0)
    a, x, y = [], [], []
    for j in range(order + 1):
        v, hs = apply_coefficient(j, u, intervals)
        scalar = dot(v, u) / norm
        off = dot(v, v) / norm - scalar**2
        complement = hs - scalar**2 - 2 * off
        a.append(arb(scalar))
        x.append(arb(off).sqrt())
        y.append(arb(complement).sqrt())
    return tuple(map(arb, (t, b, center, peak_squared, odd))), a, x, y


def certificate(data, index, shrink, full):
    (t, b, center, peak_squared, odd), a, x, y = data
    H = t + 1 - b
    Z = (t**3 + 1 - b**3) / 3
    area = ((b - t) * t**3 + (1 - b) * (b**3 - t**3)) / 3
    N, sigma = arb(index), arb(shrink)
    m = N**2 - 1
    if full:
        k0, d, eta = arb("1.571") / N, arb("1.5") / N**2, 1 / N**2
    else:
        k0, d, eta = arb("2.05") / N, arb("2.8") / N**2, arb("1.9") / N**2
    z0 = acb(k0, -eta)
    lost = (2 + H * peak_squared) * sigma
    r = (lost / (1 - lost)).sqrt()
    beta = (m * sigma).sqrt() / (1 - lost)
    assert 0 < lost < 1 and 0 < eta < d < k0

    def bounds(K):
        pi2 = arb.pi()**2
        assert N * K < arb.pi()
        dh = m * K**2 / (9 * pi2 - K**2)
        tail = m * H * K**2 * (((2 * K).exp() - 1) / (2 * K)
                               - sum((2 * K)**j / factorial(j + 1) for j in range(order + 1)))
        X = tail + m * K**2 * sum(v * K**j for j, v in enumerate(x))
        Y = tail + m * K**2 * sum(v * K**j for j, v in enumerate(y))
        D = (dh + Y + abs(dh - Y)) / 2
        assert 0 < tail and 0 < D < 1
        rho = (((X + Y * r)**2 / (1 - Y)) + (dh * r)**2 / (1 - dh)).sqrt()
        Delta = (rho**2 + beta**2).sqrt()
        error = tail + 2 * X * r + (1 + D) * r**2 + beta**2 + Delta**2
        angle = (r**2 + (rho + Delta)**2 / (4 * (1 - D))).sqrt()
        charge = (beta + Delta) / 2
        return error, angle, charge, dh

    # The real disk has one zero by comparison with (k-z0) times a polynomial.
    coeff = [acb(1), acb(0)] + [-m * v * acb(0, 1)**j for j, v in enumerate(a)]
    h = []
    rem = coeff[-1]
    for v in reversed(coeff[:-1]):
        h.append(rem)
        rem = v + z0 * rem
    h = h[::-1]
    translated = [sum(h[l] * comb(l, j) * k0**(l - j) for l in range(j, len(h)))
                  for j in range(len(h))]
    floor = abs(translated[0]) - sum(abs(v) * d**j for j, v in enumerate(translated[1:], 1))
    error, _, _, _ = bounds(k0 + d)
    assert floor > 0 and abs(rem) + error < (d - eta) * floor
    radius = (abs(rem) + error) / floor
    for _ in range(2):
        new_error, _, _, _ = bounds(abs(z0) + radius)
        radius = (abs(rem) + new_error) / floor
    assert radius < eta
    K = abs(z0) + radius
    _, angle, charge, dh = bounds(K)
    quality = (k0 - radius) / (2 * (eta + radius))
    # Include all vacuum portions, both thin cuts and the two large gaps.
    dynamic = m * K * K.sinh() * (eta + radius).exp()
    high = dh * angle + m.sqrt() * charge
    leakage = (dynamic * (area + 3 * sigma * H * Z).sqrt() + high) / N
    inside = (dynamic * (3 * sigma * H * Z).sqrt() + high) / N
    upper = (center.sqrt() + angle)**2 + inside**2
    lower = (1 - upper - leakage**2) / 2
    y_fraction = 1 / ((1 + angle**2) * (1 + leakage**2))
    variation = angle + leakage**2
    odd_lower = (odd.sqrt() - angle)**2 * y_fraction if full else arb(0)
    if full:
        assert odd.sqrt() > angle
    return upper, lower, quality, y_fraction, variation, odd_lower, radius


if __name__ == "__main__":
    # Index, maximum shrinkage, central upper, outer lower, quality lower,
    # y-polarization lower, variation upper, odd energy lower (two layers only).
    rows = [
        (False, "3.4", "1e-4", ".032", ".399", "1.28", ".847", ".259", None),
        (False, "5", "1e-3", ".070", ".401", "1.88", ".873", ".249", None),
        (False, "5", "1e-4", ".021", ".460", "2.21", ".942", ".111", None),
        (False, "10", "1e-5", ".012", ".487", "4.95", ".986", ".038", None),
        (False, "25", "1e-5", ".021", ".483", "11", ".985", ".056", None),
        (False, "200", "1e-8", ".008", ".495", "95", ".999", ".012", None),
        (False, "1024", "1e-10", ".007", ".496", "426", ".999", ".006", None),
        (True, "3.4", "1e-4", ".068", ".463", "2.44", ".986", ".099", ".109"),
        (True, "5", "1e-3", ".119", ".425", "2.91", ".951", ".169", ".079"),
        (True, "5", "1e-4", ".055", ".470", "3.68", ".991", ".071", ".128"),
        (True, "10", "1e-5", ".038", ".480", "7.62", ".997", ".034", ".155"),
        (True, "25", "1e-5", ".049", ".472", "15", ".991", ".055", ".142"),
        (True, "200", "1e-8", ".030", ".485", "134", ".999", ".013", ".172"),
        (True, "1024", "1e-10", ".027", ".486", "583", ".999", ".007", ".177"),
    ]
    geometry = {full: moments(full) for full in (False, True)}
    for full, N, sigma, center, outer, Q_min, polarization, TV, odd_min in rows:
        result = certificate(geometry[full], N, sigma, full)
        upper, lower, quality, y_fraction, variation, odd, radius = result
        assert upper < arb(center) and lower > arb(outer)
        assert quality > arb(Q_min) and y_fraction > arb(polarization)
        assert variation < arb(TV)
        if full:
            assert odd > arb(odd_min)
        print("grains, index, maximum shrinkage", 18 if full else 27, N, sigma)
        print("center, outer, quality, y, TV, odd, radius")
        print(*result)

