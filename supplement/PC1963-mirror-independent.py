"""Independent numerical check of the zero-cut limit, using outgoing waves at the top.

This tests the reference geometry. The positive-cut bounds require the operator
estimates and interval arithmetic in the article.
"""
from mpmath import mp

mp.dps = 42
ell = mp.pi / 2
indices = [1, 3] * 3 + [3, 1] * 5 + [3]


def backward(k):
    """Match counterpropagating plane waves from the outgoing vacuum to z=0."""
    right, left, outside = 1, 0, 1
    waves = []
    for n in reversed(indices):
        value = right + left
        slope = outside * (right - left) / mp.mpf(n)
        phase = mp.exp(mp.j * k * n * ell)
        right, left = (value + slope) / (2 * phase), (value - slope) * phase / 2
        waves.append((right, left))
        outside = n
    return waves[::-1]


def residual(k):
    return sum(backward(k)[0])


def field(k, waves, j, t):
    a, b = waves[j]
    phase = mp.exp(mp.j * k * indices[j] * t)
    return indices[j] * (a * phase + b / phase)


if __name__ == "__main__":
    B = mp.diff(residual, 1)
    assert abs(B - 147521 * mp.pi / 6) < mp.mpf("1e-34")
    assert abs(residual(1) - mp.j / 27) < mp.mpf("1e-34")
    pole = mp.findroot(residual, (1, 1 - mp.j * mp.mpf("0.0000006")))
    radius = abs(pole - 1 + mp.j / (27 * B))
    quality = -pole.real / (2 * pole.imag)
    assert radius < mp.mpf("1.041e-8") and quality > 1_000_000

    waves = backward(pole)
    energy = [
        mp.quad(lambda t: abs(field(pole, waves, j, t))**2, [0, ell])
        for j in range(len(indices))
    ]
    total = sum(energy)
    center = sum(energy[:2]) / total
    upper_defect = sum(energy[5:7]) / (2 * total)
    assert center < mp.mpf(".007") and upper_defect > mp.mpf(".392")

    def defect(z):
        if z < 0:
            return field(pole, waves, 5, z + ell)
        return field(pole, waves, 6, z)

    odd = mp.quad(lambda z: abs(defect(z) - defect(-z))**2, [0, ell]) / (2 * total)
    assert odd > mp.mpf(".792")
    horizontal = mp.quad(lambda x: mp.cos(pole * x * mp.sqrt(3) / 2), [-ell/2, ell/2])
    vertical = mp.quad(lambda z: defect(z) * mp.sin(pole * z / 2), [-ell, 0, ell])
    volume = 2 * ell**3
    amplitude = abs(horizontal * vertical) / mp.sqrt(2 * total * volume)
    assert amplitude > mp.mpf(".013")
    print("pole, distance to linear estimate, Q", pole, radius, quality)
    print("central, one defect, odd in both", center, upper_defect, odd)
    print("single-grain half-difference", amplitude)
