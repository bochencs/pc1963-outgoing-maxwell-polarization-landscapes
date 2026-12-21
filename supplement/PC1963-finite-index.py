"""Interval arithmetic for the three-layer continuous Maxwell calculation."""
from flint import arb, ctx

ctx.prec = 144
t = arb(11)/75
b = 1 - 2*t
length = 3*t
alpha = arb("2.04966723997333648387 +/- 0.00000000000000000001")
pi2 = arb.pi()**2


def residual(a):
    return ((a*t).tan() + a*(b-t))*((1-b)*a).tan() - 1


assert residual(alpha.lower()) < 0 < residual(alpha.upper())
A = (alpha*t).cos()/(alpha*(alpha*(1-b)).sin())
central_integral = (t/2 - (2*alpha*t).sin()/(4*alpha))/alpha**2
outer_integral = A**2*((1-b)/2 + (2*alpha*(1-b)).sin()/(4*alpha))
norm = (central_integral + outer_integral).sqrt()
central = central_integral/norm**2
peak = A/norm/arb(8).sqrt()
p = A/(norm*alpha**2)
z2 = (t**3 + 1-b**3)/3
q = (z2-p**2).sqrt()
c = alpha**4*p**2/2
lam = alpha**(-2)
ell = (t**2+1-b**2)/2-lam
odd_area = ((b-t)*t**3/3+(1-b)*(b**3-t**3)/3).sqrt()
assert p>0 and q>0 and ell>0


def power_sum(k):
    return k*((2*k).exp()-1)/2


def tail(k):
    return power_sum(k)-k**2-k**3


def certify(N, sigma):
    m = N*N-1
    # Upper bound for the square root of the volume removed from G.
    void = (24*length*sigma).sqrt()
    k = alpha/N
    radius = 2*c/N**2
    K = k+radius
    high_floor = 1-m*k**2/(pi2-k**2)
    # Two-by-two block estimates on the odd horizontal zero order.
    gamma = 2*c/(alpha*N)
    eps = m*lam*tail(k)
    low_c = 1/(1-m*k**2*ell-eps)
    cross = m*k**3*p*q + eps
    shift = (1+gamma)/N**2+eps+low_c*cross**2
    assert shift<gamma and K**2<pi2 and high_floor>0 and low_c>0
    r = 1/(gamma-shift)
    u = r*cross*low_c
    s = low_c + low_c*cross*u
    assert s < r
    op_R = r+u
    T = N*(1 + m*k**3*z2 + eps)
    # Coefficientwise majorants for the entire frequency disk.
    d2 = m*radius*(K+k)
    d3 = m*radius*(K**2+K*k+k**2)
    d4 = m*lam*(tail(K)-tail(k))
    h0 = m*radius**2*lam+2*radius/(alpha*N)+d3*p**2+d4
    h1 = d3*p*q+d4
    h2 = d2*ell+d3*q**2+d4
    a00 = r*(h0+2*shift)+u*h1
    a01 = r*h1+u*h2
    a10 = u*(2*gamma+h0)+s*h1
    a11 = u*h1+s*h2
    op_Q = 2+a00+a01+a10+a11
    G = d2*pi2/((pi2-K**2)*(pi2-k**2))
    # The full spatial normalization gives a factor 1/sqrt(8).
    stream = (length/8).sqrt()
    D = m*k**2*stream
    delta = m*(power_sum(K)-power_sum(k))*stream
    sup_Q = delta+D*op_Q
    eta = op_R*D*void*T
    t0 = (eta+(eta**2+4).sqrt())/2
    energy = T/N + (1/high_floor+(t0+eta)**2).sqrt()
    gap = void*((1+energy*T)*sup_Q + op_R*delta)
    high = G*(1/high_floor+energy/high_floor.sqrt())
    # Only the material mask couples the leading profile to high orders.
    c0 = gap + high*void*peak
    c1 = gap + high
    assert a11+c1 < 1
    angle = (a10+c0)/(1-a11-c1)
    error = a00+c0+(a01+c1)*angle
    # Recover the field outside G via the full-space longitudinal projection.
    leakage = (m*K**2*(2*K).exp()*odd_area
               +m*K**2/(pi2-K**2)*(angle+void*peak)
               +arb(m).sqrt()*(T*void*sup_Q + 2*G*(angle+void*peak)/high_floor.sqrt()))/N
    upper = (central.sqrt()+angle)**2
    lower = (1-upper-leakage**2)/2
    quality = (k-error*radius/2)/((1+error)*radius)
    response_error = void*(1+energy*T)*(1/arb(8).sqrt()+D*op_R*z2.sqrt())
    response = p/(gamma+shift)-u*q-response_error
    assert response > 0
    probe_angle = (u*p+s*q+response_error)/response
    total_variation = angle+probe_angle+leakage**2
    return angle, error, leakage, upper, lower, quality, probe_angle, total_variation


if __name__ == "__main__":
    tests = [(25, "1e-9", ".025", ".485", 8, ".109"),
             (60, "1e-10", ".0097", ".494", 26, ".033"),
             (200, "1e-11", ".0083", ".495", 100, ".022"),
             (1024, "1e-13", ".0070", ".496", 539, ".011")]
    for N, sigma, center_limit, outer_limit, Q, variation_limit in tests:
        angle, error, leakage, upper, lower, quality, probe, tv = certify(N, arb(sigma))
        assert angle < 1 and error < 1
        assert upper < arb(center_limit)
        assert lower > arb(outer_limit)
        assert quality > Q
        assert tv < arb(variation_limit)
        print("index, maximum shrinkage", N, sigma)
        print("angle sine, scalar error, exterior norm ratio", angle, error, leakage)
        print("central upper, outer lower, quality lower", upper, lower, quality)
        print("probe angle sine, total variation", probe, tv)
