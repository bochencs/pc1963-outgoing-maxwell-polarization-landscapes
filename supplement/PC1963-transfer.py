"""Enclose a continuous outgoing mode by one-dimensional transfer matrices."""
from flint import arb, acb, ctx
ctx.prec = 128
t = arb(11)/75
b = 1-2*t
length = b-t


def advance(wave, k, n, z):
    y, yp = wave
    q = n*k
    c, s = (q*z).cos(), (q*z).sin()
    return c*y+s*yp/q, -q*s*y+c*yp


def transfer(k, N, positive=False):
    y, yp, dy, dyp = 0, 1, 0, 0
    for n,z in ((N,t),(1,length),(N,2*t)):
        q = n*k
        if positive:
            c, s = (q*z).cosh(), (q*z).sinh()
            sign = 1
        else:
            c, s = (q*z).cos(), (q*z).sin()
            sign = -1
        dc, ds = sign*n*z*s,n*z*c
        dy, dyp = (c*dy+s*dyp/q + dc*y+(ds-s/k)*yp/q,
                   sign*q*s*dy+c*dyp + sign*q*(ds+s/k)*y+dc*yp)
        y, yp = c*y+s*yp/q, sign*q*s*y+c*yp
    l = 1 if positive else acb(0,-1)
    return y, yp+l*k*y, dyp+l*(y+k*dy)


def positive_step(y, yp, K, n, z):
    q = n*K
    c,s = (q*z).cosh(), (q*z).sinh()
    return c*y+s*yp/q, q*s*y+c*yp


def piece_norm(wave, k, n, z):
    # Interval evaluation over each whole subinterval, including both endpoints.
    total = arb(0)
    count = 256
    for j in range(count):
        loc = z*arb(2*j+1,1)/(2*count)
        y, _ = advance(wave,k,n,loc)
        total += abs(y)**2
    return (total*z/count).sqrt()


def norm_bounds(k, N, radius):
    """Bounds on the absolute L2 norms of initial and terminal solutions."""
    low = abs(k)
    high = low+radius
    data = [(N,t),(1,length),(N,2*t)]
    wave = (0,1)
    plus = minus = (0,1)
    result = []
    for n,z in data:
        next_plus = positive_step(*plus,high,n,z)
        next_minus = positive_step(*minus,low,n,z)
        diff = next_plus[0]-next_minus[0]
        norm = piece_norm(wave,k,n,z)
        result.append((norm.lower()-diff*z.sqrt(),norm.upper()+diff*z.sqrt()))
        wave = advance(wave,k,n,z)
        plus, minus = next_plus, next_minus
    # The terminal test is the homogeneous solution with v(1)=1, v'(1)=ik.
    wave = (1,-acb(0,1)*k)
    plus = 1,high
    minus = 1,low
    total = arb(0)
    for j_layer,(n,z) in enumerate(reversed(data)):
        next_plus = positive_step(*plus,high,n,z)
        next_minus = positive_step(*minus,low,n,z)
        if j_layer != 1:
            diff = next_plus[0]-next_minus[0]
            norm = piece_norm(wave,k,n,z)
            total += (norm.upper()+diff*z.sqrt())**2
        wave = advance(wave,k,n,z)
        plus, minus = next_plus, next_minus
    assert total > 0
    return result, total.sqrt()


def certify(N, cells, sigma, center, radius):
    m = N**2-1
    K = abs(center)+radius
    q = cells*arb.pi()
    delta = m*K**2/(q**2-K**2)
    # The two-dimensional square mask has equal x and y power spectra.
    theta = sigma*(2-sigma)
    assert 0 < theta < arb(1)/2 and sigma < 1 and N**2 >= 1+delta
    mu = theta**2 + (N**2+1+delta)*theta*(1-theta)/2
    g = m*K**2
    z = N*K
    u1, majorant, _ = transfer(K,N,True)
    _, at0, slope0 = transfer(abs(center),N,True)
    _, F, slope = transfer(center,N)
    Hc = t*(z*t).sinh()/z/arb(2).sqrt()
    H = (Hc**2 + 2*t**2*(u1**2+((2*z*t).sinh()/z)**2)).sqrt()
    Hv = (t*length).sqrt()*positive_step(*positive_step(0,1,K,N,t),K,1,length)[0]
    E = g*H*mu
    assert E<1 and delta<1 and 2*mu<1
    assert K*N < arb.pi() and center.imag+radius < 0
    ((l0,h0),(_,hv),(l1,h1)), test = norm_bounds(center,N,radius)
    assert l0>0 and l1>0
    low = (l0**2+l1**2).sqrt()
    high = (h0**2+h1**2).sqrt()
    # Compare the exact outgoing scalar equation with its linear part.
    first = abs(F)+majorant-at0-radius*slope0
    correction = g*test*mu*high/(1-E)
    gap = radius*abs(slope)-first-correction
    c = h0*(1+E)/low+g*Hc*mu
    v = hv*(1+E)/low+g*Hv*mu
    # The outer and central layers are separated by a fixed vacuum gap.
    nu = (q**2-K**2).sqrt()
    cross = arb(2).sqrt()*m*(2*q**2+K**2)/(4*nu**2)*(-nu*length).exp()
    coef = 1/(1-delta)+(1+delta)/N**2
    assert coef<2
    loss = cross**2*mu/(1-delta)*((1/(1-delta).sqrt()+coef.sqrt()/N)**2/(2-coef)+arb(1)/N**2)
    upper = (c**2+loss)/(1-2*mu)
    outside = (v**2+mu*(arb(m).sqrt()+delta/(1-delta).sqrt())**2)/(N**2*(1-2*mu))
    lower = (1-upper-outside)/2
    quality = (center.real-radius)/(-2*(center.imag-radius))
    polarization = (1-mu)**2/(1+outside*(1-2*mu))
    e = cross*(mu/(1-delta)).sqrt()
    p = mu.sqrt()*c+e/(1-delta).sqrt()
    local = (p+(p**2+4*e*theta.sqrt()*c).sqrt())/2
    odd_amplitude = l0*(1-E)/high-g*Hc*mu-mu.sqrt()*local-theta.sqrt()*e
    assert odd_amplitude > 0
    odd = odd_amplitude**2/(1+outside*(1-2*mu))
    return gap, upper, lower, quality, polarization, odd


if __name__ == "__main__":
    # N, cells per side, maximum horizontal shrinkage, complex center, radius.
    tests = [
        ("3.4", 3, ".004", ".574", "-.156", ".046"),
        ("4", 3, ".003", ".496", "-.116", ".024"),
        ("5", 3, ".002", ".401", "-.075", ".019"),
        ("8", 5, ".0005", ".254", "-.0296", ".01"),
        ("20", 5, ".0001", ".1024", "-.00475", ".003"),
        ("40", 7, ".00001", ".05121", "-.00119", ".0008"),
        ("200", 9, "1e-8", ".010248", "-.00004771", ".000003"),
        ("1024", 11, "1e-10", ".002001625", "-.00000182", ".00000015"),
    ]
    # Center upper, outer lower, Q lower, y lower, center odd lower.
    limits = [
        (".0094", ".425", "1.30", ".802", ".0029"),
        (".0091", ".439", "1.68", ".818", ".0030"),
        (".0095", ".448", "2.03", ".829", ".0027"),
        (".0076", ".472", "3.08", ".896", ".0042"),
        (".0079", ".473", "6.41", ".884", ".0038"),
        (".0066", ".488", "12.6", ".952", ".0050"),
        (".0059", ".496", "101", ".998", ".0057"),
        (".0059", ".497", "507", ".999", ".0057"),
    ]
    for row, targets in zip(tests, limits, strict=True):
        N, cells, sigma, real, imag, radius = row
        gap, upper, *lower = certify(arb(N), cells, arb(sigma), acb(real,imag), arb(radius))
        assert gap > 0
        assert upper < arb(targets[0])
        for bound, target in zip(lower,targets[1:],strict=True):
            assert bound > arb(target)
        print("N, cells per side, maximum shrinkage", N, cells, sigma)
        print("Rouche margin, center, outer, Q, y, odd in center")
        print(gap, upper, *lower)
