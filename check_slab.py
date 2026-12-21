"""Interval certificate for one Fourier and panel discretization of a 3D slab.

Run with Python and python-flint. Only real frequencies enter these computations.
The complex arithmetic encloses outgoing waves even at those real frequencies.
"""
from flint import acb, acb_mat, arb, ctx
from itertools import product

ctx.prec = 144
pi = arb.pi()
imag = acb(0, 1)
m = 4
n = 4
h = arb(1)/n
width = arb("0.82")
half = width/2
indices = [[arb("3.1"), arb("3.4")], [arb("5.2"), arb("3.2")]]
center = arb("1.187028")
radius = arb("0.000060")
step = arb("0.000001")
outer = arb("0.4")
bound = arb(4)
assert center+outer < arb("1.62")
assert arb("1.62")*arb("0.8").exp() < bound
assert arb("1.62")**2/((2*pi/3)**2-arb("1.62")**2) < bound

# The entries are 1 for a sine, 0 for a cosine. The z component is odd in z.
parity = [(1, 1), (0, 0), (0, 1)]
basis = [(i, a, b, j) for i, (ox, oy) in enumerate(parity)
         for a in range(ox, m+1) for b in range(oy, m+1) for j in range(n)]
size = len(basis)
assert size == 244
identity = acb_mat(size, size)
for i in range(size):
    identity[i,i] = 1


def pair_integrals(odd, left, right):
    def harmonic(q):
        if not q:
            return (right-left)/3
        return ((2*q*right/3).sin_pi()-(2*q*left/3).sin_pi())/(2*q*pi)

    return {(a,b): (harmonic(a-b)+(-1)**odd*harmonic(a+b))
            / arb((2 if a==0 else 1)*(2 if b==0 else 1)).sqrt()
            for a,b in product(range(odd,m+1), repeat=2)}


def cell(x,y,w,grain,component=None):
    # One horizontal rectangle, including both mirror panels in z.
    mat = acb_mat(size,size)
    first = 1 if grain else 0
    for i,(ox,oy) in enumerate(parity):
        if component is not None and i != component:
            continue
        X = pair_integrals(ox,x-w/2,x+w/2)
        Y = pair_integrals(oy,y-w/2,y+w/2)
        for s,(u,a,b,j) in enumerate(basis):
            if u != i or j < first:
                continue
            for t,(v,c,d,l) in enumerate(basis):
                if v == i and l == j:
                    mat[s,t] = X[a,c]*Y[b,d]
    return mat


def kernel(k):
    D = acb_mat(size,size)
    for a,b in product(range(m+1),repeat=2):
        q = [2*pi*a/3,-2*pi*b/3]
        Q = q[0]**2+q[1]**2
        s = -(Q-k*k).sqrt() if a or b else imag*k
        w = s*h
        t = w.exp()-1
        f = [-h*(t-w)/(s*w*w)] + [
            -h*((i-1)*w).exp()*(t/w)**2/(2*s) for i in range(1,2*n)]
        block = [(p,i,j) for p,(i,x,y,j) in enumerate(basis) if x==a and y==b]
        for (p,i,j),(r,l,o) in product(block,repeat=2):
            A, C = f[abs(j-o)],f[j+o+1]
            if i<2 and l<2:
                entry = ((k*k if i==l else 0)-q[i]*q[l])*(A+C)
            elif i==2 and l==2:
                entry = Q*(A-C)-int(j==o)
            else:
                sign = int(j>o)-int(j<o)
                entry = q[min(i,l)]*s*((sign if i==2 else -sign)*A+C)
            D[p,r] = entry
    return D


def adj(A):
    return A.conjugate().transpose()


def norm(A):
    return sum(abs(z)**2 for z in A.entries()).sqrt()


def energy_norm(A):
    Y = H*A
    return sum((z.conjugate()*v).real for z,v in zip(A.entries(),Y.entries())).sqrt()


chi = acb_mat(size,size)
for i,j in product(range(2),repeat=2):
    chi += cell(i,j,width,True)*((indices[i][j]**2-1)*2**(i+j))
H = identity + chi
src = acb_mat(size,1)
for p,(i,a,b,j) in enumerate(basis):
    if (i,a,b)==(1,0,0):
        src[p,0] = 1
R = (identity-kernel(center)*chi).inv()
field = R*(adj(R)*(H*(R*src)))
u = field/energy_norm(field)
ell = adj(u)*H*R
V = R-u*ell
Y = ((kernel(center+step)-kernel(center-step))/(2*step))*chi
slope = (ell*Y*u)[0,0]
q, p = radius/outer, step/outer
tau = (indices[1][0]**2-1)*bound*(q**2/(1-q)+q*p**2/(1-p**2))
eta = radius*energy_norm(V*Y)+tau*energy_norm(V)
error = tau*norm(ell)+(radius*norm(ell*Y)+tau*norm(ell))*eta/(1-eta)
print("dimension, projected remainder, scalar error",size,eta,error)
assert eta < arb("0.0032")
assert error < arb("0.21")
assert abs(slope)*radius > 1+error
shift = 1/slope
spread = error/abs(slope)
print("pole disk",center+shift,"radius",spread)
assert shift.imag+spread < 0
assert (center+shift.real-spread)/(-2*(shift.imag-spread)) > 17500


def fraction(x,y,material,component=None):
    return (adj(u)*(cell(x,y,arb(1),False,component)
            +cell(x,y,width,True,component)*(material**2-1))*u)[0,0].real


middle = fraction(0,0,indices[0][0])
bright = fraction(1,0,indices[1][0])
bright_x = fraction(1,0,indices[1][0],0)
bright_y = fraction(1,0,indices[1][0],1)
print("central column, one bright column, x and y fractions",middle,bright,bright_x,bright_y)
assert middle+eta < arb("0.024")
assert bright-eta > arb("0.242")
assert bright_x-eta > arb("0.127")
assert bright_y-eta > arb("0.112")
assert (adj(u)*H*u)[0,0].real.contains(1)


def mode_integral(a,odd,left,right):
    if a == 0:
        return (right-left)/arb(3).sqrt()
    def primitive(x):
        p = 2*a*x/3
        return (-p.cos_pi() if odd else p.sin_pi())*arb("1.5").sqrt()/(pi*a)
    return primitive(right)-primitive(left)


odd_fraction = arb(0)
for i in range(2):
    total = acb(0)
    for p,(l,a,b,j) in enumerate(basis):
        if l!=i or j==0:
            continue
        val = u[p,0]*(h/2).sqrt()
        for axis,(mid,k) in enumerate(((arb(1),a),(arb(0),b))):
            val *= (mode_integral(k,parity[i][axis],mid,mid+half)
                    +(-1 if axis!=i else 1)*mode_integral(k,parity[i][axis],mid-half,mid))
        total += val
    odd_fraction += 4*indices[1][0]**2*abs(total)**2/(width**2*arb("0.75"))
print("odd intra-grain contribution of four grains",odd_fraction)
assert odd_fraction-eta > arb("0.359")
print("All enclosure tests passed for the finite discretization.")
