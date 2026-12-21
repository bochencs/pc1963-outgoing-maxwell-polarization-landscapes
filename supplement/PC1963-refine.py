"""Arb exclusion test for a refined tangent cutoff.

For the (m,n)=(5,4) finite projection, bound the preconditioned perturbation
norm throughout |k-1.187028| <= 0.000060. This is the same disk in which the
(4,4) example has a simple pole. The two results do not certify a continuum pole.

Use exact z-panel jumps as point masses in the divergence weak form
  D = k^2 <f,Gg> - <div f,G div g>.
"""
from itertools import product
from flint import arb, acb, acb_mat, ctx

ctx.prec = 112
pi = arb.pi()
k0 = arb("1.187028")
cutoff, panels = 5, 4
parity = [(1,1), (0,0), (0,1)]
h = arb(1)/panels
index = [[arb("3.1"), arb("3.4")], [arb("5.2"), arb("3.2")]]
basis = [(i,a,b,j) for i,(sx,sy) in enumerate(parity)
         for a in range(sx,cutoff+1) for b in range(sy,cutoff+1)
         for j in range(panels)]
size = len(basis)
assert size == 364

def overlap(odd,a,b,x):
    # Horizontal cosine or sine overlaps on [x-.41, x+.41].
    def integral(freq):
        if freq == 0:
            return arb(".82")
        return (2*freq*x*arb(1)/3).cos_pi() * (arb(".82")*freq/3).sin_pi()*3/(freq*pi)
    return (integral(a-b) + (-1)**odd*integral(a+b))/(3*arb((1+(a==0))*(1+(b==0))).sqrt())

integrals = {(o,a,b,x): overlap(o,a,b,x)
             for o in [0,1] for a,b in product(range(o,cutoff+1),repeat=2)
             for x in [-1,0,1]}
I = acb_mat(size,size)
contrast = acb_mat(size,size)
for p,(i,a,b,j) in enumerate(basis):
    I[p,p] = 1
    if j < panels//4:
        continue
    for r,(l,c,d,t) in enumerate(basis):
        if i != l or j != t:
            continue
        sx,sy = parity[i]
        contrast[p,r] = sum(integrals[sx,a,c,x]*integrals[sy,b,d,y]*
                            (index[abs(x)][abs(y)]**2-1)
                            for x,y in product([-1,0,1],repeat=2))

def weak_form(k):
    out = acb_mat(size,size)
    for a,b in product(range(cutoff+1),repeat=2):
        freq = [2*pi*a/3, -2*pi*b/3,arb(0)]
        s = -acb(freq[0]**2+freq[1]**2-k*k).sqrt() if a or b else acb(0,k)
        exps = [(s*h*d).exp() for d in range(2*panels+1)]
        diff = exps[1]-1
        # Scalar Green's function integrated against pairs of panel interiors
        # (uu), one panel interior and one face (ud), or two faces (dd).
        uu = [-(diff-s*h)/s**3]+[-exps[d-1]*diff**2/(2*s**3) for d in range(1,2*panels)]
        ud = [-v*diff/(2*s**2) for v in exps]
        dd = [-v/(2*s) for v in exps]
        block = [(p,i,j) for p,(i,x,y,j) in enumerate(basis) if a==x and b==y]
        def form(i,l,j,t):
            vec = k*k*uu[abs(j-t)] if i==l else 0
            if i != 2 and l != 2:
                div = freq[i]*freq[l]*uu[abs(j-t)]
            elif i == l:
                div = 2*dd[abs(j-t)] - dd[abs(j-t+1)] - dd[abs(j-t-1)]
            else:
                p,f = (j,t) if i!=2 else (t,j)
                div = freq[min(i,l)]*(ud[min(abs(p-f),abs(p+1-f))] -
                                       ud[min(abs(p-f-1),abs(p-f))])
            return vec-div
        for (p,i,j),(r,l,t) in product(block,repeat=2):
            entry = acb(0)
            for j1, sign1 in [(panels+j,1), (panels-j-1,(-1)**(i==2))]:
                for t1, sign2 in [(panels+t,1),(panels-t-1,(-1)**(l==2))]:
                    entry += sign1*sign2*form(i,l,j1,t1)
            out[p,r] = entry/(2*h)
    return out

def frobenius(A):
    return sum(abs(v)**2 for v in A.entries()).sqrt()

# The full-line high tangential orders and the zero order on the compressed
# height-2 box give the same Cauchy bound on D as for the original projection.
outer, radius, step = arb(".4"), arb(".00006"), arb(".000001")
assert k0+outer < arb("1.62")
assert arb("1.62")*arb(".8").exp()<4
assert arb("1.62")**2/((2*pi/3)**2-arb("1.62")**2)<4
R = (I-weak_form(k0)*contrast).inv()
Y = ((weak_form(k0+step)-weak_form(k0-step))/(2*step))*contrast
q,p = radius/outer,step/outer
tail = 4*(index[1][0]**2-1)*(q*q/(1-q) + q*p*p/(1-p*p))
change = radius*frobenius(R*Y) + tail*frobenius(R)
print("dimension, inverse Frobenius norm, disk perturbation upper bound",
      size,frobenius(R),change)
assert change < 1
print("No pole in the closed disk for the (5,4) discrete system.")
