"""Floating cross-check of PC1963 using distributional divergences at all z faces.

This does not use the production kernel formulas. It does not certify a continuum
pole or bound errors introduced by either of the spatial projections.
"""
from itertools import product

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import solve, svdvals


gauss, weights = leggauss(26)
unit, wt = (gauss + 1) / 2, weights / 2
indices = np.array([[3.1, 3.4], [5.2, 3.2]])
parity = [(1, 1), (0, 0), (0, 1)]
center = 1.187028
pole_disk = 1.187027895736912 - 0.000027335027773j
disk_radius = 0.000005653922


def waves(x, odd, freq):
    phase = (2 * np.pi / 3) * x[:, None] * freq
    return (np.sin(phase) if odd else np.cos(phase)) * np.sqrt(np.where(freq, 2., 1.)/3)


def projected_contrast(cutoff, panels):
    assert panels % 4 == 0
    labels = [(i, a, b, z) for i, (ix, iy) in enumerate(parity)
              for a in range(ix, cutoff+1) for b in range(iy, cutoff+1)
              for z in range(panels)]
    contrast = np.zeros((len(labels), len(labels)))
    # Integrate all nine separate grain columns, without assuming symmetry.
    for i, (ix, iy) in enumerate(parity):
        basis = np.array([(a, b) for j,a,b,z in labels if j == i and z == 0])
        mat = np.zeros((len(basis), len(basis)))
        for x, y in product((-1, 0, 1), repeat=2):
            u = waves(x + .41*gauss, ix, basis[:,0])
            v = waves(y + .41*gauss, iy, basis[:,1])
            mat += (indices[abs(x),abs(y)]**2-1)*.41**2*(
                (u.T * weights) @ u)*((v.T * weights) @ v)
        for z in range(panels//4, panels):
            loc = [j for j,(c,_,_,r) in enumerate(labels) if c==i and r==z]
            contrast[np.ix_(loc,loc)] = mat
    return labels, contrast


def kernel(labels, panels, k):
    h = 1/panels
    edges = np.linspace(-1, 1, 2*panels+1)
    quad_pts = edges[:-1,None] + h*unit
    # Degrees of freedom for uniform cell densities followed by point masses.
    jumps = np.eye(2*panels+1)[:,:-1] - np.eye(2*panels+1)[:,1:]
    result = np.zeros((len(labels),len(labels)),complex)
    groups = {}
    for j,(i,a,b,r) in enumerate(labels):
        groups.setdefault((a,b),[]).append(j)
    for (a,b), loc in groups.items():
        freq = (2*np.pi/3)*np.array([a, -b])
        s = -np.sqrt(np.dot(freq, freq)-k*k+0j) if a or b else 1j*k
        def green(diff):
            return -np.exp(s*np.abs(diff))/(2*s)
        # Compute each integral by quadrature. Split the diagonal square at
        # the cusp. The off-diagonal entries depend only on integer distance.
        line = [2*h*h*np.dot(wt, (1-unit)*green(h*unit))]
        for dist in range(1,2*panels):
            line.append(h*h*wt @ green(h*(dist + unit[:,None] - unit)) @ wt)
        uu = np.array(line)[np.abs(np.subtract.outer(np.arange(2*panels),np.arange(2*panels)))]
        ud = green(quad_pts[:,None,:] - edges[None,:,None]) @ (h*wt)
        dd = green(np.subtract.outer(edges,edges))
        G = np.block([[uu,ud],[ud.T,dd]])
        comp = np.array([labels[j][0] for j in loc])
        shapes = np.zeros((2*panels,len(loc)))
        for col,j in enumerate(loc):
            i,_,_,r = labels[j]
            shapes[panels+r,col] = 1
            shapes[panels-r-1,col] = -1 if i==2 else 1
        shapes /= np.sqrt(2*h)
        divergence = np.vstack([shapes*np.r_[freq,0.][comp], jumps @ (shapes*(comp==2))])
        vector = (shapes.T @ uu @ shapes) * (comp[:,None]==comp)
        result[np.ix_(loc,loc)] = k*k*vector - divergence.T @ G @ divergence
    return result


def check(cutoff, panels):
    labels, contrast = projected_contrast(cutoff, panels)
    identity = np.eye(len(labels))
    def system(k):
        return identity - kernel(labels,panels,k) @ contrast
    matrix = system(pole_disk)
    smallest = svdvals(matrix)[-1]
    print("cutoffs, dimension, s_min at old disk center", cutoff, panels, len(labels), smallest)
    if (cutoff, panels) == (7,8):
        test = 1.21484151264052 - .00003938043206768403j
        sm = svdvals(system(test))[-1]
        print("s_min at refined pole estimate",sm)
        assert sm < 1e-11
    if cutoff == panels == 4:
        real_system = system(center)
        src = np.array([float((i,a,b)==(1,0,0)) for i,a,b,_ in labels])
        H = identity + contrast
        u = solve(real_system, solve(real_system.conj().T, H@solve(real_system, src)))
        u /= np.sqrt(np.vdot(u,H@u).real)
        # Border the system by a fixed left and right normalization.
        test = real_system@u
        row = u.conj()@H
        def residual(k):
            bordered = np.block([[system(k),test[:,None]],[row[None,:],np.zeros((1,1))]])
            sol = solve(bordered,np.r_[np.zeros(len(labels)),1])
            return sol[-1], sol[:-1]
        k = pole_disk
        for _ in range(3):
            slope = (residual(k+1e-6)[0]-residual(k-1e-6)[0])/2e-6
            k -= residual(k)[0]/slope
        e = residual(k)[1]
        e /= np.sqrt(np.vdot(e,H@e).real)
        eta = np.sqrt(max(0.,1-abs(row@e)**2))
        print("pole, Q, residual, H-angle sine", k, k.real/(-2*k.imag), np.linalg.norm(system(k)@e), eta)
        assert abs(k-pole_disk) < disk_radius and eta < .0032
        def integrated(x,y,width,grain,component):
            value = 0.
            for i, (ix,iy) in enumerate(parity):
                if component is not None and i!=component:
                    continue
                for r in range(int(grain),panels):
                    loc = [j for j,(c,_,_,t) in enumerate(labels) if c==i and r==t]
                    X = waves(x+gauss*width/2,ix,np.array([labels[j][1] for j in loc]))
                    Y = waves(y+gauss*width/2,iy,np.array([labels[j][2] for j in loc]))
                    field = (X*e[loc])@Y.T
                    value += (width/2)**2*weights@(abs(field)**2)@weights
            return value
        def column(x,y,component=None):
            return (integrated(x,y,1,False,component) +
                    (indices[x,y]**2-1)*integrated(x,y,.82,True,component))
        odd = 0.
        for i,(ix,iy) in enumerate(parity[:2]):
            value = 0j
            for sx,sy in product((-1,1),repeat=2):
                for j,(c,a,b,r) in enumerate(labels):
                    if c!=i or r==0:
                        continue
                    X = waves(1+.41*sx*unit,ix,np.array([a]))[:,0]
                    Y = waves(.41*sy*unit,iy,np.array([b]))[:,0]
                    value += (sy,sx)[i]*.41**2*(wt@X)*(wt@Y)*e[j]/np.sqrt(2*panels)
            odd += 4*indices[1,0]**2*abs(value)**2/(.82**2*.75)
        parts = [column(0,0), column(1,0), column(1,0,0), column(1,0,1), odd]
        print("actual pole fractions", parts)
        assert parts[0]<.024 and np.all(np.array(parts[1:])>[.242,.127,.112,.1])


if __name__ == "__main__":
    for sizes in [(4,4), (5,4), (4,8), (6,8), (7,8)]:
        check(*sizes)
