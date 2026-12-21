"""Real-frequency predictions for the two finite slab projections in the paper.

The plotted field uses no complex-frequency solve. The horizontal maps sample
the exact z integrals of the predicted densities at pixel centers.
"""
import numpy as np
from numpy import pi
from scipy.linalg import block_diag, lu_factor, lu_solve
from matplotlib import pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.patches import Rectangle

parity = [(1, 1), (0, 0), (0, 1)]
indices = np.array([[3.1,3.4],[5.2,3.2]])
width = .82


def overlap(v, odd, center, side):
    def integral(q):
        return side/3*np.cos((2*pi*center/3)*q)*np.sinc((side/3)*q)
    a = np.where(v==0, np.sqrt(.5), 1.)
    return np.outer(a,a)*(integral(v[:,None]-v)+(-1)**odd*integral(v[:,None]+v))


def forecast(m, n, k):
    bases = [(np.arange(ox,m+1), np.arange(oy,m+1)) for ox,oy in parity]
    material = []
    start = 0
    lists = {}
    source = []
    for i,(x,y) in enumerate(bases):
        rows = np.zeros((len(x)*len(y),)*2)
        for a,b in np.ndindex((2,2)):
            rows += 2**(a+b)*(indices[a,b]**2-1)*np.kron(
                overlap(x,parity[i][0],a,width),overlap(y,parity[i][1],b,width))
        material.append(np.kron(rows, np.diag(np.arange(n)>=n//4)))
        for a in x:
            for b in y:
                lists.setdefault((a,b),[]).append((i,start+np.arange(n)))
                source.extend([int(i==1 and a==b==0)]*n)
                start += n
    chi = block_diag(*material)
    D = np.zeros((start,start),complex)
    j = np.arange(n)
    diff = j[:,None]-j
    h = 1/n
    for (a,b),entries in lists.items():
        q = (2*pi/3)*np.array([a,-b])
        s = -np.sqrt(q@q-k*k) if a or b else 1j*k
        w = s*h
        f = -h/(2*s)*(np.expm1(w)/w)**2*np.exp(w*(np.arange(2*n)-1))
        f[0] = -h*(np.expm1(w)-w)/(s*w*w)
        A = f[abs(diff)]
        C = f[j[:,None]+j+1]
        for i,rows in entries:
            for l,cols in entries:
                if i<2 and l<2:
                    block = (k*k*(i==l)-q[i]*q[l])*(A+C)
                elif i==l==2:
                    block = (q@q)*(A-C)-np.eye(n)
                else:
                    block = q[min(i,l)]*s*(np.sign(diff)*(1 if i==2 else -1)*A+C)
                D[np.ix_(rows,cols)] = block
    H = np.eye(start)+chi
    lu = lu_factor(np.eye(start)-D@chi)
    u = lu_solve(lu,lu_solve(lu,H@lu_solve(lu,np.array(source)),trans=2))
    u /= np.sqrt(np.vdot(u,H@u).real)
    g = -1.5+(np.arange(450)+.5)/150
    nearest = np.rint(g).astype(int)
    inside = abs(g-nearest)<width/2
    dielectric = np.where(inside[:,None]&inside,
                 indices[abs(nearest)[:,None],abs(nearest)]**2,1)

    density = []
    fractions = np.zeros((3,3))
    def waves(freq, odd):
        phase = (2*pi/3)*g[:,None]*freq
        return (np.sin(phase) if odd else np.cos(phase))*np.sqrt(np.where(freq,2.,1.)/3)
    for i,(x,y) in enumerate(bases):
        ox,oy = parity[i]
        X,Y = waves(x,ox),waves(y,oy)
        size = len(x)*len(y)*n
        coeff = u[:size].reshape(len(x),len(y),n)
        u = u[size:]
        grid = np.zeros_like(dielectric)
        for t in range(n):
            voxel = abs(X@coeff[:,:,t]@Y.T)**2
            grid += voxel*dielectric if t>=n//4 else voxel
            for a in range(3):
                x0 = a-1
                for side,weight in ((1,1),(width,indices[abs(x0),0]**2-1 if t>=n//4 else 0)):
                    M = overlap(x,ox,x0,side)@coeff[:,:,t]@overlap(y,oy,0,side)
                    fractions[a,i] += weight*np.vdot(coeff[:,:,t],M).real
        density.append(grid.T)
    print("resolution, real frequency",m,n,k)
    print("columns in x order, subdivisions by polarization",fractions)
    print("total column fractions",fractions.sum(axis=1))
    assert fractions[1].sum()<.024 and fractions[0].sum()>.242
    return np.array(density)


if __name__ == "__main__":
    cases = [(4,4,1.187028),(7,8,1.214842)]
    figure,axes = plt.subplots(2,3,figsize=(8,5.15),constrained_layout=True)
    for r,(m,n,k) in enumerate(cases):
        maps = forecast(m,n,k)
        for col,data in enumerate([maps.sum(axis=0),maps[0],maps[1]]):
            ax = axes[r,col]
            im = ax.imshow(data,origin="lower",extent=(-1.5,1.5,-1.5,1.5),
                           cmap="magma",norm=PowerNorm(.5,0,2.0))
            for cx in (-1,0,1):
                for cy in (-1,0,1):
                    ax.add_patch(Rectangle((cx-.41,cy-.41),.82,.82,fill=False,
                                           edgecolor="white",linewidth=.35,alpha=.6))
            ax.set_xticks([-1,0,1])
            ax.set_yticks([-1,0,1])
            if r==0:
                ax.set_title(["Total",r"$x$ polarization",r"$y$ polarization"][col],size=12)
            if col==0:
                ax.set_ylabel(f"({m}, {n})    $y$",size=11)
            if r==1:
                ax.set_xlabel("$x$")
    figure.colorbar(im,ax=axes,ticks=[0,.125,.5,1.125,2.0],extend="max",shrink=.82,
                    label="Electric energy per unit area")
    figure.savefig("profiles.pdf",dpi=205,metadata={"CreationDate":None,"ModDate":None})
