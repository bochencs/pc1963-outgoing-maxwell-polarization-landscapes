"""Plot the precomputed real-frequency template, without fitting any pole."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

segments = [1, 3] * 3 + [3, 1] * 5 + [3]
energy_sum = 147521 / 81
ell = np.pi / 2
wave_norm = np.sqrt(ell * energy_sum)
steps = np.linspace(0, 1, 151)
fig, (wave, area) = plt.subplots(
    2, 1, sharex=True, figsize=(8, 2.95), height_ratios=(1.35, 1), layout="constrained"
)
dark, tint, ochre = "#153b52", "#dceced", "#aa5114"
wave.set_ylabel("Weighted field")
area.set_ylabel("Energy (%)")
area.set_xlabel(r"Position  $z/\ell$")
wave.set_ylim(-0.59, .59)
wave.set_yticks([-.5, 0, .5])
wave.axhline(0, color="#91a3ac", lw=.55)
area.set_xlim(-17,17)
area.set_xticks([-17,-13,-9,-6,-3,0,3,6,9,13,17])
area.set_ylim(0,22)
area.set_yticks([0,10,20])
for ax in (wave,area):
    ax.spines[["left","top","right"]].set_visible(False)
    ax.spines["bottom"].set(color="#91a3ac", linewidth=.55)
    ax.tick_params(axis="y",length=0)
    ax.tick_params(axis="x",length=2, color="#657f8b")
    for side in (-1,1):
        ax.axvline(side*6,color=ochre, lw=.65, linestyle=(0,(3,3)))
    ax.axvspan(-2,2,color="#fff3d9",zorder=-2)

u, p = 0.0, 1.0
total = 0
for j, n in enumerate(segments):
    phi = steps * ell * n
    field = (n * u * np.cos(phi) + p * np.sin(phi)) / wave_norm
    energy = ((n*u)**2 + p**2) / (2*energy_sum)
    total += 2 * energy
    for side in (-1,1):
        if n == 3:
            wave.axvspan(side*j,side*(j+1),color=tint,zorder=-1,linewidth=0)
        wave.plot(side*(j+steps),side*field,color=dark,lw=1.3)
        color = ochre if j in (5,6) else dark
        area.bar(side*(j+.5),energy*100,width=.88,color=color)
    u,p = (p/n,-n*u) if n == 1 else (-p/n,n*u)

assert abs(total-1)<1e-13 and abs(u+1/27)<1e-13 and abs(p)<1e-13
fig.savefig("mirrors.pdf",metadata={"CreationDate": None, "ModDate": None})

