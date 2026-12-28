"""Figure: distances of cataloged RR Lyrae stars and of the lensed ones (data/distance.json, from analysis/figdata_other.py)."""
import json

import matplotlib.pyplot as plt
import style

style.apply()
d = json.loads((style.HERE / "data" / "distance.json").read_text())
fig, ax = plt.subplots(figsize=(style.COLUMN, 2.5))
ax.stairs(d["n"], d["edges"], fill=True, color="#a9cbe4")
ax.axvspan(25.4, 28.0, color=style.MUTED, alpha=0.2, lw=0)
for n, x, y in (("14277", 7.7, 6500), ("29501", 10.2, 2600), ("23912", 25.4, 350), ("15613", 29.0, 110)):
    ax.plot([x, x], [0.7, y], color=style.PALETTE[1])
    ax.text(x + 0.5, y, n, fontsize=style.LABEL_SIZE, va="center", bbox=style.LABEL_BOX)
ax.text(28.4, 1100, "M54", fontsize=style.LABEL_SIZE, color=style.MUTED)
ax.set_yscale("log")
ax.set(xlim=(0, 38), ylim=(0.7, 3e4), xlabel="Heliocentric distance (kpc)", ylabel="RR Lyrae stars per kpc")
style.save(fig, "distance")
