"""Figure: RRLYR-04308 and RRLYR-05506 with lens and smooth-bump models (data/candidates.json, from analysis/figdata_other.py)."""
import json

import matplotlib.pyplot as plt
import numpy as np
import style

style.apply()
C = json.loads((style.HERE / "data" / "candidates.json").read_text())


def A(u):
    return (u * u + 2) / (u * np.sqrt(u * u + 4))


fig, axes = plt.subplots(2, 1, figsize=(style.COLUMN, 4.3), gridspec_kw=dict(hspace=0.32))
for ax, (i, c) in zip(axes, C.items(), strict=True):
    ax.errorbar(c["t"], c["y"], c["e"], fmt="o", ms=2.8, color=style.PALETTE[0], lw=0.5, mec="w", mew=0.3, label="OGLE-III $I$", zorder=2)
    g = np.linspace(c["t0"] - c["w"], c["t0"] + c["w"], 900)
    t0, lt, u0 = c["lens"]
    ax.plot(g, 2.5 * np.log10(A(np.hypot(u0, (g - t0) / np.exp(lt)))), color=style.INK, lw=1.2, label="point lens")
    if "par" in c:
        ax.plot(*c["par"], color=style.PALETTE[1], lw=1.2, label="point lens with parallax")
    t0, a, r, f = c["bump"]
    x = g - t0
    ax.plot(g, a * np.exp(-0.5 * (x / np.where(x < 0, np.exp(r), np.exp(f))) ** 2), color=style.PALETTE[2], lw=1.2, ls="--", label="smooth brightening")
    ax.set_title("OGLE-BLG-RRLYR-" + i, loc="left", pad=3)
    ax.set(ylabel="Brightening (mag)", xlim=(g[0], g[-1]), ylim=(-0.08, 0.72))
axes[1].set_xlabel("HJD $-$ 2450000 (d)")
handles, labels = axes[0].get_legend_handles_labels()
axes[1].legend(handles, labels, **style.LEGEND, loc="upper left")
style.save(fig, "candidates")
