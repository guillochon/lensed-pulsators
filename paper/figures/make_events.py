"""Figure: light curves and pulsation amplitudes of the five accepted events (data/events.*, from analysis/figdata_events.py)."""
import json

import matplotlib.pyplot as plt
import numpy as np
import style

style.apply()
D = style.HERE / "data"
z, meta = np.load(D / "events.npz"), json.loads((D / "events.json").read_text())
col = {"OGLE": style.PALETTE[0], "MOA": style.PALETTE[1], "KMTNet": style.PALETTE[2]}


def A(u):
    return (u * u + 2) / (u * np.sqrt(u * u + 4))


fig, axes = plt.subplots(5, 2, figsize=(style.PAGE, 6.5), gridspec_kw=dict(width_ratios=[2.3, 1], hspace=0.34, wspace=0.2))
for (star, (t0, te, u0)), (ax, bx) in zip(meta["par"].items(), axes, strict=True):
    for s in ("MOA", "OGLE", "KMTNet"):
        if f"{star}|{s}" in z:
            q = z[f"{star}|{s}"]
            many = len(q) > 700
            ax.plot(q[:, 0], q[:, 1], "o", ms=1.0 if many else 1.7, alpha=0.5 if many else 0.9, color=col[s], mew=0, rasterized=True, label=s)
        if f"{star} {s}" in meta["amp"]:
            x, y, e = meta["amp"][f"{star} {s}"]
            bx.errorbar(x, y, e, fmt="o", ms=3.6, color=col[s], lw=0.8, mec="w", mew=0.4, zorder=3)
    w = 2.6 * te
    g = np.linspace(t0 - w, t0 + w, 800)
    ax.plot(g, 2.5 * np.log10(A(np.hypot(u0, (g - t0) / te))), color=style.INK)
    ax.set(xlim=(t0 - w, t0 + w), ylim=(-0.22, 2.5 * np.log10(A(u0)) * 1.12 + 0.1), ylabel=r"$2.5\,\log_{10}A$ (mag)")
    ax.set_title("OGLE-BLG-" + star, loc="left", pad=3)
    ax.legend(**style.LEGEND, loc="upper right", markerscale=3, handletextpad=0.1)
    m = A(u0) * 1.15
    bx.plot([1, m], [1, m], color=style.INK)
    bx.plot([1, m], [1, 1], color=style.MUTED, ls="--")
    bx.set(xlim=(1 - 0.04 * m, m), ylim=(0, m * 1.1), ylabel="Relative amplitude")
axes[0, 1].text(1.05, 2.55, "pulsator lensed", fontsize=style.LABEL_SIZE)
axes[0, 1].text(2.85, 0.5, "neighbor lensed", fontsize=style.LABEL_SIZE, color=style.MUTED, ha="right")
axes[-1, 0].set_xlabel("HJD $-$ 2450000 (d)")
axes[-1, 1].set_xlabel("Magnification $A$")
fig.align_ylabels(axes[:, 0])
fig.align_ylabels(axes[:, 1])
fig.set_dpi(300)
plt.rcParams["savefig.dpi"] = 300
style.save(fig, "events")
