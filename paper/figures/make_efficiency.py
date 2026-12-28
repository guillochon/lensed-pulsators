"""Figure: recovery of injected lensed-pulsator events (data/efficiency.json, from analysis/injfin.py and injfull.py)."""
import json

import matplotlib.pyplot as plt
import numpy as np
import style

style.apply()
E = json.loads((style.HERE / "data" / "efficiency.json").read_text())
edges = [5, 12, 22, 40, 90]
fig, axes = plt.subplots(1, 2, figsize=(style.COLUMN, 2.3), sharey=True, gridspec_kw=dict(wspace=0.06))
for ax, s, title in ((axes[0], "o3", "OGLE-III"), (axes[1], "o4", "OGLE-IV")):
    r = np.array(E[s], float)
    for j, (name, mk) in enumerate((("first stage", "o"), ("and rules 1 and 2", "s"), ("and rule 3 (final)", "D"))):
        x, y, e = [], [], []
        for lo, hi in zip(edges[:-1], edges[1:], strict=True):
            q = r[(r[:, 0] >= lo) & (r[:, 0] < hi), j + 1]
            m = q.mean()
            x.append(np.sqrt(lo * hi))
            y.append(m)
            e.append(np.sqrt(max(m * (1 - m), 0.02) / len(q)))
        ax.errorbar(np.array(x) * (1 + 0.02 * (j - 1)), y, e, marker=mk, ms=3.4, lw=1.0, mec="w", mew=0.5, color=style.PALETTE[j], label=name)
    ax.set_xscale("log")
    ax.set_xticks([10, 20, 50], ["10", "20", "50"])
    ax.tick_params(which="minor", labelbottom=False)
    ax.set(ylim=(0, 1), xlabel=r"$t_{\rm E}$ (d)")
    ax.set_title(title, loc="left", pad=3)
axes[0].set_ylabel("Fraction recovered ($u_0<1$)")
axes[1].legend(**style.LEGEND, loc="upper left")
style.save(fig, "efficiency")
