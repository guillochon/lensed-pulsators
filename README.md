# Microlensed pulsating stars toward the Galactic bulge

Manuscript, analysis code and results for a paper on five pulsating stars that were magnified by gravitational microlensing: four RR Lyrae stars and one δ Scuti star. The pulsation grows with the mean light, which shows that the pulsating star itself was lensed and not a neighbor.

| Path | Contents |
|---|---|
| `paper/` | The manuscript, the compiled PDFs (`preprint.pdf`, `submit.pdf`), and one script and data file per figure |
| `analysis/` | Search, light-curve fits, injections, rates, lens model and companion limits. `analysis/README.md` links each part of the paper to its script |
| `analysis/results/` | Fit results, injection results and the ATLAS forced photometry that was used |
| `research/acceptance.md` | The acceptance rules, written down before the correlated-noise fits |

The raw light curves are not stored here. They come from the public OGLE, MOA, KMTNet, ZTF and ASAS-SN archives. The scripts are working code that expects local folders `dl/` and `work/`, as described in `analysis/README.md`. The survey queries need your own access tokens in a `.env` file.

Build the paper with `cd paper && latexmk -pdf`. This is a snapshot of a working repository.

## License

MIT, see [LICENSE](LICENSE). Survey data keep the terms of their own sources.
