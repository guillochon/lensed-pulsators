# share of the summed event rate from stars beyond 20 kpc if rate scales with optical depth / with sqrt-type rate, vs uniform; binomial chance of >=2 of 4
from scipy.stats import binom
f=.016
for r in(1,3,4,5.4,5.9): g=f*r/(f*r+1-f); print(r,'share %.3f'%g,'P>=2 of 4 %.4f'%binom.sf(1,4,g))
