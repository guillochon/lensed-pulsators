# Acceptance rules, fixed 2026-12-27 09:47 before the correlated-noise refits
All statistics are -2 Delta lnL with a Matern-3/2 correlated-noise term plus white noise. Noise parameters are fitted
to data outside 3 tE of the peak, then frozen for every model of that data set.
1. DETECT: point lens beats constant-mean pulsation by >= 100.
2. SOURCE: pulsator-lensed beats constant-neighbour-lensed by >= 25 (both allowed parallax when parallax is used).
3. SHAPE: point lens beats the best smooth multiplicative (dust-like) bump by >= 10. Dust-like = two-sided Gaussian in
   magnitude (peak time, amplitude, rise width, fall width).
4. COLOUR: rV/I = (V brightening)/(I brightening) agrees with 1 within 3 sigma AND excludes the dust value (A_I/A_V=0.55, so rV/I=1.8) at >= 3 sigma.
5. FLAT: no other excursion in any other season with more than 10% of the event's Delta chi2.
CONFIRMED = 1-5 all pass. CANDIDATE = 1, 2, 5 pass, and 3 or 4 is untestable or inconclusive. Otherwise DROPPED.
Parallax or mass is quoted only if the parallax improves -2lnL by >= 25 and survives across all solution families.
