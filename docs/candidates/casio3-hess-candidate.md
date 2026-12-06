# CaSiO3 Hess candidate

`casio3-hess-candidate` is an opt-in profile. It uses the D066 v4 pack and
replaces only the CaSiO3 association row with the D066 v5 Hess-derived row,
including that row's source records. The default profile and published v4 pack
remain unchanged.

On the CaO–SiO2 binary join at 1873.15 K, the model-predicted slope of
log10 a(CaO) against X(SiO2), from X(SiO2)=0.35 to 0.55, changes from −9.42
for D066 v4 to −7.77 for the candidate. These are model slopes, not residual
slopes or a comparison against measurements.

For the seven scored Kume 2000 binary a(SiO2) points at 1873 K in
[`basalt-bench-set-v1.yaml`](../../benchmarks/sets/basalt-bench-set-v1.yaml),
the RMSE is 0.481 dex for D066 v4 and 0.273 dex for this candidate. Across all
scored Kume 2000 slag observations at 1823–1873 K in the same benchmark set,
CaO RMSE improves from 0.839 to 0.761 dex (99 points), while MgO RMSE worsens
from 1.146 to 1.248 dex (45 points). The comparison remains mixed, so the
candidate stays opt-in. The tests pin these comparisons to the named public
benchmark rows.
