# Gaia DR4 astrometric orbit of WDJ020915.51+380425.92

Added 2026-12-02 (UTC). Values marked DR4 are read from Gaia DR4 (released 2026-12-02); the masses and the comparison are
this analysis's own and have not been peer reviewed.

**Object.** WDJ020915.51+380425.92 = Gaia DR3/DR4 332248057157474176; DA white dwarf, G = 16.2, at 87.8 pc.

**Earlier records.** Nelemans et al. (2026, arXiv:2611.36976, v1 2026-11-27) identify this star (their id 3) from its
Gaia DR3 orbit as a white dwarf + neutron star candidate. With a Nordic Optical Telescope spectrum (Teff 14,870 ± 70 K,
log g 8.23 ± 0.03, white-dwarf mass 0.751 ± 0.015 Msun, no light from a second white dwarf) they find a companion mass of
1.35 ± 0.04 Msun. They note that the DR3 orbit fit was poor (goodness of fit 8.4) and needed confirmation, and they
discuss an inner double white dwarf as the companion. The candidate and its interpretation are theirs.

**Gaia DR4.** `gaiadr4.nss_two_body_orbit`, solution_type Orbital: P = 274.27 ± 0.14 d, e = 0.031 ± 0.013, photocentre
semi-major axis a0 = 7.755 ± 0.054 mas, inclination 66.3 ± 0.3°, parallax 11.387 ± 0.043 mas, significance 143.6,
goodness of fit +0.87, 579 along-scan observations. No acceleration solution or second orbit is listed for this source.
The DR4 orbit agrees with the DR3 one (a0 7.73 mas, P 274.5 d) and fits well, where the DR3 fit did not.

**Companion mass (this analysis).** From the DR4 orbit (mass function 0.560 Msun) and the white-dwarf mass of Nelemans et
al., a dark companion has M2 = 1.35 Msun (16th–84th percentiles 1.33–1.38; simple Monte Carlo over the catalogue errors,
correlations ignored); with the photometric white-dwarf mass of Gentile Fusillo et al. (2021, 0.718 ± 0.053 Msun),
1.33 (1.29–1.37) Msun. M2 > 1.2 Msun with probability above 0.99; M2 > 1.4 Msun with probability 0.02–0.05. If the
companion gives off light, these are lower limits. An independent fit of the DR4 epoch astrometry by this analysis
(not public) gives a0 = 7.788 ± 0.057 mas and M2 = 1.36 (1.34–1.38) Msun with the full covariance, and finds no
acceleration or second period on top of the orbit.

**Criteria set before the release.** Before DR4, this analysis wrote down (2026-06-01, in a dated, version-controlled
document that is not public; SHA-256 of the file 22669d63bb5f28d7554124da73c641af58242724a5221394af04a4c0918eee11) that a
single companion of at least 1.2 Msun would be supported if the DR4 orbit's goodness of fit is ≤ +2, a0 lies within 3σ
of 7.73 mas and no second period or acceleration exceeds 5σ; and that the system would be a triple if a second period or
acceleration exceeded 5σ. All three conditions hold (goodness of fit +0.87; a0 within 0.5σ; no second term).

**What this does and does not show.** DR4 supports the single 274-d orbit and a companion of about 1.35 Msun. DR4 is not
independent of DR3: it reprocesses the DR3-era observations and adds about 2.5 years (46 of the 66 transits used in the
fit postdate the DR3 data). Astrometry cannot tell a massive white dwarf from a neutron star, and a close inner pair
acting as the companion is not excluded at periods too short to show in the astrometry.

**Not claimed.** That the companion is a neutron star; that the combined or companion mass exceeds the Chandrasekhar
mass; that this is the first record of the object or of its companion mass (it is not: Nelemans et al. 2026).

**Searched.** No earlier record of a Gaia DR4 result for this star was found in Zenodo, GitHub (code, repositories,
issues), ExoFOP, Planet Hunters TESS Talk or NASA ADS (full text), searched 2026-12-02 16:33–16:34 UTC and again 16:56–16:57 UTC.

**Data.** Gaia DR4: Gaia Collaboration (2026), doi:10.57780/esa-da4c46f. The DR4 orbit row (read 2026-12-02 16:40 UTC):
[`tables/gaia_dr4_orbits.csv`](../tables/gaia_dr4_orbits.csv) (all columns of `gaiadr4.nss_two_body_orbit` for this source).
