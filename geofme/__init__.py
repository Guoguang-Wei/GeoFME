"""GeoFME — Geodetic Focal Mechanism Estimates.

Bayesian estimation of earthquake source parameters (focal mechanism and
fault geometry) from geodetic data (InSAR LOS, GNSS 3-D, leveling) using
uniform-slip rectangular and rotated-rectangular (second-degree spatial
moment of slip) dislocation sources, sampled with a staged SMC scheme.

Core modules (imported flat, e.g. ``from posteriors import ...``):

- SMC_mpi.py             staged SMC sampler (joblib-parallel; adapted from
                         Rishabh Dutta's SMC-python, Dutta et al., 2021)
- run_smc.py             convenience wrapper around SMC_mpi
- foward_model.py        Green's functions (cutde / Pyrocko GF store)
- geometry.py            fault-plane mesh builders
- posteriors.py          posterior functions (rectangular source) and data/moment/likelihood helpers
- rotated_rectangular_source.py  rotated-rectangular (2nd-moment) source
- utm_zone.py            UTM zone helpers
"""

__version__ = "0.1.0"
