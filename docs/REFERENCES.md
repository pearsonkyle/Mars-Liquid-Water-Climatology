# References

Each entry says what the code takes from it. BibTeX is below the list.

| Reference | Used for | Where |
| --- | --- | --- |
| Schorghofer & Aharonson (2005) | equilibrium ice-table criterion; gas IR as 4% of noon sunlight | `ice.py`, `thermal.py` |
| Kieffer (2013) | thermal-model formulation (KRC) the column follows | `thermal.py` |
| Murphy & Koop (2005) | saturation vapour pressure over ice | `ice.py` |
| Smith (2002) | present-day water column (~15 pr-µm) | `ice.py` |
| Mischna et al. (2003); Chamberlain & Boynton (2007) | water column at higher obliquity | `ice.py` |
| Joseph, Wiscombe & Weinman (1976) | delta-Eddington scaling | `dust.py` |
| Meador & Weaver (1980) | two-stream coefficients | `dust.py` |
| Wolff et al. (2009) | dust single-scattering albedo and asymmetry | `dust.py` |
| Laskar et al. (2004) | obliquity, eccentricity and perihelion for the last 20 Myr | `history.py` |
| Smith et al. (2001); Fergason, Hare & Laura (2018) | MOLA and the HRSC–MOLA blended elevation model | `scripts/fetch_mola.py` |
| Dundas et al. (2014); Posiolova et al. (2022) | ice exposed by new impacts at 39°N and 35°N (a present-day check the model misses) | `web/src/pages/Methods.tsx`, Explore page |
| Archinal et al. (2011) | Mars's north pole (IAU WGCCRE 2009) for the sky frame | `frames.py` |
| Standish & Williams, JPL "Keplerian elements for approximate positions of the major planets" | Mars's orbital node and inclination (J2000) | `frames.py` |
| Allison & McEwen (2000) | perihelion at Ls 251° and today's tilt, the sky frame's check | `tests/test_frames.py` |
| Anderson & Francis (2012); d3-celestial (O. Frohn, BSD 3-Clause) | star positions, magnitudes, colours and constellation figures | `scripts/build_sky.py` |
| Richardson & Mischna (2005); Haberle et al. (2001) | surface melting criterion and the o25/o25_pe/o45/o45_pe runs | `scripts/compare_surface_melting.py`, [VALIDATION.md](VALIDATION.md) |
| Chamberlain & Boynton (2007) Table 2; Aharonson et al. (2026) | water column by obliquity (`ice.py` default); ground-ice limit by obliquity | `scripts/compare_ice_boundary.py`, [VALIDATION.md](VALIDATION.md) |
| Carslaw & Jaeger (1959); Parro et al. (2017) | annual skin depth check; geothermal heat flow | `scripts/freezing_depth.py`, [VALIDATION.md](VALIDATION.md) |
| Vos et al. (2023); Schorghofer (2007); Schorghofer & Forget (2012); Head et al. (2003); Smith et al. (2009) | validation benchmarks | `validation.py`, [VALIDATION.md](VALIDATION.md) |

```bibtex
@article{Schorghofer2005,
  author = {Schorghofer, N. and Aharonson, O.}, year = {2005},
  title = {Stability and exchange of subsurface ice on {Mars}},
  journal = {J. Geophys. Res. Planets}, volume = {110}, pages = {E05003}, doi = {10.1029/2004JE002350}}
@article{Kieffer2013,
  author = {Kieffer, H. H.}, year = {2013},
  title = {Thermal model for analysis of {Mars} infrared mapping},
  journal = {J. Geophys. Res. Planets}, volume = {118}, pages = {451--470}, doi = {10.1029/2012JE004164}}
@article{Murphy2005,
  author = {Murphy, D. M. and Koop, T.}, year = {2005},
  title = {Review of the vapour pressures of ice and supercooled water for atmospheric applications},
  journal = {Q. J. R. Meteorol. Soc.}, volume = {131}, pages = {1539--1565}, doi = {10.1256/qj.04.94}}
@article{Smith2002,
  author = {Smith, M. D.}, year = {2002},
  title = {The annual cycle of water vapor on {Mars} as observed by the {Thermal Emission Spectrometer}},
  journal = {J. Geophys. Res. Planets}, volume = {107}, pages = {5115}, doi = {10.1029/2001JE001522}}
@article{Mischna2003,
  author = {Mischna, M. A. and Richardson, M. I. and Wilson, R. J. and McCleese, D. J.}, year = {2003},
  title = {On the orbital forcing of {Martian} water and {CO2} cycles: A general circulation model study with simplified volatile schemes},
  journal = {J. Geophys. Res. Planets}, volume = {108}, pages = {5062}, doi = {10.1029/2003JE002051}}
@article{Chamberlain2007,
  author = {Chamberlain, M. A. and Boynton, W. V.}, year = {2007},
  title = {Response of {Martian} ground ice to orbit-induced climate change},
  journal = {J. Geophys. Res. Planets}, volume = {112}, pages = {E06009}, doi = {10.1029/2006JE002801}}
@article{Joseph1976,
  author = {Joseph, J. H. and Wiscombe, W. J. and Weinman, J. A.}, year = {1976},
  title = {The delta-{Eddington} approximation for radiative flux transfer},
  journal = {J. Atmos. Sci.}, volume = {33}, pages = {2452--2459},
  doi = {10.1175/1520-0469(1976)033<2452:TDEAFR>2.0.CO;2}}
@article{Meador1980,
  author = {Meador, W. E. and Weaver, W. R.}, year = {1980},
  title = {Two-stream approximations to radiative transfer in planetary atmospheres: A unified description of existing methods and a new improvement},
  journal = {J. Atmos. Sci.}, volume = {37}, pages = {630--643},
  doi = {10.1175/1520-0469(1980)037<0630:TSATRT>2.0.CO;2}}
@article{Wolff2009,
  author = {Wolff, M. J. and others}, year = {2009},
  title = {Wavelength dependence of dust aerosol single scattering albedo as observed by the {Compact Reconnaissance Imaging Spectrometer}},
  journal = {J. Geophys. Res. Planets}, volume = {114}, pages = {E00D04}, doi = {10.1029/2009JE003350}}
@article{Laskar2004,
  author = {Laskar, J. and Correia, A. C. M. and Gastineau, M. and Joutel, F. and Levrard, B. and Robutel, P.}, year = {2004},
  title = {Long term evolution and chaotic diffusion of the insolation quantities of {Mars}},
  journal = {Icarus}, volume = {170}, pages = {343--364}, doi = {10.1016/j.icarus.2004.04.005}}
@article{Smith2001,
  author = {Smith, D. E. and others}, year = {2001},
  title = {{Mars Orbiter Laser Altimeter}: Experiment summary after the first year of global mapping of {Mars}},
  journal = {J. Geophys. Res. Planets}, volume = {106}, pages = {23689--23722}, doi = {10.1029/2000JE001364}}
@misc{Fergason2018,
  author = {Fergason, R. L. and Hare, T. M. and Laura, J.}, year = {2018},
  title = {{HRSC} and {MOLA} Blended Digital Elevation Model at 200m v2},
  publisher = {Astrogeology PDS Annex, U.S. Geological Survey}}
@article{Vos2023,
  author = {Vos, E. and Aharonson, O. and Schorghofer, N. and others}, year = {2023},
  title = {Paleo-evolution of {Martian} subsurface ice and its role in the polar physical and isotopic layering},
  journal = {J. Geophys. Res. Planets}, volume = {128}, pages = {e2023JE007822}, doi = {10.1029/2023JE007822}}
@article{Schorghofer2007,
  author = {Schorghofer, N.}, year = {2007}, title = {Dynamics of ice ages on {Mars}},
  journal = {Nature}, volume = {449}, pages = {192--194}, doi = {10.1038/nature06082}}
@article{Schorghofer2012,
  author = {Schorghofer, N. and Forget, F.}, year = {2012}, title = {History and anatomy of subsurface ice on {Mars}},
  journal = {Icarus}, volume = {220}, pages = {1112--1120}, doi = {10.1016/j.icarus.2012.07.003}}
@article{Head2003,
  author = {Head, J. W. and Mustard, J. F. and Kreslavsky, M. A. and Milliken, R. E. and Marchant, D. R.}, year = {2003},
  title = {Recent ice ages on {Mars}}, journal = {Nature}, volume = {426}, pages = {797--802}, doi = {10.1038/nature02114}}
@article{Smith2009,
  author = {Smith, P. H. and others}, year = {2009}, title = {{H2O} at the {Phoenix} landing site},
  journal = {Science}, volume = {325}, pages = {58--61}, doi = {10.1126/science.1172339}}
@article{Dundas2014,
  author = {Dundas, C. M. and others}, year = {2014},
  title = {{HiRISE} observations of new impact craters exposing {Martian} ground ice},
  journal = {J. Geophys. Res. Planets}, volume = {119}, pages = {109--127}, doi = {10.1002/2013JE004482}}
@article{Posiolova2022,
  author = {Posiolova, L. V. and others}, year = {2022},
  title = {Largest recent impact craters on {Mars}: Orbital imaging and surface seismic co-investigation},
  journal = {Science}, volume = {378}, pages = {412--417}, doi = {10.1126/science.abq7704}}
@article{RichardsonMischna2005,
  author = {Richardson, M. I. and Mischna, M. A.}, year = {2005},
  title = {Long-term evolution of transient liquid water on {Mars}},
  journal = {J. Geophys. Res.}, volume = {110}, pages = {E03003}, doi = {10.1029/2004JE002367}}
@article{Dundas2021,
  author = {Dundas, C. M. and others}, year = {2021},
  title = {Widespread exposures of extensive clean shallow ice in the midlatitudes of {Mars}},
  journal = {J. Geophys. Res. Planets}, volume = {126}, pages = {e2020JE006617}, doi = {10.1029/2020JE006617}}
@misc{Vos2025,
  author = {Vos, E. and Forget, F. and Lange, L. and others}, year = {2025},
  title = {The {Martian} mid-latitude subsurface ice is the remnant of a past ice sheet},
  howpublished = {Mars Through Time workshop abstract},
  url = {https://www-mars.lmd.jussieu.fr/mtt2025/abstracts/Vos_subice.pdf}}
@article{Aharonson2026,
  author = {Aharonson, O. and others}, year = {2026},
  title = {Milankovitch forcing of equilibrium ground-ice on {Mars}},
  journal = {Icarus}, volume = {444}, pages = {116772}, doi = {10.1016/j.icarus.2025.116772}}
@book{CarslawJaeger1959,
  author = {Carslaw, H. S. and Jaeger, J. C.}, year = {1959},
  title = {Conduction of Heat in Solids}, edition = {2}, publisher = {Oxford University Press}}
@article{Parro2017,
  author = {Parro, L. M. and Jim{\'e}nez-D{\'i}az, A. and Mansilla, F. and Ruiz, J.}, year = {2017},
  title = {Present-day heat flow model of {Mars}},
  journal = {Scientific Reports}, volume = {7}, pages = {45629}, doi = {10.1038/srep45629}}
@article{Haberle2001,
  author = {Haberle, R. M. and others}, year = {2001},
  title = {On the possibility of liquid water on present-day {Mars}},
  journal = {J. Geophys. Res.}, volume = {106}, pages = {23317--23326}, doi = {10.1029/2000JE001360}}
@article{Archinal2011,
  author = {Archinal, B. A. and others}, year = {2011},
  title = {Report of the {IAU} Working Group on Cartographic Coordinates and Rotational Elements: 2009},
  journal = {Celest. Mech. Dyn. Astron.}, volume = {109}, pages = {101--135}, doi = {10.1007/s10569-010-9320-4}}
@article{AllisonMcEwen2000,
  author = {Allison, M. and McEwen, M.}, year = {2000},
  title = {A post-{Pathfinder} evaluation of areocentric solar coordinates with improved timing recipes for {Mars} seasonal/diurnal climate studies},
  journal = {Planet. Space Sci.}, volume = {48}, pages = {215--235}, doi = {10.1016/S0032-0633(99)00092-6}}
@article{AndersonFrancis2012,
  author = {Anderson, E. and Francis, C.}, year = {2012},
  title = {{XHIP}: An extended {Hipparcos} compilation},
  journal = {Astron. Lett.}, volume = {38}, pages = {331--346}, doi = {10.1134/S1063773712050015}}
```

The DOIs were written from the literature survey for this project; check them against the publisher before
citing in a paper.
