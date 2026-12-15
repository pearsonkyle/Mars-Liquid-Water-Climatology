"""Mars ground ice, surface temperature and freeze-thaw climatology.

Modules
-------
orbit       Mars orbital geometry for any obliquity, eccentricity and perihelion.
dust        Sunlight through a dusty atmosphere (delta-Eddington) and the dust's thermal glow.
thermal     1D implicit subsurface heat-conduction model with CO2 frost and dust.
ice         Vapour pressure, equilibrium ice table and freeze-thaw cycle metrics.
history     Laskar et al. (2004) orbital history and time weighting of model grids.
elevation   Surface pressure from elevation; MOLA grids.
spots       Elevation-aware freeze-thaw and ground-ice water totals and maps.
epochs      Obliquity epochs and arcsine weighting.
validation  Benchmarks against published ice-table results.
frames      The star sky in the explorer's frame (orbit north +y, Sun at Ls 90 on +x).
"""

__version__ = "0.3.2"
