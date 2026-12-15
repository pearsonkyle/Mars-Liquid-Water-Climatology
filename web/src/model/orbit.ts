// Port of src/marsclimate/orbit.py. Same constants, same equations (docs/METHODS.md §1).
export const SEMI_MAJOR_AU = 1.52366;
export const SOL_SECONDS = 88775.244;
export const YEAR_SOLS = 668.6;
export const SOLAR_CONSTANT_1AU = 1361.0;
const RAD = Math.PI / 180;

export interface OrbitParams {
  obliquity: number; // deg
  eccentricity: number;
  lsPerihelion: number; // deg
}

export function checkOrbit(o: OrbitParams): void {
  if (!(o.obliquity >= 0 && o.obliquity <= 90)) throw new RangeError("obliquity must be within [0, 90] degrees");
  if (!(o.eccentricity >= 0 && o.eccentricity < 1)) throw new RangeError("eccentricity must be within [0, 1)");
}

export function solarDeclination(lsDeg: number, obliquityDeg: number): number {
  return Math.asin(Math.sin(obliquityDeg * RAD) * Math.sin(lsDeg * RAD));
}

export function cosZenith(latRad: number, decRad: number, hourAngleRad: number): number {
  const mu = Math.sin(latRad) * Math.sin(decRad) + Math.cos(latRad) * Math.cos(decRad) * Math.cos(hourAngleRad);
  return Math.max(mu, 0);
}

function meanAnomalyAtLs0(o: OrbitParams): number {
  const e = o.eccentricity;
  const nu0 = -o.lsPerihelion * RAD;
  const E = 2 * Math.atan(Math.sqrt((1 - e) / (1 + e)) * Math.tan(nu0 / 2));
  return E - e * Math.sin(E);
}

/** Solar longitude [deg] at time t [s] after northern spring equinox. */
export function lsAt(o: OrbitParams, t: number, m0 = meanAnomalyAtLs0(o)): number {
  const e = o.eccentricity;
  const mean = (2 * Math.PI * t) / (YEAR_SOLS * SOL_SECONDS) + m0;
  let E = mean;
  for (let i = 0; i < 30; i++) E -= (E - e * Math.sin(E) - mean) / (1 - e * Math.cos(E));
  const nu = 2 * Math.atan2(Math.sqrt(1 + e) * Math.sin(E / 2), Math.sqrt(1 - e) * Math.cos(E / 2));
  return (((nu / RAD + o.lsPerihelion) % 360) + 360) % 360;
}

export function distanceAu(o: OrbitParams, lsDeg: number): number {
  const e = o.eccentricity;
  return (SEMI_MAJOR_AU * (1 - e * e)) / (1 + e * Math.cos((lsDeg - o.lsPerihelion) * RAD));
}

export function solarFlux(o: OrbitParams, lsDeg: number): number {
  return SOLAR_CONSTANT_1AU / distanceAu(o, lsDeg) ** 2;
}

export { meanAnomalyAtLs0 };
