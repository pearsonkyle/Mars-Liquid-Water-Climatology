// Port of src/marsclimate/ice.py: vapour pressure and the equilibrium ice table (docs/METHODS.md §4).
export const G_MARS = 3.71;
export const RHO_WATER = 1000;
export const R_VAPOR = 461.5;
export const M_CO2_OVER_H2O = 44.01 / 18.015;
const OBL = [15, 20, 25, 30, 35, 40, 45];
const COLUMN = [2, 5, 15, 40, 128, 300, 600];

/** Saturation vapour pressure over ice [Pa] (Murphy & Koop 2005). */
export const saturationPressure = (t: number): number =>
  Math.exp(9.550426 - 5723.265 / t + 3.53068 * Math.log(t) - 0.00728332 * t);

export const saturationDensity = (t: number): number => saturationPressure(t) / (R_VAPOR * t);

/** Assumed atmospheric water column [pr-µm] for an obliquity (log-linear, clamped like numpy.interp). */
export function waterColumnForObliquity(obl: number): number {
  if (obl <= OBL[0]) return COLUMN[0];
  if (obl >= OBL[OBL.length - 1]) return COLUMN[COLUMN.length - 1];
  let i = 0;
  while (obl > OBL[i + 1]) i++;
  const f = (obl - OBL[i]) / (OBL[i + 1] - OBL[i]);
  return Math.exp(Math.log(COLUMN[i]) * (1 - f) + Math.log(COLUMN[i + 1]) * f);
}

export function atmosphericVaporPressure(columnPrUm: number): number {
  if (columnPrUm < 0) throw new RangeError("water column must be non-negative");
  return columnPrUm * 1e-6 * RHO_WATER * G_MARS * M_CO2_OVER_H2O;
}

/** Shallowest depth where the annual-mean saturation density falls to rhoAtm; 0 at surface, NaN if nowhere. */
export function equilibriumIceDepth(depth: ArrayLike<number>, rhoSatMean: ArrayLike<number>, rhoAtm: number): number {
  let k = -1;
  for (let i = 0; i < rhoSatMean.length; i++) if (rhoSatMean[i] <= rhoAtm) { k = i; break; }
  if (k < 0) return NaN;
  if (k === 0) return 0;
  const r0 = rhoSatMean[k - 1], r1 = rhoSatMean[k];
  const frac = (r0 - rhoAtm) / (r0 - r1);
  return depth[k - 1] + frac * (depth[k] - depth[k - 1]);
}
