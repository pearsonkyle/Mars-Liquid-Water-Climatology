// The three runs behind every ice-table number (scripts/run_freeze_thaw.py run_case and run_buried):
// a dry column for the annual-mean vapour density, a column with ice at its equilibrium depth,
// and a column with ice placed 2 cm down, where freeze-thaw crossings are counted.
import { Dust } from "./dust";
import { atmosphericVaporPressure, equilibriumIceDepth, R_VAPOR, waterColumnForObliquity } from "./ice";
import { checkOrbit, OrbitParams } from "./orbit";
import { RunResult, runModel } from "./thermal";

export const DATUM_PRESSURE_PA = 610;
export const SCALE_HEIGHT_M = 11100;
export const BURIED_DEPTH_M = 0.02;

export interface CaseParams extends OrbitParams {
  latitude: number;
  albedo: number;
  thermalInertia: number;
  elevation: number; // m
  dust: Dust | null;
  years: number;
  stepsPerSol: number;
}

export interface CaseResult {
  dry: RunResult;
  zIce: number; // NaN when ice is stable nowhere in the top 12 m
  wet: RunResult | null;
  buried: RunResult;
  pressure: number;
}

export function validateCase(p: CaseParams): void {
  checkOrbit(p);
  if (!(Math.abs(p.latitude) <= 90)) throw new RangeError("latitude must be within [-90, 90]");
  if (!(p.albedo >= 0 && p.albedo <= 1)) throw new RangeError("albedo must be within [0, 1]");
  if (!(p.thermalInertia >= 20 && p.thermalInertia <= 3000)) throw new RangeError("thermal inertia must be within 20-3000");
  if (!(p.elevation >= -9000 && p.elevation <= 22000)) throw new RangeError("elevation must be within -9 to +22 km");
  if (p.dust && !(p.dust.tau >= 0 && p.dust.tau <= 10)) throw new RangeError("dust optical depth must be within 0-10");
  if (!(p.years >= 1 && p.years <= 10)) throw new RangeError("years must be 1-10");
  if (!(p.stepsPerSol >= 12 && p.stepsPerSol <= 192)) throw new RangeError("steps per sol must be 12-192");
}

export function runCase(p: CaseParams): CaseResult {
  validateCase(p);
  const col = { latitude: p.latitude, albedo: p.albedo, thermalInertia: p.thermalInertia, dust: p.dust };
  const opts = { years: p.years, stepsPerSol: p.stepsPerSol };
  const dry = runModel(p, col, opts);
  const pressure = DATUM_PRESSURE_PA * Math.exp(-p.elevation / SCALE_HEIGHT_M);
  const pv = atmosphericVaporPressure(waterColumnForObliquity(p.obliquity)) * (pressure / DATUM_PRESSURE_PA);
  const rhoAtm = pv / (R_VAPOR * dry.surfaceMean);
  const zIce = equilibriumIceDepth(dry.depth, dry.rhoSatMean, rhoAtm);
  const wet = Number.isFinite(zIce) ? runModel(p, { ...col, iceDepth: zIce }, { ...opts, probeDepth: zIce }) : null;
  const buried = runModel(p, { ...col, iceDepth: BURIED_DEPTH_M }, { ...opts, probeDepth: BURIED_DEPTH_M });
  return { dry, zIce, wet, buried, pressure };
}
