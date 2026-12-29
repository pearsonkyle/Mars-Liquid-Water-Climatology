// Port of src/marsclimate/thermal.py for one column (docs/METHODS.md §2-3). Backward Euler with a
// linearised radiative surface, CO2 frost, an optional ice-cemented layer and optional dust.
import { Dust, irEmissivity, SunlightTable } from "./dust";
import { saturationDensity } from "./ice";
import { cosZenith, lsAt, meanAnomalyAtLs0, OrbitParams, solarDeclination, solarFlux, SOL_SECONDS, YEAR_SOLS } from "./orbit";

export const SIGMA = 5.670374e-8;
export const LATENT_CO2 = 5.9e5;
export const RHOC_DRY = 1.2e6;
export const RHOC_ICE = 2.0e6;

export interface ColumnParams {
  latitude: number; // deg
  albedo: number;
  thermalInertia: number;
  iceDepth?: number | null; // m; null or NaN = no ice
  iceThermalInertia?: number;
  emissivity?: number;
  frostAlbedo?: number;
  tCo2?: number;
  dust?: Dust | null;
}

export interface RunOptions {
  years?: number;
  stepsPerSol?: number;
  probeDepth?: number | null;
  thresholds?: number[];
  /** shift each node to the surface's annual mean after every spin-up year (as marsclimate.thermal) */
  equilibrate?: boolean;
}

export interface RunResult {
  depth: Float64Array;
  surfaceMin: number;
  surfaceMax: number;
  surfaceMean: number;
  tMax: Float64Array;
  tMin: Float64Array;
  tMean: Float64Array;
  rhoSatMean: Float64Array;
  /** per sol of the last year: surface daily min and max, and Ls at the sol's start */
  sols: { ls: Float64Array; surfMin: Float64Array; surfMax: Float64Array; probeMax: Float64Array };
  probe: { depth: number; cycles: number[]; hoursAbove: number[]; thresholds: number[] } | null;
}

export function makeGrid(n = 40, zTop = 0.002, zBottom = 12): Float64Array {
  const z = new Float64Array(n);
  const r = Math.log(zBottom / zTop) / (n - 1);
  for (let i = 0; i < n; i++) z[i] = zTop * Math.exp(r * i);
  return z;
}

export function checkColumn(c: ColumnParams): void {
  if (!(Math.abs(c.latitude) <= 90)) throw new RangeError("latitude must be within [-90, 90]");
  if (!(c.thermalInertia > 0)) throw new RangeError("thermal inertia must be positive");
  if (!(c.albedo >= 0 && c.albedo <= 1)) throw new RangeError("albedo must be within [0, 1]");
}

export function runModel(orbit: OrbitParams, col: ColumnParams, opts: RunOptions = {}): RunResult {
  checkColumn(col);
  const years = opts.years ?? 3;
  const sps = opts.stepsPerSol ?? 48;
  const thresholds = opts.thresholds ?? [273, 250];
  const equilibrate = opts.equilibrate ?? true;
  if (years < 1 || sps < 4) throw new RangeError("need at least one year and four steps per sol");
  const iceTI = col.iceThermalInertia ?? 2000;
  const eps = col.emissivity ?? 0.95;
  const frostAlbedo = col.frostAlbedo ?? 0.6;
  const tCo2 = col.tCo2 ?? 147;
  const sub = makeGrid();
  const n1 = sub.length + 1;
  const z = new Float64Array(n1);
  z.set(sub, 1);
  const lat = (col.latitude * Math.PI) / 180;
  const ice = col.iceDepth != null && Number.isFinite(col.iceDepth) ? col.iceDepth : Infinity;
  const k = new Float64Array(n1), rhoc = new Float64Array(n1);
  for (let i = 0; i < n1; i++) {
    const icy = z[i] >= ice;
    k[i] = icy ? iceTI ** 2 / RHOC_ICE : col.thermalInertia ** 2 / RHOC_DRY;
    rhoc[i] = icy ? RHOC_ICE : RHOC_DRY;
  }
  const n = n1 - 1;
  const cond = new Float64Array(n);
  for (let i = 0; i < n; i++) cond[i] = (2 * k[i] * k[i + 1]) / (k[i] + k[i + 1]) / (z[i + 1] - z[i]);
  const vol = new Float64Array(n1);
  vol[0] = (z[1] - z[0]) / 2;
  for (let i = 1; i < n; i++) vol[i] = (z[i + 1] - z[i - 1]) / 2;
  vol[n] = (z[n] - z[n - 1]) / 2;
  const dt = SOL_SECONDS / sps;
  const cap = new Float64Array(n1), bBase = new Float64Array(n1);
  for (let i = 0; i < n1; i++) {
    cap[i] = (rhoc[i] * vol[i]) / dt;
    bBase[i] = cap[i] + (i < n ? cond[i] : 0) + (i > 0 ? cond[i - 1] : 0);
  }
  const stepsYear = Math.round(YEAR_SOLS * sps);
  const m0 = meanAnomalyAtLs0(orbit);
  const lsY = new Float64Array(stepsYear), decY = new Float64Array(stepsYear), fluxY = new Float64Array(stepsYear), hourY = new Float64Array(stepsYear);
  for (let j = 0; j < stepsYear; j++) {
    const t = j * dt;
    lsY[j] = lsAt(orbit, t, m0);
    decY[j] = solarDeclination(lsY[j], orbit.obliquity);
    fluxY[j] = solarFlux(orbit, lsY[j]);
    hourY[j] = 2 * Math.PI * ((t / SOL_SECONDS) % 1) - Math.PI;
  }
  let meanAbs = 0, cnt = 0;
  for (let j = 0; j < stepsYear; j += 7) { meanAbs += fluxY[j] * cosZenith(lat, decY[j], hourY[j]); cnt++; }
  meanAbs *= (1 - col.albedo) / cnt;
  let temp = new Float64Array(n1).fill(Math.max((meanAbs / (eps * SIGMA)) ** 0.25, tCo2));
  let frost = 0;
  const epsSigma = eps * SIGMA;
  const d = col.dust && col.dust.tau > 0 ? col.dust : null;
  const sun = d ? new SunlightTable(d, [col.albedo, frostAlbedo]) : null;
  const irEps = d ? irEmissivity(d) : 0;
  const atmRing = new Float64Array(sps);
  const emitRing = new Float64Array(sps).fill(epsSigma * temp[0] ** 4);
  let atmSum = 0, emitSum = emitRing.reduce((s, v) => s + v, 0);

  let probeIdx = -1;
  if (opts.probeDepth != null) {
    const pd = Number.isFinite(opts.probeDepth) ? opts.probeDepth : z[n];
    probeIdx = 0;
    while (probeIdx < n1 && z[probeIdx] < pd) probeIdx++;
    probeIdx = Math.min(probeIdx, n1 - 1);
  }
  const nSols = Math.ceil(YEAR_SOLS);
  const out = {
    smin: Infinity, smax: -Infinity, ssum: 0,
    tmax: new Float64Array(n1).fill(-Infinity), tmin: new Float64Array(n1).fill(Infinity),
    tsum: new Float64Array(n1), rsum: new Float64Array(n1),
    ups: thresholds.map(() => 0), hours: thresholds.map(() => 0),
    solLs: new Float64Array(nSols).fill(NaN), solMin: new Float64Array(nSols).fill(Infinity),
    solMax: new Float64Array(nSols).fill(-Infinity), probeMax: new Float64Array(nSols).fill(-Infinity),
  };
  const a = new Float64Array(n1), c = new Float64Array(n1), b = new Float64Array(n1), rhs = new Float64Array(n1);
  for (let i = 1; i < n1; i++) a[i] = -cond[i - 1];
  for (let i = 0; i < n; i++) c[i] = -cond[i];
  const cp = new Float64Array(n1), dp = new Float64Array(n1);
  let next = new Float64Array(n1);
  let prevProbe = 0;
  for (let year = 0; year < years; year++) {
    const last = year === years - 1;
    const yearSum = new Float64Array(n1);
    if (last && probeIdx >= 0) prevProbe = temp[probeIdx];
    for (let j = 0; j < stepsYear; j++) {
      const flux = fluxY[j];
      const mu = cosZenith(lat, decY[j], hourY[j]);
      const muNoon = cosZenith(lat, decY[j], 0);
      const albedo = frost > 0 ? frostAlbedo : col.albedo;
      let fIn: number;
      const slot = j % sps;
      if (sun) {
        const atm = flux * mu * sun.atmosphere(mu, albedo);
        atmSum += atm - atmRing[slot];
        atmRing[slot] = atm;
        const glow = (0.5 * atmSum) / sps + (0.5 * irEps * emitSum) / sps;
        fIn = flux * mu * sun.surface(mu, albedo) + 0.04 * flux * muNoon + glow;
      } else {
        fIn = (1 - albedo) * flux * mu + 0.04 * flux * muNoon;
      }
      const t0 = temp[0];
      for (let i = 0; i < n1; i++) { b[i] = bBase[i]; rhs[i] = cap[i] * temp[i]; }
      b[0] += 4 * epsSigma * t0 ** 3;
      rhs[0] += fIn + 3 * epsSigma * t0 ** 4;
      // Thomas algorithm
      cp[0] = c[0] / b[0];
      dp[0] = rhs[0] / b[0];
      for (let i = 1; i < n1; i++) {
        const den = b[i] - a[i] * cp[i - 1];
        cp[i] = c[i] / den;
        dp[i] = (rhs[i] - a[i] * dp[i - 1]) / den;
      }
      next[n1 - 1] = dp[n1 - 1];
      for (let i = n1 - 2; i >= 0; i--) next[i] = dp[i] - cp[i] * next[i + 1];
      [temp, next] = [next, temp];
      if (sun) {
        const e = epsSigma * temp[0] ** 4;
        emitSum += e - emitRing[slot];
        emitRing[slot] = e;
      }
      if (temp[0] < tCo2 || frost > 0) {
        const energy = cap[0] * (temp[0] - tCo2) * dt;
        const frostNew = frost - energy / LATENT_CO2;
        const leftover = frostNew < 0 ? -frostNew * LATENT_CO2 : 0;
        temp[0] = tCo2 + leftover / (cap[0] * dt);
        frost = Math.max(frostNew, 0);
      }
      for (let i = 0; i < n1; i++) yearSum[i] += temp[i];
      if (last) {
        const ts = temp[0];
        if (ts < out.smin) out.smin = ts;
        if (ts > out.smax) out.smax = ts;
        out.ssum += ts;
        for (let i = 0; i < n1; i++) {
          const ti = temp[i];
          if (ti > out.tmax[i]) out.tmax[i] = ti;
          if (ti < out.tmin[i]) out.tmin[i] = ti;
          out.tsum[i] += ti;
          out.rsum[i] += saturationDensity(ti);
        }
        const sol = Math.floor(j / sps);
        if (Number.isNaN(out.solLs[sol])) out.solLs[sol] = lsY[j];
        if (ts < out.solMin[sol]) out.solMin[sol] = ts;
        if (ts > out.solMax[sol]) out.solMax[sol] = ts;
        if (probeIdx >= 0) {
          const tp = temp[probeIdx];
          thresholds.forEach((thr, q) => {
            if (prevProbe < thr && tp >= thr) out.ups[q] += 1;
            if (tp >= thr) out.hours[q] += dt / 3600;
          });
          if (tp > out.probeMax[sol]) out.probeMax[sol] = tp;
          prevProbe = tp;
        }
      }
    }
    if (equilibrate && !last) {
      // the deep ground relaxes over tens of Mars years; start the next year at the equilibrium mean
      for (let i = 0; i < n1; i++) temp[i] += (yearSum[0] - yearSum[i]) / stepsYear;
    }
  }
  const tMean = out.tsum.map((v) => v / stepsYear);
  const rhoSatMean = out.rsum.map((v) => v / stepsYear);
  return {
    depth: z,
    surfaceMin: out.smin,
    surfaceMax: out.smax,
    surfaceMean: out.ssum / stepsYear,
    tMax: out.tmax,
    tMin: out.tmin,
    tMean,
    rhoSatMean,
    sols: { ls: out.solLs, surfMin: out.solMin, surfMax: out.solMax, probeMax: out.probeMax },
    probe: probeIdx >= 0 ? { depth: z[probeIdx], cycles: out.ups, hoursAbove: out.hours, thresholds } : null,
  };
}
