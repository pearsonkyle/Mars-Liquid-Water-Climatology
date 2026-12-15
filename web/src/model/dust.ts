// Port of src/marsclimate/dust.py: delta-Eddington two-stream sunlight through one dust layer
// (Joseph, Wiscombe & Weinman 1976; Meador & Weaver 1980) and the dust's thermal glow.
export const DIFFUSIVITY = 1.66;

export interface Dust {
  tau: number;
  ssa: number;
  g: number;
  irRatio: number;
}

export const dust = (tau: number): Dust => ({ tau, ssa: 0.92, g: 0.68, irRatio: 0.25 });

export const DUST_SCENARIOS: Record<string, number> = { clear: 0.1, typical: 0.5, dusty: 1.0, storm: 3.0 };

export function checkDust(d: Dust): void {
  if (!(Number.isFinite(d.tau) && d.tau >= 0)) throw new RangeError("tau must be >= 0");
  if (!(d.ssa >= 0 && d.ssa <= 1)) throw new RangeError("ssa must be within [0, 1]");
  if (!(d.g > -1 && d.g < 1)) throw new RangeError("g must be within (-1, 1)");
  if (!(d.irRatio >= 0)) throw new RangeError("ir_ratio must be >= 0");
}

export const irEmissivity = (d: Dust): number => 1 - Math.exp(-DIFFUSIVITY * d.irRatio * d.tau);

export interface Split {
  surface: number;
  atmosphere: number;
  reflected: number;
}

/** Solve A x = b in place (Gaussian elimination with partial pivoting). */
function solveDense(a: Float64Array[], b: Float64Array): Float64Array {
  const n = b.length;
  for (let k = 0; k < n; k++) {
    let p = k;
    for (let i = k + 1; i < n; i++) if (Math.abs(a[i][k]) > Math.abs(a[p][k])) p = i;
    if (p !== k) {
      [a[k], a[p]] = [a[p], a[k]];
      const t = b[k]; b[k] = b[p]; b[p] = t;
    }
    const piv = a[k][k];
    for (let i = k + 1; i < n; i++) {
      const f = a[i][k] / piv;
      if (f === 0) continue;
      const ai = a[i], ak = a[k];
      for (let j = k; j < n; j++) ai[j] -= f * ak[j];
      b[i] -= f * b[k];
    }
  }
  const x = new Float64Array(n);
  for (let i = n - 1; i >= 0; i--) {
    let s = b[i];
    for (let j = i + 1; j < n; j++) s -= a[i][j] * x[j];
    x[i] = s / a[i][i];
  }
  return x;
}

export function twoStream(tau: number, ssa: number, g: number, mu0: number, albedo: number, n = 400): Split {
  if (mu0 <= 0) return { surface: 0, atmosphere: 0, reflected: 0 };
  if (tau <= 0) return { surface: 1 - albedo, atmosphere: 0, reflected: albedo };
  const f = g * g;
  const tauS = (1 - ssa * f) * tau;
  const w = ((1 - f) * ssa) / (1 - ssa * f);
  const gs = g / (1 + g);
  const g1 = (7 - w * (4 + 3 * gs)) / 4;
  const g2 = -(1 - w * (4 - 3 * gs)) / 4;
  const g3 = (2 - 3 * gs * mu0) / 4;
  const g4 = 1 - g3;
  const h = tauS / n;
  const src = (i: number) => w * Math.exp(-(i * h) / mu0);
  const size = 2 * (n + 1);
  const a = Array.from({ length: size }, () => new Float64Array(size));
  const b = new Float64Array(size);
  const up = (i: number) => i;
  const dn = (i: number) => n + 1 + i;
  let row = 0;
  for (let i = 0; i < n; i++) {
    const s = 0.5 * (src(i) + src(i + 1));
    a[row][up(i + 1)] += 1 - 0.5 * h * g1;
    a[row][up(i)] += -1 - 0.5 * h * g1;
    a[row][dn(i + 1)] += 0.5 * h * g2;
    a[row][dn(i)] += 0.5 * h * g2;
    b[row] = -h * g3 * s;
    row++;
    a[row][dn(i + 1)] += 1 + 0.5 * h * g1;
    a[row][dn(i)] += -1 + 0.5 * h * g1;
    a[row][up(i + 1)] += -0.5 * h * g2;
    a[row][up(i)] += -0.5 * h * g2;
    b[row] = h * g4 * s;
    row++;
  }
  const directBottom = mu0 * Math.exp(-tauS / mu0);
  a[row][dn(0)] = 1;
  row++;
  a[row][up(n)] = 1;
  a[row][dn(n)] = -albedo;
  b[row] = albedo * directBottom;
  const sol = solveDense(a, b);
  const downBottom = sol[dn(n)] + directBottom;
  const surface = ((1 - albedo) * downBottom) / mu0;
  const reflected = sol[up(0)] / mu0;
  return { surface, atmosphere: 1 - surface - reflected, reflected };
}

/** Two-stream results tabulated in mu for a set of albedos (same 41-point table, n=120, as the Python). */
export class SunlightTable {
  private readonly mus: number;
  private readonly tables = new Map<number, { s: Float64Array; a: Float64Array }>();
  constructor(d: Dust, albedos: number[], nMu = 41) {
    this.mus = nMu;
    for (const alb of new Set(albedos)) {
      const s = new Float64Array(nMu), a = new Float64Array(nMu);
      for (let j = 0; j < nMu; j++) {
        const r = twoStream(d.tau, d.ssa, d.g, j / (nMu - 1), alb, 120);
        s[j] = r.surface;
        a[j] = r.atmosphere;
      }
      this.tables.set(alb, { s, a });
    }
  }
  private look(key: "s" | "a", mu: number, albedo: number): number {
    const t = this.tables.get(albedo);
    if (!t) throw new RangeError("albedo not in table");
    const x = Math.min(Math.max(mu, 0), 1) * (this.mus - 1);
    const j = Math.min(Math.floor(x), this.mus - 2);
    const f = x - j;
    return t[key][j] * (1 - f) + t[key][j + 1] * f;
  }
  surface(mu: number, albedo: number): number {
    return this.look("s", mu, albedo);
  }
  atmosphere(mu: number, albedo: number): number {
    return this.look("a", mu, albedo);
  }
}
