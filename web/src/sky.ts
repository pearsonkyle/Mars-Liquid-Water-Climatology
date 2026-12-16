// The sky around Mars and Mars around the Sun, in the frame the globe is drawn in:
// +y is the orbit's north, +x the Sun's direction from Mars at Ls 90 (northern summer solstice).
// The star file is written by scripts/build_sky.py (src/marsclimate/frames.py does the rotation).
import { distanceAu, type OrbitParams } from "./model/orbit";

const RAD = Math.PI / 180;

export interface Sky {
  source: string;
  frame: string;
  maglim: number;
  stars: { xyz: number[]; mag: number[]; bv: (number | null)[] };
  /** Constellation figures: flat x, y, z lists, one per polyline. */
  lines: number[][];
  /** [name, x, y, z] of the brighter constellations. */
  labels: [string, number, number, number][];
}

export async function loadSky(): Promise<Sky> {
  const res = await fetch("data/sky.json");
  if (!res.ok) throw new Error(`data/sky.json: ${res.status}`);
  return (await res.json()) as Sky;
}

/** Direction from Mars to the Sun at solar longitude Ls (deg). */
export function sunDirection(lsDeg: number): [number, number, number] {
  return [Math.sin(lsDeg * RAD), 0, Math.cos(lsDeg * RAD)];
}

/** Mars's position (AU) relative to the Sun at solar longitude Ls. */
export function marsPosition(o: OrbitParams, lsDeg: number): [number, number, number] {
  const r = distanceAu(o, lsDeg);
  const [x, y, z] = sunDirection(lsDeg);
  return [-r * x, -r * y, -r * z];
}

/** The spin axis, fixed among the stars: tilted from the orbit's north toward the Sun at Ls 90. */
export function spinAxis(obliquityDeg: number): [number, number, number] {
  return [Math.sin(obliquityDeg * RAD), Math.cos(obliquityDeg * RAD), 0];
}

/** Northern-hemisphere season at a solar longitude. */
export function seasonOf(lsDeg: number): string {
  const ls = ((lsDeg % 360) + 360) % 360;
  return ["northern spring", "northern summer", "northern autumn", "northern winter"][Math.floor(ls / 90)];
}

/**
 * B-V colour index to a display colour (0..1): Ballesteros' temperature, a black-body fit, then pulled toward white.
 * From the Exoplanet Science Lab's sky renderer (src/sky/renderer.js, bvToRgb).
 */
export function bvToRgb(bvIn: number | null, whiten = 0.08): [number, number, number] {
  let bv = bvIn !== null && bvIn > -1 && bvIn < 5 ? bvIn : 0.6;
  bv = Math.max(-0.4, Math.min(2.0, bv));
  const t = 46 * (1 / (0.92 * bv + 1.7) + 1 / (0.92 * bv + 0.62));
  const r = t <= 66 ? 255 : 329.698727446 * Math.pow(t - 60, -0.1332047592);
  const g = t <= 66 ? 99.4708025861 * Math.log(t) - 161.1195681661 : 288.1221695283 * Math.pow(t - 60, -0.0755148492);
  const b = t >= 66 ? 255 : t <= 19 ? 0 : 138.5177312231 * Math.log(t - 10) - 305.0447927307;
  const m = Math.max(r, g, b, 1);
  return [r, g, b].map((v) => whiten + ((1 - whiten) * Math.max(0, Math.min(255, v))) / m) as [number, number, number];
}
