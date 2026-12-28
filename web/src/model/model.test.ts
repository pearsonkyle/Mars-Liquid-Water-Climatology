// The browser model must reproduce the Python model (scripts/make_web_reference.py) and the exact limits
// the Python tests check (tests/test_dust.py, tests/test_ice.py).
import { describe, expect, it } from "vitest";
import { dust, twoStream } from "./dust";
import {
  DEFAULT_HUMIDITY, HUMIDITY_TABLES, equilibriumIceDepth, R_VAPOR, atmosphericVaporPressure, waterColumnForObliquity,
  saturationPressure,
} from "./ice";
import { runModel } from "./thermal";
import { runCase } from "./analyze";
import ref from "./reference.json";

describe("dust two-stream", () => {
  it("matches the Python solver", () => {
    for (const r of ref.two_stream) {
      const s = twoStream(r.tau, 0.92, 0.68, r.mu0, r.albedo, 120);
      expect(s.surface).toBeCloseTo(r.surface, 9);
      expect(s.reflected).toBeCloseTo(r.reflected, 9);
    }
  });
  it("is Beer-Lambert for a pure absorber over a black surface", () => {
    for (const mu0 of [0.2, 0.5, 1]) expect(twoStream(0.8, 0, 0, mu0, 0).surface).toBeCloseTo(Math.exp(-0.8 / mu0), 6);
  });
  it("conserves energy for conservative scattering", () => {
    const s = twoStream(1, 1, 0.68, 0.7, 0.2);
    expect(Math.abs(s.atmosphere)).toBeLessThan(2e-3);
  });
});

describe("ice", () => {
  it("vapour pressure at 273.16 K is the triple point", () => {
    expect(saturationPressure(273.16)).toBeCloseTo(611.65, 0);
  });
  it("uses the same water-vapour tables as the Python model", () => {
    expect(HUMIDITY_TABLES).toEqual(ref.humidity);
    expect(DEFAULT_HUMIDITY).toBe(ref.default_humidity);
    expect(waterColumnForObliquity(35)).toBeCloseTo(128, 9);
    expect(() => waterColumnForObliquity(25, "damp")).toThrow(RangeError);
  });
  it("finds the depth by linear interpolation", () => {
    expect(equilibriumIceDepth([0, 1, 2], [3, 2, 1], 1.5)).toBeCloseTo(1.5, 12);
    expect(equilibriumIceDepth([0, 1], [1, 0.5], 2)).toBe(0);
    expect(equilibriumIceDepth([0, 1], [3, 2], 1)).toBeNaN();
  });
});

describe("thermal model against the Python model", () => {
  for (const c of ref.cases) {
    it(c.name, () => {
      const orbit = { obliquity: c.obl, eccentricity: 0.0934, lsPerihelion: c.lsp };
      const col = { latitude: c.lat, albedo: c.albedo, thermalInertia: c.ti, dust: c.tau > 0 ? dust(c.tau) : null };
      const opts = { years: ref.years, stepsPerSol: ref.steps_per_sol };
      const dry = runModel(orbit, col, opts);
      expect(dry.surfaceMin).toBeCloseTo(c.surface_min, 6);
      expect(dry.surfaceMean).toBeCloseTo(c.surface_mean, 6);
      expect(dry.surfaceMax).toBeCloseTo(c.surface_max, 6);
      c.t_max_depth.forEach((v, i) => expect(dry.tMax[i]).toBeCloseTo(v, 6));
      const rhoAtm = atmosphericVaporPressure(waterColumnForObliquity(c.obl)) / (R_VAPOR * dry.surfaceMean);
      const z = equilibriumIceDepth(dry.depth, dry.rhoSatMean, rhoAtm);
      if (c.z_ice === null) expect(z).toBeNaN();
      else expect(z).toBeCloseTo(c.z_ice, 6);
      const buried = runModel(orbit, { ...col, iceDepth: 0.02 }, { ...opts, probeDepth: 0.02 });
      expect(buried.probe?.cycles).toEqual(c.buried_cycles);
      expect(Math.max(...buried.sols.probeMax)).toBeCloseTo(c.buried_tmax, 6);
    });
  }
});

describe("runCase", () => {
  it("rejects input outside the model's range", () => {
    const base = { obliquity: 25.19, eccentricity: 0.0934, lsPerihelion: 251, latitude: 40, albedo: 0.25,
      thermalInertia: 250, elevation: 0, dust: null, years: 1, stepsPerSol: 24 };
    expect(() => runCase({ ...base, latitude: 95 })).toThrow(RangeError);
    expect(() => runCase({ ...base, thermalInertia: 0 })).toThrow(RangeError);
    expect(() => runCase({ ...base, dust: dust(20) })).toThrow(RangeError);
  });
});
