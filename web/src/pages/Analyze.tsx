import { useEffect, useMemo, useRef, useState } from "react";
import type { CaseParams, CaseResult } from "../model/analyze";
import { dust as makeDust, DUST_SCENARIOS } from "../model/dust";
import { YEAR_SOLS } from "../model/orbit";
import { CODE, BRAIN_CORAL_REPO } from "../links";
import { hrefFor } from "../router";
import { LineChart, niceTicks } from "./charts";

// Surface presets. Thermal inertia and albedo for brain terrain sites from THEMIS are being derived in a
// separate analysis; until they land, use the presets or type the values you have.
const SURFACES: Record<string, { label: string; ti: number; albedo: number }> = {
  nominal: { label: "Nominal regolith (TI 250, A 0.25)", ti: 250, albedo: 0.25 },
  dusty: { label: "Dusty, fine-grained (TI 100, A 0.28)", ti: 100, albedo: 0.28 },
  rocky: { label: "Rocky or indurated (TI 400, A 0.18)", ti: 400, albedo: 0.18 },
  custom: { label: "Custom (e.g. a THEMIS value)", ti: 250, albedo: 0.25 },
};

const C = { max: "#e8742c", mean: "#c8ccd2", min: "#2a78d6", ice: "#3ddc84" };

interface Form {
  latitude: number; obliquity: number; lsPerihelion: number; eccentricity: number;
  surface: string; thermalInertia: number; albedo: number; elevation: number;
  dust: string; tau: number; years: number; stepsPerSol: number;
}

const DEFAULT: Form = {
  latitude: 40, obliquity: 25.19, lsPerihelion: 251, eccentricity: 0.0934, surface: "nominal",
  thermalInertia: 250, albedo: 0.25, elevation: -3000, dust: "none", tau: 0.5, years: 3, stepsPerSol: 48,
};

const LIMITS: Record<keyof Omit<Form, "surface" | "dust">, [number, number, string]> = {
  latitude: [-90, 90, "Latitude (°)"],
  obliquity: [0, 60, "Axial tilt (°)"],
  lsPerihelion: [0, 360, "Ls of perihelion (°)"],
  eccentricity: [0, 0.2, "Eccentricity"],
  thermalInertia: [20, 3000, "Thermal inertia (J m⁻² K⁻¹ s⁻½)"],
  albedo: [0, 1, "Albedo"],
  elevation: [-9000, 22000, "Elevation (m)"],
  tau: [0, 10, "Dust optical depth τ"],
  years: [1, 10, "Years simulated"],
  stepsPerSol: [12, 192, "Steps per sol"],
};

export function validate(f: Form): string | null {
  for (const [k, [lo, hi, label]] of Object.entries(LIMITS)) {
    const v = f[k as keyof typeof LIMITS];
    if (!Number.isFinite(v) || v < lo || v > hi) return `${label} must be between ${lo} and ${hi}.`;
  }
  return null;
}

function toParams(f: Form): CaseParams {
  const tau = f.dust === "none" ? 0 : f.dust === "custom" ? f.tau : DUST_SCENARIOS[f.dust];
  return {
    latitude: f.latitude, obliquity: f.obliquity, lsPerihelion: f.lsPerihelion, eccentricity: f.eccentricity,
    albedo: f.albedo, thermalInertia: f.thermalInertia, elevation: f.elevation,
    dust: tau > 0 ? makeDust(tau) : null, years: Math.round(f.years), stepsPerSol: Math.round(f.stepsPerSol),
  };
}

/** The same run from the command line, so a result on this page can be reproduced in Python. */
export function pythonCommand(p: CaseParams): string {
  const dust = p.dust ? ` --tau ${p.dust.tau}` : "";
  return [
    `python scripts/surface_temperature.py --lat ${p.latitude} --obliquity ${p.obliquity} --perihelion ${p.lsPerihelion} \\`,
    `    --eccentricity ${p.eccentricity} --albedo ${p.albedo} --inertia ${p.thermalInertia} --dust none${dust} \\`,
    `    --years ${p.years} --steps ${p.stepsPerSol}`,
  ].join("\n");
}

const fmtK = (v: number) => (Number.isFinite(v) ? `${v.toFixed(1)} K` : "–");
const fmtDepth = (z: number) => (!Number.isFinite(z) ? "none in 12 m" : z < 1 ? `${(z * 100).toFixed(1)} cm` : `${z.toFixed(2)} m`);

function downloadCsv(p: CaseParams, r: CaseResult) {
  const lines = [`# Mars Liquid Water Climatology, Analyze page. Inputs: ${JSON.stringify(p)}`];
  lines.push("depth_m,t_min_K,t_mean_K,t_max_K");
  r.dry.depth.forEach((z, i) => lines.push([z, r.dry.tMin[i], r.dry.tMean[i], r.dry.tMax[i]].map((v) => +v.toFixed(5)).join(",")));
  lines.push("", "sol,ls_deg,surface_min_K,surface_max_K,ice_2cm_max_K");
  r.dry.sols.ls.forEach((ls, i) =>
    lines.push([i, ls, r.dry.sols.surfMin[i], r.dry.sols.surfMax[i], r.buried.sols.probeMax[i]].map((v) => +(+v).toFixed(4)).join(",")));
  const url = URL.createObjectURL(new Blob([lines.join("\n")], { type: "text/csv" }));
  const a = document.createElement("a");
  a.href = url;
  a.download = `mars_thermal_lat${p.latitude}_obl${p.obliquity}.csv`;
  a.click();
  URL.revokeObjectURL(url);
}

function Field({ k, form, set }: { k: keyof typeof LIMITS; form: Form; set: (f: Form) => void }) {
  const [lo, hi, label] = LIMITS[k];
  return (
    <label>
      {label}
      <input type="number" min={lo} max={hi} step="any" value={form[k]}
        onChange={(e) => set({ ...form, [k]: e.target.value === "" ? NaN : Number(e.target.value) })} />
    </label>
  );
}

export default function Analyze() {
  const [form, setForm] = useState<Form>(DEFAULT);
  const [run, setRun] = useState<{ p: CaseParams; r: CaseResult; ms: number } | null>(null);
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const worker = useRef<Worker | null>(null);

  useEffect(() => {
    const w = new Worker(new URL("../model/worker.ts", import.meta.url), { type: "module" });
    worker.current = w;
    return () => w.terminate();
  }, []);

  const start = (f: Form) => {
    const problem = validate(f);
    if (problem) return setError(problem);
    const w = worker.current;
    if (!w) return;
    const p = toParams(f);
    setError(null);
    setBusy(true);
    w.onmessage = (ev) => {
      setBusy(false);
      if (ev.data.ok) setRun({ p, r: ev.data.result, ms: ev.data.ms });
      else setError(ev.data.error);
    };
    w.postMessage(p);
  };
  useEffect(() => {
    const t = setTimeout(() => start(DEFAULT), 50);
    return () => clearTimeout(t);
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  const setSurface = (key: string) => {
    const s = SURFACES[key];
    setForm(key === "custom" ? { ...form, surface: key } : { ...form, surface: key, thermalInertia: s.ti, albedo: s.albedo });
  };

  return (
    <main className="page">
      <h1>Analyze: ground temperature and ice for any place and climate</h1>
      <p>
        Runs the same 1D thermal model as the Python package, in your browser: nothing is uploaded. It computes
        the ground temperature from the surface to 12 m through a Mars year, the depth at which ground ice is
        stable, and how often ice 2 cm down warms past 250 K and 273 K. Each equation is on the{" "}
        <a href={hrefFor("methods")}>Methods</a> page; the browser version is checked against the Python model to
        a millionth of a kelvin (<a href={`${CODE}/web/src/model/model.test.ts`}>tests</a>).
      </p>
      <div className="analyze">
        <form className="form" onSubmit={(e) => { e.preventDefault(); start(form); }}>
          <div className="row2"><Field k="latitude" form={form} set={setForm} /><Field k="elevation" form={form} set={setForm} /></div>
          <div className="row2"><Field k="obliquity" form={form} set={setForm} /><Field k="lsPerihelion" form={form} set={setForm} /></div>
          <Field k="eccentricity" form={form} set={setForm} />
          <label>
            Surface
            <select value={form.surface} onChange={(e) => setSurface(e.target.value)}>
              {Object.entries(SURFACES).map(([k, s]) => <option key={k} value={k}>{s.label}</option>)}
            </select>
          </label>
          {form.surface === "custom" && (
            <div className="row2"><Field k="thermalInertia" form={form} set={setForm} /><Field k="albedo" form={form} set={setForm} /></div>
          )}
          <label>
            Dust
            <select value={form.dust} onChange={(e) => setForm({ ...form, dust: e.target.value })}>
              <option value="none">None (clear sky)</option>
              {Object.entries(DUST_SCENARIOS).map(([k, t]) => <option key={k} value={k}>{k} (τ {t})</option>)}
              <option value="custom">Custom τ</option>
            </select>
          </label>
          {form.dust === "custom" && <Field k="tau" form={form} set={setForm} />}
          <div className="row2"><Field k="years" form={form} set={setForm} /><Field k="stepsPerSol" form={form} set={setForm} /></div>
          <button className="run" type="submit" disabled={busy}>{busy ? "Running…" : "Run model"}</button>
          {error && <p className="err" role="alert">{error}</p>}
          <p className="hint">
            Starts at today's orbit (tilt 25.19°, perihelion Ls 251°) at 40°N in the northern lowlands. Try tilt 35°
            and perihelion 71° for a high-tilt past. Thermal inertia from THEMIS for brain terrain sites is being
            added; meanwhile choose Custom and enter a value. Brain terrain itself:{" "}
            <a href={BRAIN_CORAL_REPO}>Mars-Brain-Coral-Network</a>.
          </p>
        </form>
        <section aria-live="polite">{run ? <Results {...run} /> : <p className="hint">Running the default case…</p>}</section>
      </div>
    </main>
  );
}

function Results({ p, r, ms }: { p: CaseParams; r: CaseResult; ms: number }) {
  const [copied, setCopied] = useState(false);
  const iceMax = r.wet ? Math.max(...r.wet.sols.probeMax) : NaN;
  const cyc = r.buried.probe!;
  const buriedMax = Math.max(...r.buried.sols.probeMax);
  const depthAxis = { min: 0.002, max: 12, ticks: [0.002, 0.01, 0.1, 1, 10], log: true, invert: true, label: "depth (m, log scale)",
    fmt: (v: number) => (v < 0.01 ? `${v * 1000} mm` : v < 1 ? `${v * 100} cm` : `${v} m`) };
  const allT = [...r.dry.tMin.slice(1), ...r.dry.tMax.slice(1)];
  const tLo = Math.floor(Math.min(...allT, r.dry.surfaceMin) / 10) * 10, tHi = Math.ceil(Math.max(...allT, 280) / 10) * 10;
  const sub = useMemo(() => {
    const z = Array.from(r.dry.depth.slice(1));
    return { z, min: Array.from(r.dry.tMin.slice(1)), mean: Array.from(r.dry.tMean.slice(1)), max: Array.from(r.dry.tMax.slice(1)) };
  }, [r]);
  const sols = Array.from({ length: r.dry.sols.ls.length }, (_, i) => i);
  const yLo = Math.floor(Math.min(...r.dry.sols.surfMin) / 10) * 10;
  const yHi = Math.ceil(Math.max(...r.dry.sols.surfMax, 280) / 10) * 10;
  return (
    <>
      <div className="tiles">
        <div className="tile"><div className="k">Surface, annual min / mean / max</div><div className="v">{r.dry.surfaceMin.toFixed(0)} / {r.dry.surfaceMean.toFixed(0)} / {r.dry.surfaceMax.toFixed(0)} <small>K</small></div></div>
        <div className="tile"><div className="k">Equilibrium ice table</div><div className="v">{fmtDepth(r.zIce)}</div></div>
        <div className="tile"><div className="k">Warmest at the ice table</div><div className="v">{fmtK(iceMax)}</div></div>
        <div className="tile"><div className="k">Ice 2 cm down passes 250 K</div><div className="v">{cyc.cycles[1]} <small>times a year (273 K: {cyc.cycles[0]})</small></div></div>
        <div className="tile"><div className="k">Surface pressure</div><div className="v">{r.pressure.toFixed(0)} <small>Pa</small></div></div>
      </div>
      <LineChart
        title="Temperature with depth over the year (dry ground)"
        x={{ min: tLo, max: tHi, ticks: niceTicks(tLo, tHi), label: "temperature (K)" }}
        y={depthAxis}
        series={[
          { name: "annual maximum", color: C.max, x: sub.max, y: sub.z },
          { name: "annual mean", color: C.mean, x: sub.mean, y: sub.z, dash: "5 4" },
          { name: "annual minimum", color: C.min, x: sub.min, y: sub.z },
        ]}
        refs={[
          ...(Number.isFinite(r.zIce) && r.zIce > 0.002 ? [{ at: r.zIce, label: `ice table ${fmtDepth(r.zIce)}`, vertical: false }] : []),
          { at: 250, label: "250 K", vertical: true },
          { at: 273, label: "273 K", vertical: true },
        ]}
        hover={(_t, z) => {
          const i = sub.z.reduce((best, v, k) => (Math.abs(Math.log(v / z)) < Math.abs(Math.log(sub.z[best] / z)) ? k : best), 0);
          return `${fmtDepth(sub.z[i])}: ${sub.min[i].toFixed(1)} to ${sub.max[i].toFixed(1)} K, mean ${sub.mean[i].toFixed(1)} K`;
        }}
      />
      <LineChart
        title="Through the last simulated Mars year"
        x={{ min: 0, max: Math.ceil(YEAR_SOLS), ticks: [0, 100, 200, 300, 400, 500, 600], label: "sol of the year (from northern spring equinox)" }}
        y={{ min: yLo, max: yHi, ticks: niceTicks(yLo, yHi), label: "temperature (K)" }}
        series={[
          { name: "surface, daily maximum", color: C.max, x: sols, y: r.dry.sols.surfMax },
          { name: "surface, daily minimum", color: C.min, x: sols, y: r.dry.sols.surfMin },
          { name: "ice 2 cm down, daily maximum", color: C.ice, x: sols, y: r.buried.sols.probeMax },
        ]}
        refs={[{ at: 250, label: "250 K", vertical: false }, { at: 273, label: "273 K", vertical: false }]}
        hover={(s) => {
          const i = Math.max(0, Math.min(sols.length - 1, Math.round(s)));
          return `sol ${i}, Ls ${r.dry.sols.ls[i].toFixed(0)}°: surface ${r.dry.sols.surfMin[i].toFixed(0)}–${r.dry.sols.surfMax[i].toFixed(0)} K, ice at 2 cm ≤ ${r.buried.sols.probeMax[i].toFixed(0)} K`;
        }}
      />
      <p className="hint">
        Ice placed 2 cm down peaks at {buriedMax.toFixed(1)} K. The equilibrium ice table uses the assumed water
        vapour for a {p.obliquity}° tilt{p.elevation ? `, scaled by surface pressure at ${p.elevation} m` : ""}. Run
        took {(ms / 1000).toFixed(1)} s.
      </p>
      <div className="actions">
        <button type="button" onClick={() => downloadCsv(p, r)}>Download CSV</button>
        <button type="button" onClick={() => navigator.clipboard?.writeText(pythonCommand(p)).then(() => setCopied(true))}>
          {copied ? "Copied" : "Copy the Python command"}
        </button>
      </div>
      <pre>{pythonCommand(p)}</pre>
    </>
  );
}
