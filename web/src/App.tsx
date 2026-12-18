import { Suspense, useEffect, useMemo, useRef, useState } from "react";
import {
  bandCycles,
  bandSummary,
  cyclesPrefix,
  decodeState,
  findCase,
  loadData,
  loadAges,
  loadHistory,
  loadMaps,
  northIceEdge,
  stateKey,
  type Maps,
  type Threshold,
  type AgeEntry,
  type Band,
  type Detections,
  type History,
  type IceData,
} from "./data";
import { Globe, type Layers } from "./Globe";
import { OrbitView } from "./OrbitView";
import { loadSky, type Sky } from "./sky";
import { RAMPS } from "./colors";
import { Legend, type Shading } from "./Legend";
import { Profile, type Cumulative } from "./Profile";
import { SPEEDS, Timeline } from "./Timeline";

const PERIHELIA = [
  { value: 251, label: "Today", hint: "Perihelion in southern summer (Ls 251°)" },
  { value: 71, label: "Flipped", hint: "Perihelion in northern summer (Ls 71°)" },
];

const LAYER_LABELS: { key: keyof Layers; label: string }[] = [
  { key: "ice", label: "Shallow ice below 250 K" },
  { key: "cycles", label: "Freeze–thaw cycles" },
  { key: "bands", label: "Brain terrain bands" },
  { key: "confirmed", label: "Confirmed detections" },
  { key: "candidates", label: "Candidate detections" },
  { key: "relief", label: "Relief shading from elevation" },
  { key: "sky", label: "Stars and constellations" },
];

type View = "globe" | "orbit";
const TODAY_ECCENTRICITY = 0.0934;

const bandName = (b: Band) => (b.name === "north" ? "N band" : "S band");
const bandSpan = (b: Band) => {
  const [lo, hi] = b.range.map(Math.abs).sort((p, q) => p - q);
  return `${lo.toFixed(1)}–${hi.toFixed(1)}°${b.name === "north" ? "N" : "S"}`;
};

export function App() {
  const [data, setData] = useState<{ ice: IceData; detections: Detections } | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [obliquity, setObliquity] = useState(25.19);
  const [perihelion, setPerihelion] = useState(251);
  const [spinning, setSpinning] = useState(true);
  const [flatLight, setFlatLight] = useState(false);
  const [layers, setLayers] = useState<Layers>({ ice: true, cycles: true, bands: true, confirmed: true, candidates: true, sky: true, relief: true });
  const [view, setView] = useState<View>("globe");
  const [sky, setSky] = useState<Sky | null>(null);
  const [history, setHistory] = useState<History | null>(null);
  const [maps, setMaps] = useState<Maps | null>(null);
  const [ages, setAges] = useState<AgeEntry[]>([]);
  const [threshold, setThreshold] = useState<Threshold>(250);
  const [shading, setShading] = useState<Shading>("climate");
  const [position, setPosition] = useState<number | null>(null);
  const [playing, setPlaying] = useState(false);
  const [speed, setSpeed] = useState(SPEEDS[1].kyrPerSecond);
  const posRef = useRef<number | null>(null);
  const sunLabel = useRef<HTMLParagraphElement>(null);
  posRef.current = position;

  useEffect(() => {
    loadData().then(setData).catch((e: unknown) => setError(String(e)));
    // The globe works without the history, so a failure here only hides the timeline.
    loadHistory().then(setHistory).catch(() => setHistory(null));
    loadMaps().then(setMaps).catch(() => setMaps(null));
    // Dated surfaces are an extra row on the timeline: without them the row is left out.
    loadAges().then(setAges).catch(() => setAges([]));
    // The stars are decoration: without them the scene is drawn on black.
    loadSky().then(setSky).catch(() => setSky(null));
  }, []);

  useEffect(() => {
    if (!playing || !history) return;
    const last = history.frames.length - 1;
    let raf = 0;
    let prev = performance.now();
    const tick = (now: number) => {
      const dt = Math.min(0.1, (now - prev) / 1000);
      prev = now;
      const next = (posRef.current ?? 0) + (dt * speed) / history.frame_kyr;
      if (next >= last) {
        setPosition(last);
        setPlaying(false);
        return;
      }
      setPosition(next);
      raf = requestAnimationFrame(tick);
    };
    raf = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(raf);
  }, [playing, speed, history]);

  // Hooks for scripted capture (web/scripts/capture.cjs): jump to a frame or a single climate.
  useEffect(() => {
    const w = window as unknown as Record<string, unknown>;
    w.__explorer = {
      seek: (p: number) => { setPlaying(false); setPosition(p); },
      climate: (o: number, lp: number) => { setPlaying(false); setPosition(null); setObliquity(o); setPerihelion(lp); },
      spin: (on: boolean) => setSpinning(on),
      flatLight: (on: boolean) => setFlatLight(on),
      view: (v: View) => setView(v),
    };
  }, []);

  const states = useMemo(
    () => (history ? history.frames.map((f) => decodeState(f[stateKey(threshold)])) : []),
    [history, threshold],
  );
  const prefix = useMemo(() => (history ? cyclesPrefix(states, history.lat.length) : null), [history, states]);
  const iceCase = useMemo(() => (data ? findCase(data.ice, perihelion, obliquity) : undefined), [data, perihelion, obliquity]);
  const caseCodes = useMemo(() => (iceCase ? decodeState(iceCase[stateKey(threshold)]) : null), [iceCase, threshold]);
  const mapProp = useMemo(() => {
    if (!maps || shading === "climate") return null;
    const key = shading === "cycles" ? `cycles_${threshold}` : shading === "water" ? "water_cm" : "pressure";
    const layer = maps.layers[key];
    return layer ? { layer, ramp: RAMPS[shading], cols: maps.lon.length, rows: maps.lat.length } : null;
  }, [maps, shading, threshold]);

  if (error) return <main className="message">Could not load data: {error}</main>;
  if (!data) return <main className="message">Loading Mars…</main>;

  const { bands } = data.detections;
  const bandCounts = bands
    .map((b) => `${b.name}: ${b.confirmed} confirmed and ${b.candidates ?? 0} candidates in the hemisphere`)
    .join("; ");
  const inHistory = history !== null && position !== null;
  const idx = inHistory ? Math.min(history.frames.length - 1, Math.floor(position)) : 0;
  const frame = inHistory ? history.frames[idx] : null;
  const next = inHistory ? history.frames[Math.min(history.frames.length - 1, idx + 1)] : null;
  // Interpolate the tilt between frames so the globe moves smoothly at slow speeds.
  const tilt = frame && next && position !== null ? frame.obl + (next.obl - frame.obl) * (position - idx) : obliquity;
  const codes = inHistory ? states[idx] : caseCodes;
  const lat = inHistory ? history.lat : data.ice.lat;
  const edge = codes ? northIceEdge(codes, lat) : undefined;

  const cumulative: Cumulative | undefined =
    inHistory && prefix
      ? {
          soFar: prefix[idx + 1],
          total: prefix[prefix.length - 1],
          marsYearsPerFrame: history.mars_years_per_frame,
          elapsedMyr: ((idx + 1) * history.frame_kyr) / 1000,
        }
      : undefined;
  const bandTotal = (b: Band) => {
    if (!cumulative) return null;
    let sum = 0;
    let n = 0;
    lat.forEach((l, i) => {
      if (l >= b.range[0] && l <= b.range[1]) {
        sum += cumulative.soFar[i];
        n += 1;
      }
    });
    return n ? (sum / n) * cumulative.marsYearsPerFrame : 0;
  };

  const togglePlay = () => {
    if (!history) return;
    if (!playing && (position === null || position >= history.frames.length - 1)) setPosition(0);
    setPlaying(!playing);
  };
  const leaveHistory = () => {
    setPlaying(false);
    setPosition(null);
  };
  const obliquityIndex = data.ice.obliquities.indexOf(obliquity);
  const planet = { obliquity: tilt, codes, lat, points: data.detections.points, bands, layers, spinning, flatLight, map: mapProp };
  const orbit = { obliquity: tilt, eccentricity: frame ? frame.e : TODAY_ECCENTRICITY, lsPerihelion: frame ? frame.lsp : perihelion };

  return (
    <div className="app">
      <section className="viewer" aria-label={view === "globe" ? "3D globe" : "Mars's orbit around the Sun"}>
        <Suspense fallback={null}>
          {view === "globe"
            ? <Globe {...planet} sky={sky} sunLabel={sunLabel} />
            : <OrbitView orbit={orbit} planet={planet} sky={sky} playing={spinning} />}
        </Suspense>
        <div className="segmented view-toggle" role="radiogroup" aria-label="View">
          {([["globe", "Globe"], ["orbit", "Orbit"]] as [View, string][]).map(([v, label]) => (
            <button key={v} role="radio" aria-checked={v === view} className={v === view ? "on" : ""} onClick={() => setView(v)}>
              {label}
            </button>
          ))}
        </div>
        {view === "globe" && <Legend bands={bands} showUnmodelled={Math.max(...lat) < 89} shading={mapProp ? shading : "climate"}
          threshold={threshold} maps={maps} />}
        {view === "globe" && !flatLight && <p className="sun" ref={sunLabel}><span className="sun-arrow">→</span> Sun</p>}
        {history && (
          <Timeline frames={history.frames} states={states} lat={history.lat} bands={bands} ages={ages} position={position}
            playing={playing} speed={speed} onSeek={(p) => { setPlaying(false); setPosition(p); }}
            onTogglePlay={togglePlay} onSpeed={setSpeed} />
        )}
      </section>
      <aside className="panel">
        <header>
          <h1>Brain terrain and Mars ground ice</h1>
          <p className="lede">
            Brain terrain clusters in mid-latitude bands in both hemispheres. Change the tilt, or play the last 20 million
            years, to see where shallow ice warms past 250 K and how many freeze–thaw cycles each band sees.
          </p>
        </header>

        <fieldset>
          <legend>Axial tilt (obliquity){inHistory ? ": following the timeline" : ""}</legend>
          <div className="slider-row">
            <input type="range" min={0} max={data.ice.obliquities.length - 1} step={1}
              value={obliquityIndex < 0 ? 0 : obliquityIndex} aria-label="Obliquity"
              onChange={(e) => { leaveHistory(); setObliquity(data.ice.obliquities[Number(e.target.value)]); }} />
            <output>{(inHistory ? tilt : obliquity).toFixed(1)}°</output>
          </div>
          <p className="hint">Today is 25.2°. Moving this slider leaves the timeline and shows one climate.</p>
        </fieldset>

        <fieldset>
          <legend>Season of closest approach to the Sun</legend>
          <div className="segmented" role="radiogroup">
            {PERIHELIA.map((p) => (
              <button key={p.value} role="radio" aria-checked={!inHistory && p.value === perihelion} title={p.hint}
                className={!inHistory && p.value === perihelion ? "on" : ""}
                onClick={() => { leaveHistory(); setPerihelion(p.value); }}>
                {p.label}
              </button>
            ))}
          </div>
        </fieldset>

        <fieldset>
          <legend>Freeze–thaw threshold</legend>
          <div className="segmented" role="radiogroup">
            {([250, 273] as Threshold[]).map((t) => (
              <button key={t} role="radio" aria-checked={t === threshold} className={t === threshold ? "on" : ""}
                onClick={() => setThreshold(t)}>
                {t} K{t === 250 ? " (thin films, brines)" : " (pure ice melts)"}
              </button>
            ))}
          </div>
          {threshold === 273 && (
            <p className="hint">With a dusty-average surface, ice in the top metre never reaches 273 K at any tilt, so
              this setting shows no cycles.</p>
          )}
        </fieldset>

        <fieldset>
          <legend>Globe shading</legend>
          <div className="segmented wrap" role="radiogroup">
            {([
              ["climate", "Climate at this moment"],
              ["cycles", "Cycles, 20 Myr"],
              ["water", "Ice water, top 1 m"],
              ["pressure", "Pressure above 611 Pa"],
            ] as [Shading, string][]).map(([k, label]) => (
              <button key={k} role="radio" aria-checked={k === shading} className={k === shading ? "on" : ""}
                disabled={k !== "climate" && !maps} onClick={() => setShading(k)}>
                {label}
              </button>
            ))}
          </div>
          <p className="hint">The three maps add elevation: low ground has more pressure and water vapour, so ice sits
            shallower there. They total the last 20 Myr and do not follow the timeline.</p>
        </fieldset>

        <dl className="stats">
          <div>
            <dt>Model: shallow ice reaches</dt>
            <dd>{edge === undefined ? "No N ice" : edge <= 0 ? "Equator" : `${edge.toFixed(0)}°N`}</dd>
          </div>
          {bands.map((b) => {
            const total = bandTotal(b);
            return (
              <div key={b.name}>
                <dt>{bandName(b)} ({bandSpan(b)})</dt>
                <dd>
                  {codes ? bandCycles(codes, lat, b.range).toFixed(0) : "–"}<span className="unit"> cycles/yr</span>
                  {total !== null && <small>{(total / 1e6).toFixed(2)} M so far</small>}
                </dd>
              </div>
            );
          })}
        </dl>
        <p className="stat-note">
          The ice edge is the model's. Impacts have exposed ice as far south as 39°N and 35°N today, so the
          model keeps ice too far poleward (<a href="#/methods/validation">why</a>).
        </p>

        <Profile rate={data.detections.rate} lat={lat} bands={bands} codes={codes} cumulative={cumulative} />

        <dl className="stats two">
          <div><dt>Detection rate in N band</dt><dd>{(bandSummary(data.detections.rate, bands[0].range).rate * 100).toFixed(1)}%</dd></div>
          <div><dt>Images searched</dt><dd>{data.detections.n_searched.toLocaleString()}</dd></div>
        </dl>

        <fieldset className="layers">
          <legend>Layers</legend>
          {LAYER_LABELS.map(({ key, label }) => (
            <label key={key}>
              <input type="checkbox" checked={layers[key]} onChange={() => setLayers({ ...layers, [key]: !layers[key] })} />
              {label}
            </label>
          ))}
          <label>
            <input type="checkbox" checked={spinning} onChange={() => setSpinning(!spinning)} />
            {view === "globe" ? "Rotate the planet" : "Move Mars along its orbit"}
          </label>
        </fieldset>

        <footer>
          A freeze–thaw cycle here is one warming crossing of 250 K by ice 2 cm below the surface, counted only where the
          equilibrium ice table is within 1 m. Model: 1D thermal model with an equilibrium ice table (<a href="https://github.com/pearsonkyle/Mars-Liquid-Water-Climatology">marsclimate</a>),
          checked against Vos et al. 2023 and Schorghofer 2007 in <code>docs/VALIDATION.md</code>. Obliquity history:
          Laskar et al. 2004 (IMCCE); each step blends the model runs by tilt and perihelion season rather than re-running
          the model. Detections: every confirmed one (green) and every candidate (yellow; paler and smaller when under 0.5% of
          the image is segmented, of which only a quarter to a third proved real when vetted). Bands: 5–95% of confirmed
          detections and the stronger candidates between 25° and 60° latitude ({bandCounts}). Basemap: Viking MDIM 2.1 colour mosaic (USGS). Stars: XHIP via d3-celestial, placed with Mars's own pole and orbit. Drag to turn, scroll to zoom.
        </footer>
      </aside>
    </div>
  );
}
