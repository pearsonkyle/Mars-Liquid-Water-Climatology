// How every number, layer and map on this site is made. Each method names its code, its inputs and how it was checked.
import { useEffect, useState, type ReactNode } from "react";
import { BRAIN_CORAL_REPO, BRAIN_CORAL_SITE, CODE, REPO, ROCK_REPO } from "../links";
import { hrefFor, METHOD_TABS, type MethodTab } from "../router";

const TAB_LABEL: Record<MethodTab, string> = {
  methods: "Methods", data: "Data sources", validation: "Validation", reproduce: "Reproduce", references: "References", cite: "How to cite",
};

const Code = ({ path }: { path: string }) => <a href={`${CODE}/${path}`} target="_blank" rel="noreferrer"><code>{path}</code></a>;

function Method({ id, title, used, children, code, check }: {
  id: string; title: string; used: string; children: ReactNode; code: string[]; check: ReactNode;
}) {
  return (
    <section className="method" id={id}>
      <h2>{title}</h2>
      <div className="meta"><span><b>Shown as:</b> {used}</span></div>
      {children}
      <div className="meta">
        <span><b>Code:</b> {code.length ? code.map((c, i) => <span key={c}>{i ? ", " : ""}<Code path={c} /></span>)
          : <a href={`${BRAIN_CORAL_REPO}/blob/main/climate/detections.py`} target="_blank" rel="noreferrer"><code>climate/detections.py</code> in Mars-Brain-Coral-Network</a>}</span>
        <span><b>Check:</b> {check}</span>
      </div>
    </section>
  );
}

function MethodsTab() {
  return (
    <>
      <p>
        Every number on this site comes from a 1D model of the ground: sunlight on a flat surface, heat conducted
        through 12 m of regolith, water vapour moving between the ground and the air, and the orbit of Mars over
        the last 20 million years. The sections below follow a number from sunlight to the globe. The Python
        package (<a href={REPO}>marsclimate</a>) is the reference; the <a href={hrefFor("analyze")}>Analyze</a> page
        runs a port of it in the browser that matches it to a millionth of a kelvin.
      </p>
      <Method id="orbit" title="1. Orbit and sunlight" used="the input to every temperature; the tilt and perihelion controls"
        code={["src/marsclimate/orbit.py", "web/src/model/orbit.ts"]} check={<>declination at solstice, distance extremes and a monotonic L<sub>s</sub> in <Code path="tests/test_orbit.py" /></>}>
        <p>Time is converted to solar longitude L<sub>s</sub> with Kepler's equation for eccentricity e and the solar longitude of perihelion L<sub>s,p</sub>.</p>
        <div className="eq">sin δ = sin ε · sin L<sub>s</sub> &nbsp;&nbsp; r = a(1 − e²) / (1 + e cos(L<sub>s</sub> − L<sub>s,p</sub>)) &nbsp;&nbsp; S = 1361 W m⁻² / r² &nbsp;&nbsp; μ = sin φ sin δ + cos φ cos δ cos h</div>
        <p>ε is the axial tilt (obliquity), a = 1.52366 AU, φ the latitude, h the hour angle; μ is set to zero at night.</p>
      </Method>
      <Method id="dust" title="2. Dust in the atmosphere" used="the dust choice on Analyze; the dust scenarios in docs/DUST.md"
        code={["src/marsclimate/dust.py", "web/src/model/dust.ts"]}
        check={<>clear-sky, Beer–Lambert and energy-conservation limits (<Code path="tests/test_dust.py" />); not compared with a GCM</>}>
        <p>One well-mixed dust layer of visible optical depth τ, single-scattering albedo 0.92 and asymmetry 0.68 (Wolff et al. 2009), solved with the delta-Eddington two-stream method (Joseph et al. 1976; Meador &amp; Weaver 1980). It splits sunlight into what the ground absorbs, what the dust absorbs and what is reflected. Dust re-emits what it absorbs at once, half of it downward:</p>
        <div className="eq">F<sub>dust</sub> = ½ ⟨S μ a<sub>dust</sub>⟩<sub>sol</sub> + ½ ε<sub>dust</sub> ⟨ε σ T<sub>s</sub>⁴⟩<sub>sol</sub>, &nbsp; ε<sub>dust</sub> = 1 − exp(−1.66 · 0.25 · τ)</div>
        <p>The thermal-to-visible opacity ratio 0.25 is chosen, not fitted, so dust runs are a sensitivity test.</p>
      </Method>
      <Method id="thermal" title="3. Surface and subsurface temperature" used="Analyze charts; every ice and freeze–thaw value"
        code={["src/marsclimate/thermal.py", "web/src/model/thermal.ts"]}
        check={<>tridiagonal solver against a dense solve, CO₂ frost in polar night, equatorial temperatures in the observed range (<Code path="tests/test_thermal.py" />); browser port against Python (<Code path="web/src/model/model.test.ts" />)</>}>
        <div className="eq">ρc ∂T/∂t = ∂/∂z (k ∂T/∂z), &nbsp; k = I² / ρc &nbsp;&nbsp;|&nbsp;&nbsp; ε σ T<sub>s</sub>⁴ = (1 − A) S μ + 0.04 S μ<sub>noon</sub> + F<sub>dust</sub> − k ∂T/∂z|<sub>0</sub></div>
        <p>40 nodes stretched from 2 mm to 12 m, backward-Euler steps (48 a sol), zero heat flow at the bottom, ρc = 1.2 MJ m⁻³ K⁻¹ for dry regolith and 2.0 for ice-cemented ground (thermal inertia 2000). When the surface would fall below 147 K, CO₂ frost forms (albedo 0.6) and holds it there. Statistics come from the last of several simulated years.</p>
        <p><b>Surface inputs.</b> Thermal inertia I and albedo A are presets (nominal 250 and 0.25; dusty 100 and 0.28; rocky 400 and 0.18) or your own values. THEMIS-derived thermal inertia at brain terrain sites is being added; until then the surface at a site is an assumption.</p>
      </Method>
      <Method id="ice" title="4. Equilibrium ice table" used="blue on the globe (ice within 1 m); “Equilibrium ice table” on Analyze"
        code={["src/marsclimate/ice.py", "web/src/model/ice.ts", "scripts/run_freeze_thaw.py"]}
        check={<>4 of 6 published benchmarks (<a href={hrefFor("methods", "validation")}>Validation</a>)</>}>
        <p>Ice is stable below the depth where the yearly mean water-vapour density of the ground falls to that of the air (Schorghofer &amp; Aharonson 2005):</p>
        <div className="eq">⟨ρ<sub>sat</sub>(T(z))⟩<sub>year</sub> = ρ<sub>atm</sub> = p<sub>v</sub> / (R<sub>v</sub> T̄<sub>s</sub>), &nbsp; p<sub>v</sub> = W · 10⁻⁶ ρ<sub>w</sub> g M<sub>CO₂</sub>/M<sub>H₂O</sub></div>
        <p>Saturation pressure over ice is Murphy &amp; Koop (2005). The water column W follows Chamberlain &amp; Boynton (2007): 0.33, 14.1, 128 and 94 precipitable µm at 15°, 25.19°, 35° and 45° tilt. It peaks at 35° because the polar caps that feed it shrink at higher tilt. This table is the model's largest assumption and the reason the Phoenix-site depth is too deep. An earlier, wetter table (600 µm at 45°) made ice stable everywhere at high tilt; it is kept as a sensitivity case.</p>
      </Method>
      <Method id="freeze-thaw" title="5. Freeze–thaw cycles" used="orange to red on the globe; the timeline strips; “crossings a year” on Analyze"
        code={["scripts/run_freeze_thaw.py", "src/marsclimate/history.py"]} check={<>crossing counter in <Code path="tests/test_ice.py" /></>}>
        <p>A cycle is one warming crossing of a threshold by ice 2 cm below the surface, counted only where the equilibrium ice table is within 1 m (shallow ice can be exposed or re-deposited there). 273 K is pure ice melting; 250 K stands for thin films of unfrozen water and brines. No case reaches 273 K at 2 cm.</p>
      </Method>
      <Method id="history" title="6. The last 20 million years" used="the timeline, its play button and the 20 Myr totals"
        code={["src/marsclimate/history.py", "scripts/follow_history.py"]}
        check={<>blend limits in <Code path="tests/test_history.py" />; not compared with re-running the model at every step</>}>
        <p>Laskar et al. (2004) give tilt, eccentricity and perihelion every 1,000 years. At each step the model grid (13 tilts from 15° to 45°, two perihelion seasons) is interpolated in tilt and the two seasons blended:</p>
        <div className="eq">w<sub>north</sub> = ½ + ½ cos(L<sub>s,p</sub> − 71°) · e / 0.0934</div>
        <p>One step is 531.7 Mars years, which turns cycles a year into totals.</p>
      </Method>
      <Method id="maps" title="7. Elevation, ground-ice water and pressure maps" used="the globe's “Cycles, 20 Myr”, “Ice water, top 1 m” and “Pressure above 611 Pa” shading"
        code={["src/marsclimate/elevation.py", "src/marsclimate/spots.py", "scripts/run_ice_elevation.py", "scripts/fetch_mola.py"]}
        check={<>pressure and water formulas in <Code path="tests/test_elevation.py" /> and <Code path="tests/test_spots.py" /></>}>
        <div className="eq">P = 610 Pa · exp(−h / 11.1 km), &nbsp; ρ<sub>atm</sub> ∝ P, &nbsp; water = 0.4 · ρ<sub>ice</sub> · max(0, 1 m − z<sub>ice</sub>)</div>
        <p>The ice table is recomputed for elevations from −8 to +12 km, followed through the 20 Myr history, and mapped with the HRSC–MOLA elevation model at 1°. Where P exceeds 611.657 Pa (the triple point) pressure alone does not forbid liquid water.</p>
      </Method>
      <Method id="detections" title="8. Brain terrain detections and bands" used="green and yellow dots; dashed rings; “Brain terrain found per HiRISE image”"
        code={[]}
        check={<>human vetting of 448 images: 78% of stronger candidates and 24–39% of weaker ones were real</>}>
        <p>Detections come from the <a href={BRAIN_CORAL_REPO}>brain coral classifier</a> run on HiRISE images (<a href={BRAIN_CORAL_SITE}>map and in-browser classifier</a>). Green: confirmed by eye. Yellow: candidates; smaller and paler when under 0.5% of the image is segmented. Each band spans the 5th to 95th percentile of confirmed detections and stronger candidates between 25° and 60° latitude: 33.7–45.4°N and 29.8–49.1°S. The detection rate divides images with brain terrain by all HiRISE images searched in each 1° of latitude. Rock statistics come from <a href={ROCK_REPO}>Mars-Rock-Detector</a>.</p>
      </Method>
      <Method id="sky" title="9. Stars, the Sun and the orbit view" used="the stars and constellations behind the globe; the Sun; the Orbit view"
        code={["src/marsclimate/frames.py", "scripts/build_sky.py", "web/src/sky.ts", "web/src/shaders.ts"]}
        check={<>today's tilt, the equinoxes and the perihelion season from the pole and orbit alone (<Code path="tests/test_frames.py" />, <Code path="web/src/sky.test.ts" />)</>}>
        <p>The scene's +y is the orbit's north and +x the Sun's direction at northern summer solstice (L<sub>s</sub> 90°), so the spin axis leans toward +x by the tilt. Stars to V = 6 (XHIP, via d3-celestial) are rotated into that frame with Mars's IAU pole (α 317.68°, δ 52.89°) and the orbit's node (49.56°) and inclination (1.85°). That pole and orbit give a tilt of 25.19° and put perihelion at L<sub>s</sub> 251.00°, the values Mars24 uses, which is the check that the sky is placed right. The sky is today's: when you change the tilt the stars do not move.</p>
        <div className="eq">Sun from Mars = (sin L<sub>s</sub>, 0, cos L<sub>s</sub>), &nbsp; Mars from Sun = −r(L<sub>s</sub>) · (sin L<sub>s</sub>, 0, cos L<sub>s</sub>)</div>
        <p>The Orbit view moves Mars by Kepler's equation (the same <Code path="web/src/model/orbit.ts" /> the Analyze model uses), one Mars year in 24 s, with the tilt, eccentricity and perihelion of the climate shown. Distances are to scale; the Sun and Mars are not. On the globe the Sun has its true size seen from Mars (0.35° across). Relief comes from a normal map of the HRSC–MOLA elevation model at about 0.05° (<Code path="scripts/make_normal_map.py" />, tested on ramps whose slopes are known), with slopes multiplied by 6 so they show on a whole planet; it shades the picture only and no model value uses it. Shadows are not cast. Shading, the Sun's limb darkening and the star sizes are adapted from the <a href="https://github.com/pearsonkyle/exoplanet-science-lab">Exoplanet Science Lab</a>'s renderer.</p>
      </Method>
    </>
  );
}

function DataTab() {
  return (
    <>
      <p>Every file the site loads, what made it, and where it came from.</p>
      <table>
        <thead><tr><th>Data</th><th>Source</th><th>Terms</th><th>Here</th></tr></thead>
        <tbody>
          <tr><td>Orbital history (La2004)</td><td>Laskar et al. 2004, IMCCE</td><td>free for research, cite the paper</td><td>downloaded on first use, not redistributed; used in <code>history.json</code></td></tr>
          <tr><td>Elevation</td><td>HRSC–MOLA blended DEM, USGS Astrogeology</td><td>public domain</td><td><code>data/results/mola_elevation_0p5deg.npz</code></td></tr>
          <tr><td>Globe relief</td><td>HRSC–MOLA blended DEM, USGS Astrogeology</td><td>public domain</td><td><code>textures/mars_normal.jpg</code> (<code>scripts/make_normal_map.py</code>; slopes × 6)</td></tr>
          <tr><td>Globe colour</td><td>Viking MDIM 2.1 colour mosaic, USGS Astrogeology</td><td>public domain</td><td><code>textures/mars_color.jpg</code> (<code>scripts/fetch_viking_color.py</code>)</td></tr>
          <tr><td>Model grids</td><td>this repository</td><td>MIT</td><td><code>data/results/*.npz</code> → <code>ice.json</code>, <code>history.json</code>, <code>maps.json</code></td></tr>
          <tr><td>Brain terrain detections</td><td><a href={BRAIN_CORAL_REPO}>Mars-Brain-Coral-Network</a>, HiRISE (NASA/JPL/University of Arizona)</td><td>HiRISE images are public; detections MIT</td><td><code>detections.json</code></td></tr>
          <tr><td>Rock statistics</td><td><a href={ROCK_REPO}>Mars-Rock-Detector</a></td><td>MIT</td><td><code>rocks.json</code></td></tr>
          <tr><td>Stars and constellation figures</td><td>XHIP (Anderson &amp; Francis 2012) via d3-celestial (Olaf Frohn), as packaged by the <a href="https://github.com/pearsonkyle/exoplanet-science-lab">Exoplanet Science Lab</a></td><td>BSD 3-Clause</td><td><code>sky.json</code> (<code>scripts/build_sky.py</code>)</td></tr>
          <tr><td>Thermal inertia (THEMIS)</td><td>in progress</td><td>public (NASA PDS)</td><td>not yet used: surfaces are presets</td></tr>
        </tbody>
      </table>
      <p>Every JSON file is generated; see <Code path="web/README.md" /> for the script that writes each one.</p>
    </>
  );
}

const COMPONENT_CHECKS: [string, string, string][] = [
  ["Orbit", "declination at solstice, distance extremes, monotonic Ls", "independent (analytic)"],
  ["Thermal model", "tridiagonal solver vs dense solve; CO₂ frost point in polar night; equatorial temperatures in the observed range", "partly independent"],
  ["Dust", "clear sky, Beer–Lambert, conservative scattering, energy budget", "independent (exact limits)"],
  ["Vapour pressure", "611.65 Pa at the triple point", "independent"],
  ["Equilibrium ice table", "published margins, swing, mantle reach, Phoenix depth (table above)", "independent; 4 of 6 pass"],
  ["Freeze–thaw counter", "crossings of a constructed series", "internal"],
  ["Surface melting", "surface above 273 K at 40°N in Richardson & Mischna's (2005) four runs; ice stays below 258 K (VALIDATION.md)", "independent (signs only; maps not digitized)"],
  ["Sky and orbit view", "IAU pole and orbit give today's tilt (25.19°) and perihelion at Ls 251.00° (Mars24); Sun on the equator at the equinoxes", "independent"],
  ["Obliquity history", "La2004 parsing, perihelion blend limits, totals over a constant orbit", "internal"],
  ["Elevation and water maps", "pressure scale height, pore-ice water, lower ground keeps more ice", "internal"],
  ["Browser model (Analyze)", "equals the Python model to 10⁻⁶ K in four cases", "port check"],
  ["Brain terrain detections", "448 images vetted by eye", "independent (human)"],
];

interface Row { source: string; quantity: string; published: string; model: number; passes: boolean }

function ValidationTab() {
  const [rows, setRows] = useState<Row[] | null>(null);
  useEffect(() => {
    fetch("data/validation.json").then((r) => r.json()).then(setRows).catch(() => setRows([]));
  }, []);
  return (
    <>
      <p>Model results against published values, regenerated by <Code path="scripts/validate_model.py" /> (nominal surface, present perihelion). Full notes: <Code path="docs/VALIDATION.md" />.</p>
      {rows === null ? <p className="hint">Loading…</p> : (
        <table>
          <thead><tr><th>Source</th><th>Quantity</th><th>Published</th><th>Model</th><th>Within range</th></tr></thead>
          <tbody>{rows.map((r) => (
            <tr key={r.quantity}><td>{r.source}</td><td>{r.quantity}</td><td>{r.published}</td><td>{r.model}</td>
              <td className={r.passes ? "pass" : "miss"}>{r.passes ? "✓ yes" : "✗ no"}</td></tr>
          ))}</tbody>
        </table>
      )}
      <h3>Every component and its check</h3>
      <table>
        <thead><tr><th>Component</th><th>Check</th><th>Kind</th></tr></thead>
        <tbody>{COMPONENT_CHECKS.map(([c, k, kind]) => <tr key={c}><td>{c}</td><td>{k}</td><td>{kind}</td></tr>)}</tbody>
      </table>
      <p className="hint">“Internal” checks show the code does what Methods says; they do not show the physics is right.</p>
      <h3>Reading the misses</h3>
      <ul>
        <li>At 15° tilt published ice margins disagree (about 60° in Vos et al. 2023, 70° in Aharonson et al. 2026). The model gives 70°.</li>
        <li>Ice seen within about 20 cm of the surface at 35–46° latitude is shallower than the equilibrium ice table at any tilt (40 cm or deeper), so that ice is a relic out of equilibrium.</li>
        <li>The ice table at the Phoenix site is about 8× too deep, because the model uses one global water column. Humidity that varies with latitude and season is the next fix.</li>
        <li>For the same reason the model keeps shallow ice poleward of about 56°N today, while new impact craters have exposed ice at 39°N (Dundas et al. 2014) and 35°N (Posiolova et al. 2022). Present-day ice is out of equilibrium or the air is wetter than assumed; the Explore page's “shallow ice reaches” is the model's value, not an observation.</li>
      </ul>
      <h3>Browser model</h3>
      <p>The Analyze page's model reproduces the Python model for four cases (equator today; 40°N at 35° tilt; the same with dust; 60°S rocky) to 10⁻⁶ K, including the ice-table depth and the freeze–thaw counts (<Code path="web/src/model/model.test.ts" />, reference written by <Code path="scripts/make_web_reference.py" />).</p>
      <h3>Not validated</h3>
      <ul>
        <li>The dust's thermal glow (a one-layer grey approximation with a chosen opacity ratio).</li>
        <li>Dust that changes with season or latitude.</li>
        <li>The 20 Myr blend of model runs against a full re-run at every step.</li>
        <li>Slopes, and surface properties measured at the sites (THEMIS, in progress).</li>
        <li>Crater ages from our own classifier: the timeline shows only the published ages of Morgan et al. (2025).</li>
      </ul>
    </>
  );
}

function ReproduceTab() {
  return (
    <>
      <p>Everything on this site can be rebuilt from the repository. Commands run from its root:</p>
      <pre>{`git clone ${REPO}
cd Mars-Liquid-Water-Climatology
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
pytest tests/ -v                       # Python model tests
python scripts/surface_temperature.py --lat 40 --obliquity 35 --perihelion 71
python scripts/run_freeze_thaw.py --tau 1.0 --lat-step 2 --workers 4 --out data/results/my_grid.npz
python scripts/follow_history.py --band mine 30 50 --tag mine
python scripts/validate_model.py       # rewrites docs/VALIDATION.md and this site's validation table
cd web && npm ci && npm test && npm run dev`}</pre>
      <p>Run times, data sources and every grid's exact command are in <Code path="docs/REPRODUCE.md" />. A result on the Analyze page has a “Copy the Python command” button and a CSV download.</p>
    </>
  );
}

function ReferencesTab() {
  const refs = [
    ["Schorghofer & Aharonson (2005)", "equilibrium ice table; gas infrared", "10.1029/2004JE002350"],
    ["Kieffer (2013)", "thermal model formulation (KRC)", "10.1029/2012JE004164"],
    ["Murphy & Koop (2005)", "vapour pressure over ice", "10.1256/qj.04.94"],
    ["Smith (2002)", "present-day water column", "10.1029/2001JE001522"],
    ["Mischna et al. (2003)", "water at higher tilt", "10.1029/2003JE002051"],
    ["Chamberlain & Boynton (2007)", "water at higher tilt; validation", "10.1029/2006JE002801"],
    ["Joseph, Wiscombe & Weinman (1976)", "delta-Eddington scaling", "10.1175/1520-0469(1976)033<2452:TDEAFR>2.0.CO;2"],
    ["Meador & Weaver (1980)", "two-stream coefficients", "10.1175/1520-0469(1980)037<0630:TSATRT>2.0.CO;2"],
    ["Wolff et al. (2009)", "dust scattering properties", "10.1029/2009JE003350"],
    ["Laskar et al. (2004)", "orbital history", "10.1016/j.icarus.2004.04.005"],
    ["Smith et al. (2001)", "MOLA", "10.1029/2000JE001364"],
    ["Vos et al. (2023)", "validation", "10.1029/2023JE007822"],
    ["Aharonson et al. (2026)", "ice margin by tilt with GCM humidity; validation", "10.1016/j.icarus.2025.116772"],
    ["Dundas et al. (2021)", "shallow mid-latitude ice out of equilibrium", "10.1029/2020JE006617"],
    ["Schorghofer (2007)", "validation", "10.1038/nature06082"],
    ["Schorghofer & Forget (2012)", "validation", "10.1016/j.icarus.2012.07.003"],
    ["Head et al. (2003)", "validation", "10.1038/nature02114"],
    ["Smith et al. (2009)", "Phoenix ice depth; validation", "10.1126/science.1172339"],
    ["Dundas et al. (2014)", "ice exposed by new impacts to 39°N; validation", "10.1002/2013JE004482"],
    ["Posiolova et al. (2022)", "ice exposed by an impact at 35°N; validation", "10.1126/science.abq7704"],
    ["Richardson & Mischna (2005)", "surface melting criterion; validation", "10.1029/2004JE002367"],
    ["Haberle et al. (2001)", "liquid water potential today; validation", "10.1029/2000JE001360"],
    ["Archinal et al. (2011)", "Mars's pole (IAU WGCCRE 2009); the sky frame", "10.1007/s10569-010-9320-4"],
    ["Allison & McEwen (2000)", "Mars seasons and perihelion at Ls 251°; sky-frame check", "10.1016/S0032-0633(99)00092-6"],
    ["Morgan et al. (2025)", "crater retention ages on the timeline (Table 1)", "10.3847/PSJ/adf1aa"],
    ["Anderson & Francis (2012)", "XHIP star positions, magnitudes and colours", "10.1134/S1063773712050015"],
  ];
  return (
    <>
      <table>
        <thead><tr><th>Reference</th><th>Used for</th><th>DOI</th></tr></thead>
        <tbody>{refs.map(([r, u, d]) => (
          <tr key={r}><td>{r}</td><td>{u}</td><td><a href={`https://doi.org/${d}`} target="_blank" rel="noreferrer">{d}</a></td></tr>
        ))}</tbody>
      </table>
      <p>BibTeX for all of them: <Code path="docs/REFERENCES.md" />. Elevation: Fergason, Hare &amp; Laura (2018), HRSC and MOLA Blended DEM v2, USGS.</p>
    </>
  );
}

function CiteTab() {
  return (
    <>
      <p>If you use the model, the site or its results, cite the software and the papers behind the parts you use (<a href={hrefFor("methods", "references")}>References</a>).</p>
      <pre>{`@software{pearson_mars_liquid_water_climatology,
  author  = {Pearson, Kyle},
  title   = {Mars Liquid Water Climatology},
  year    = {2026},
  version = {0.4.0},
  url     = {${REPO}}
}`}</pre>
      <p>Machine-readable: <Code path="CITATION.cff" />. Brain terrain detections: cite <a href={BRAIN_CORAL_REPO}>Mars-Brain-Coral-Network</a>.</p>
      <p>Licence: MIT. The code, data products and this page are open; the La2004 solution and HiRISE images remain under their providers' terms.</p>
    </>
  );
}

export default function Methods({ tab }: { tab: MethodTab }) {
  return (
    <main className="page">
      <h1>How it is calculated</h1>
      <nav className="subtabs" aria-label="Methods sections">
        {METHOD_TABS.map((t) => (
          <a key={t} href={hrefFor("methods", t)} className={t === tab ? "on" : undefined} aria-current={t === tab ? "page" : undefined}>{TAB_LABEL[t]}</a>
        ))}
      </nav>
      {tab === "methods" && <MethodsTab />}
      {tab === "data" && <DataTab />}
      {tab === "validation" && <ValidationTab />}
      {tab === "reproduce" && <ReproduceTab />}
      {tab === "references" && <ReferencesTab />}
      {tab === "cite" && <CiteTab />}
    </main>
  );
}
