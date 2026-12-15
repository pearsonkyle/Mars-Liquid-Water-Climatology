// Mars around the Sun: the orbit for the tilt, eccentricity and perihelion season shown, the seasons on it,
// Earth's orbit for scale, and Mars moving by Kepler's law with its spin axis fixed among the stars.
import { Line, OrbitControls } from "@react-three/drei";
import { Canvas, useFrame, useThree } from "@react-three/fiber";
import { useEffect, useMemo, useRef } from "react";
import * as THREE from "three";
import { COLORS } from "./colors";
import { Planet, type GlobeProps } from "./Globe";
import { lsAt, SOL_SECONDS, YEAR_SOLS, type OrbitParams } from "./model/orbit";
import { marsPosition, seasonOf, type Sky } from "./sky";
import { StarSky, Sun } from "./SkyScene";

/** Scene units per AU. */
const AU = 2;
/** One Mars year of animation, in seconds. */
const YEAR_SECONDS = 24;
const MARS_SCALE = 0.14;
const YEAR = YEAR_SOLS * SOL_SECONDS;

const at = (o: OrbitParams, ls: number) => new THREE.Vector3(...marsPosition(o, ls)).multiplyScalar(AU);

const SEASON_MARKS = [
  { ls: 0, text: "N spring equinox" },
  { ls: 90, text: "N summer solstice" },
  { ls: 180, text: "N autumn equinox" },
  { ls: 270, text: "N winter solstice" },
];

type Side = "left" | "right" | "above" | "below";

/** The side of a point a label goes on, so it sits outside the orbit as seen from above. */
const sideOf = (p: THREE.Vector3): Side =>
  Math.abs(p.x) > Math.abs(p.z) ? (p.x > 0 ? "right" : "left") : p.z > 0 ? "below" : "above";

const TONES = { muted: "#9aa3ad", warm: "#e8a774", earth: "#6fb0ff", mars: "#f0c9a8" };
const GAP = 8;
const FONT_PX = 11.5;
/** Where on the label its point sits (three.js Sprite.center), so the label lies on `side` of the point. */
const CENTRES: Record<Side, [number, number]> = { right: [0, 0.5], left: [1, 0.5], above: [0.5, 0], below: [0.5, 1] };

/**
 * A text label drawn into a canvas and shown as a sprite at a fixed size on screen. Kept inside the WebGL scene
 * (not DOM overlays) so switching views never leaves stray elements behind. `detail` is dropped on narrow screens.
 */
function Label({ position, children, detail, tone = "muted", side = "above" }: {
  position: THREE.Vector3 | [number, number, number];
  children: string;
  detail?: string;
  tone?: keyof typeof TONES;
  side?: Side;
}) {
  const { size, camera } = useThree();
  const text = detail && size.width >= 600 ? `${children} · ${detail}` : children;
  const { map, aspect } = useMemo(() => {
    const k = 3; // canvas pixels per screen pixel
    const c = document.createElement("canvas");
    const ctx = c.getContext("2d")!;
    const font = `500 ${FONT_PX * k}px Inter, system-ui, sans-serif`;
    ctx.font = font;
    const padX = side === "right" || side === "left" ? GAP * k : 0;
    const padY = side === "above" || side === "below" ? (GAP - 2) * k : 0;
    c.width = Math.ceil(ctx.measureText(text).width + padX + 6 * k);
    c.height = Math.ceil(FONT_PX * 1.5 * k + padY);
    ctx.font = font;
    ctx.textBaseline = "middle";
    ctx.shadowColor = "#000";
    ctx.shadowBlur = 4 * k;
    ctx.fillStyle = TONES[tone];
    const x = side === "right" ? padX : 3 * k;
    const y = (side === "below" ? padY : 0) + (FONT_PX * 1.5 * k) / 2;
    ctx.fillText(text, x, y);
    const t = new THREE.CanvasTexture(c);
    t.colorSpace = THREE.SRGBColorSpace;
    return { map: t, aspect: c.width / c.height, px: c.height / k };
  }, [text, tone, side]);
  useEffect(() => () => map.dispose(), [map]);
  // A sprite without size attenuation spans scale × P[1][1] × height/2 pixels.
  const heightPx = map.image.height / 3;
  const s = heightPx / ((camera as THREE.PerspectiveCamera).projectionMatrix.elements[5] * (size.height / 2));
  return (
    <sprite position={position} scale={[s * aspect, s, 1]} center={new THREE.Vector2(...CENTRES[side])} renderOrder={5}>
      <spriteMaterial map={map} sizeAttenuation={false} depthTest={false} depthWrite={false} transparent toneMapped={false} />
    </sprite>
  );
}

function circle(r: number, n = 256): THREE.Vector3[] {
  return Array.from({ length: n + 1 }, (_, i) => {
    const a = (i / n) * 2 * Math.PI;
    return new THREE.Vector3(Math.cos(a) * r, 0, Math.sin(a) * r);
  });
}

function MarsOnOrbit({ orbit, planet, playing, readout }: {
  orbit: OrbitParams;
  planet: GlobeProps;
  playing: boolean;
  readout: React.RefObject<HTMLParagraphElement | null>;
}) {
  const group = useRef<THREE.Group>(null);
  const time = useRef(0);
  const sun = useMemo(() => new THREE.Vector3(1, 0, 0), []);
  // The mini globe shows the ice and cycles only: rings and dots would swamp a planet this small.
  const layers = useMemo(() => ({ ...planet.layers, bands: false, confirmed: false, candidates: false }), [planet.layers]);
  useFrame((_, dt) => {
    if (playing) time.current = (time.current + (Math.min(dt, 0.1) / YEAR_SECONDS) * YEAR) % YEAR;
    const ls = lsAt(orbit, time.current);
    const p = at(orbit, ls);
    group.current?.position.copy(p);
    sun.copy(p).negate().normalize();
    if (readout.current) {
      readout.current.textContent = `Ls ${ls.toFixed(0)}° · ${seasonOf(ls)} · ${(p.length() / AU).toFixed(2)} AU from the Sun`;
    }
  });
  return (
    <group ref={group}>
      <group scale={MARS_SCALE}>
        <Planet {...planet} layers={layers} spinning={planet.spinning && playing} sun={sun} />
      </group>
      <Label position={[0, -MARS_SCALE * 1.15, 0]} tone="mars" side="below">Mars</Label>
    </group>
  );
}

export function OrbitView({ orbit, planet, sky, playing }: {
  orbit: OrbitParams;
  planet: GlobeProps;
  sky: Sky | null;
  playing: boolean;
}) {
  const readout = useRef<HTMLParagraphElement>(null);
  const path = useMemo(() => Array.from({ length: 361 }, (_, i) => at(orbit, i)), [orbit]);
  const peri = useMemo(() => at(orbit, orbit.lsPerihelion), [orbit]);
  const aph = useMemo(() => at(orbit, orbit.lsPerihelion + 180), [orbit]);
  const earth = useMemo(() => circle(AU), []);
  // A phone in portrait needs the camera farther back to fit the orbit's width.
  const back = typeof window !== "undefined" && window.innerWidth < 600 ? 1.55 : 1;
  return (
    <>
      <Canvas camera={{ position: [0, 8.4 * back, 1.1 + 7.5 * back], fov: 40, far: 3000 }} dpr={[1, 2]} gl={{ preserveDrawingBuffer: true }}>
        <color attach="background" args={[COLORS.space]} />
        {planet.layers.sky && <StarSky sky={sky} />}
        <Sun position={[0, 0, 0]} radius={0.16} glow={9} strength={0.9} />
        <Line points={earth} color={COLORS.earthOrbit} lineWidth={1} dashed dashSize={0.08} gapSize={0.06} transparent opacity={0.55} />
        <Label position={new THREE.Vector3(0, 0, AU)} tone="earth" side="above">Earth's orbit</Label>
        <Line points={path} color={COLORS.marsOrbit} lineWidth={1.6} transparent opacity={0.9} />
        <Line points={[peri, aph]} color={COLORS.marsOrbit} lineWidth={0.8} dashed dashSize={0.05} gapSize={0.05} transparent opacity={0.35} />
        <mesh position={peri}><sphereGeometry args={[0.035, 12, 8]} /><meshBasicMaterial color={COLORS.marsOrbit} /></mesh>
        <Label position={peri} tone="warm" side={sideOf(peri)} detail="perihelion">{`Ls ${orbit.lsPerihelion.toFixed(0)}°`}</Label>
        <Label position={aph} tone="warm" side={sideOf(aph)}>Aphelion</Label>
        {SEASON_MARKS.map((m) => {
          const p = at(orbit, m.ls);
          return (
            <group key={m.ls}>
              <Line points={[p.clone().multiplyScalar(0.96), p.clone().multiplyScalar(1.04)]} color={COLORS.text} lineWidth={1.2} transparent opacity={0.7} />
              <Label position={p.clone().multiplyScalar(1.04)} side={sideOf(p)} detail={m.text}>{`Ls ${m.ls}°`}</Label>
            </group>
          );
        })}
        <MarsOnOrbit orbit={orbit} planet={planet} playing={playing} readout={readout} />
        <OrbitControls target={[0, 0, 1.1]} enablePan={false} minDistance={2.5} maxDistance={24} />
      </Canvas>
      <div className="orbit-readout" aria-live="off">
        <p ref={readout} className="orbit-now" />
        <p className="orbit-note">
          Tilt {orbit.obliquity.toFixed(1)}° · eccentricity {orbit.eccentricity.toFixed(3)}. Distances to scale; the Sun and
          Mars are drawn far larger than life. The spin axis stays fixed among the stars, so northern summer comes where it
          leans toward the Sun.
        </p>
      </div>
    </>
  );
}
