import { Line, OrbitControls } from "@react-three/drei";
import { Canvas, useFrame, useLoader } from "@react-three/fiber";
import { useEffect, useLayoutEffect, useMemo, useRef } from "react";
import * as THREE from "three";
import { COLORS, CYCLE_RAMP_MAX, rampAt, type Ramp } from "./colors";
import { cycleColor, cyclesOf, decodeState, hasIce, latLonToVector, type Band, type DetectionPoint, type MapLayer } from "./data";
import { hazeFrag, litVert, marsFrag, overlayFrag } from "./shaders";
import type { Sky } from "./sky";
import { StarSky, Sun } from "./SkyScene";

const DEG = Math.PI / 180;
const ROWS = 180;

export interface Layers {
  ice: boolean;
  cycles: boolean;
  bands: boolean;
  confirmed: boolean;
  candidates: boolean;
  sky: boolean;
  relief: boolean;
}

/** Where the Sun is, as seen from the planet: a unit vector in world space, and whether figures want even light. */
interface Light {
  sun: THREE.Vector3;
  flat: boolean;
}

const HAZE = new THREE.Color("#c98c5f");

/** A ShaderMaterial lit by the Sun; its uSun and uFlat follow the light on every change. */
function useLitMaterial(fragmentShader: string, light: Light, extra: Record<string, THREE.IUniform>, options: THREE.ShaderMaterialParameters = {}) {
  const material = useMemo(
    () => new THREE.ShaderMaterial({
      vertexShader: litVert,
      fragmentShader,
      uniforms: { uSun: { value: new THREE.Vector3(1, 0, 0) }, uFlat: { value: 0 }, ...extra },
      ...options,
    }),
    [], // eslint-disable-line react-hooks/exhaustive-deps
  );
  useEffect(() => () => material.dispose(), [material]);
  material.uniforms.uSun.value = light.sun; // by reference, so a moving Sun needs no re-render
  material.uniforms.uFlat.value = light.flat ? 1 : 0;
  for (const [k, u] of Object.entries(extra)) material.uniforms[k].value = u.value;
  return material;
}

export interface GlobeProps {
  obliquity: number;
  /** State codes per model latitude (see decodeState). */
  codes: Uint8Array | null;
  lat: number[];
  points: DetectionPoint[];
  bands: Band[];
  layers: Layers;
  spinning: boolean;
  /** Even lighting for figures, instead of sunlight from one side. */
  flatLight?: boolean;
  /** A static latitude–longitude map shown in place of the climate shading. */
  map?: { layer: MapLayer; ramp: Ramp; cols: number; rows: number } | null;
}

// The colour mosaic is used as it is: no tint.
const TINT = new THREE.Color(1, 1, 1);

function Surface({ light, relief }: { light: Light; relief: boolean }) {
  const [tex, normal] = useLoader(THREE.TextureLoader, ["textures/mars_color.jpg", "textures/mars_normal.jpg"]);
  tex.colorSpace = THREE.SRGBColorSpace;
  tex.anisotropy = 4;
  normal.colorSpace = THREE.NoColorSpace; // directions, not colours: no sRGB decoding
  normal.anisotropy = 4;
  const material = useLitMaterial(marsFrag, light, {
    uMap: { value: tex }, uNormal: { value: normal }, uTint: { value: TINT }, uHaze: { value: HAZE },
    uRelief: { value: relief ? 1 : 0 },
  });
  return (
    <mesh material={material}>
      <sphereGeometry args={[1, 128, 64]} />
    </mesh>
  );
}

/** The atmosphere past the limb: a slightly larger shell drawn from inside. */
function Haze({ light }: { light: Light }) {
  const material = useLitMaterial(hazeFrag, light, { uHaze: { value: HAZE } }, {
    side: THREE.BackSide, transparent: true, depthWrite: false, blending: THREE.AdditiveBlending,
  });
  return (
    <mesh material={material}>
      <sphereGeometry args={[1.045, 96, 48]} />
    </mesh>
  );
}

function Overlay({ texture, light, segments }: { texture: THREE.Texture; light: Light; segments: [number, number] }) {
  const material = useLitMaterial(overlayFrag, light, { uMap: { value: texture } }, { transparent: true, depthWrite: false });
  return (
    <mesh material={material}>
      <sphereGeometry args={[1.004, ...segments]} />
    </mesh>
  );
}

const hex = (c: string): [number, number, number] => {
  const n = parseInt(c.slice(1), 16);
  return [(n >> 16) & 255, (n >> 8) & 255, n & 255];
};

/** Fill a 1 x 180 texture, one row per degree of latitude from the south pole, with the ice state. */
function paintState(data: Uint8Array, codes: Uint8Array | null, lat: number[], layers: Layers) {
  const ice = hex(COLORS.ice);
  const gap = hex(COLORS.unmodelled);
  for (let row = 0; row < ROWS; row++) {
    const centre = -90 + row + 0.5;
    let best = -1;
    lat.forEach((l, i) => {
      if (Math.abs(l - centre) <= 0.6 && (best < 0 || Math.abs(l - centre) < Math.abs(lat[best] - centre))) best = i;
    });
    let rgba: [number, number, number, number] = [0, 0, 0, 0];
    if (best < 0) rgba = [...gap, 110];
    else if (codes) {
      const code = codes[best];
      const n = cyclesOf(code);
      if (n > 0 && layers.cycles) rgba = [...cycleColor(n, CYCLE_RAMP_MAX), 200];
      else if (hasIce(code) && layers.ice) rgba = [...ice, 105];
    }
    data.set(rgba, row * 4);
  }
}

function StateLayer({ codes, lat, layers, light }: { codes: Uint8Array | null; lat: number[]; layers: Layers; light: Light }) {
  const texture = useMemo(() => {
    const t = new THREE.DataTexture(new Uint8Array(ROWS * 4), 1, ROWS, THREE.RGBAFormat);
    t.magFilter = THREE.NearestFilter;
    t.minFilter = THREE.NearestFilter;
    t.colorSpace = THREE.SRGBColorSpace;
    return t;
  }, []);
  useEffect(() => () => texture.dispose(), [texture]);
  useLayoutEffect(() => {
    paintState(texture.image.data as Uint8Array, codes, lat, layers);
    texture.needsUpdate = true;
  }, [texture, codes, lat, layers]);
  return <Overlay texture={texture} light={light} segments={[128, ROWS]} />;
}

/** Equirectangular map (rows north to south, columns from 180°W) as a texture over the globe. */
function MapTexture({ layer, ramp, cols, rows, light }: { layer: MapLayer; ramp: Ramp; cols: number; rows: number; light: Light }) {
  const texture = useMemo(() => {
    const bytes = decodeState(layer.data);
    const data = new Uint8Array(cols * rows * 4);
    for (let r = 0; r < rows; r++) {
      const src = (rows - 1 - r) * cols; // texture row 0 is the south pole
      for (let c = 0; c < cols; c++) {
        const b = bytes[src + c];
        if (b === 0) continue;
        data.set([...rampAt(ramp, (b - 1) / 254), 215], (r * cols + c) * 4);
      }
    }
    const t = new THREE.DataTexture(data, cols, rows, THREE.RGBAFormat);
    t.colorSpace = THREE.SRGBColorSpace;
    t.magFilter = THREE.LinearFilter;
    t.needsUpdate = true;
    return t;
  }, [layer, ramp, cols, rows]);
  useEffect(() => () => texture.dispose(), [texture]);
  return <Overlay texture={texture} light={light} segments={[128, 64]} />;
}

function LatitudeRing({ lat, opacity }: { lat: number; opacity: number }) {
  const points = useMemo(() => {
    const r = Math.cos(lat * DEG) * 1.012;
    const y = Math.sin(lat * DEG) * 1.012;
    return Array.from({ length: 181 }, (_, i) => {
      const a = (i / 180) * 2 * Math.PI;
      return new THREE.Vector3(Math.cos(a) * r, y, Math.sin(a) * r);
    });
  }, [lat]);
  return <Line points={points} color={COLORS.band} lineWidth={1.6} dashed dashSize={0.03} gapSize={0.018} transparent opacity={opacity} />;
}

function Points({ points, size, color }: { points: DetectionPoint[]; size: number; color: string }) {
  const ref = useRef<THREE.InstancedMesh>(null);
  useLayoutEffect(() => {
    const mesh = ref.current;
    if (!mesh) return;
    const m = new THREE.Matrix4();
    points.forEach((p, i) => {
      m.makeTranslation(...latLonToVector(p.lat, p.lon, 1.008));
      mesh.setMatrixAt(i, m);
    });
    mesh.instanceMatrix.needsUpdate = true;
  }, [points]);
  if (!points.length) return null;
  return (
    <instancedMesh ref={ref} args={[undefined, undefined, points.length]} key={points.length}>
      <sphereGeometry args={[size, 8, 6]} />
      <meshBasicMaterial color={color} />
    </instancedMesh>
  );
}

function SpinAxis() {
  return (
    <mesh>
      <cylinderGeometry args={[0.004, 0.004, 2.7, 8]} />
      <meshBasicMaterial color={COLORS.axis} transparent opacity={0.7} />
    </mesh>
  );
}

/** Mars with its data layers, tilted from +y toward +x by the obliquity and lit from `sun` (a unit vector in world space). */
export function Planet({ obliquity, codes, lat, points, bands, layers, spinning, map, flatLight, sun }: GlobeProps & { sun: THREE.Vector3 }) {
  const light = useMemo(() => ({ sun, flat: !!flatLight }), [sun, flatLight]);
  const spin = useRef<THREE.Group>(null);
  useFrame((_, dt) => {
    if (spinning && spin.current) spin.current.rotation.y += dt * 0.12;
  });
  const confirmed = useMemo(() => points.filter((p) => p.kind === "confirmed"), [points]);
  const candidates = useMemo(() => points.filter((p) => p.kind === "candidate" && !p.weak), [points]);
  const weak = useMemo(() => points.filter((p) => p.kind === "candidate" && p.weak), [points]);
  return (
    // Tilt the spin axis away from the orbit normal (+y) toward the sun (+x).
    <group rotation={[0, 0, -obliquity * DEG]}>
      <SpinAxis />
      <Haze light={light} />
      <group ref={spin}>
        <Surface light={light} relief={layers.relief} />
        {map ? <MapTexture {...map} light={light} /> : <StateLayer codes={codes} lat={lat} layers={layers} light={light} />}
        {layers.candidates && <Points points={weak} size={0.0035} color={COLORS.candidateWeak} />}
        {layers.candidates && <Points points={candidates} size={0.0055} color={COLORS.candidate} />}
        {layers.confirmed && <Points points={confirmed} size={0.009} color={COLORS.confirmed} />}
      </group>
      {layers.bands &&
        bands.flatMap((b) =>
          b.range.map((l) => <LatitudeRing key={`${b.name}-${l}`} lat={l} opacity={b.name === "north" ? 0.95 : 0.7} />),
        )}
    </group>
  );
}

// The Sun's direction in the globe view: +x, where it stands at northern summer solstice (Ls 90).
const SUN_DIR = new THREE.Vector3(1, 0, 0);
// 60 scene units away with its true angular radius from Mars (0.2667° / 1.524 AU).
const SUN_DISTANCE = 60;
const SUN_RADIUS = SUN_DISTANCE * Math.tan(((0.2667 / 1.524) * Math.PI) / 180);

/**
 * Keeps the "Sun" label on the Sun: beside it when it is in view, otherwise at the edge of the view with an
 * arrow pointing to it. Writes straight to the label's style each frame, so nothing re-renders.
 */
function SunTracker({ label }: { label: React.RefObject<HTMLElement | null> }) {
  const p = useMemo(() => new THREE.Vector3(), []);
  useFrame(({ camera, size }) => {
    const el = label.current;
    if (!el) return;
    p.set(SUN_DISTANCE, 0, 0).project(camera);
    const behind = p.z > 1;
    let x = p.x, y = p.y;
    if (behind) { x = -x; y = -y; }
    const inView = !behind && Math.abs(x) < 0.92 && Math.abs(y) < 0.9;
    const arrow = el.firstElementChild as HTMLElement | null;
    if (inView) {
      el.style.transform = `translate(${((x + 1) / 2) * size.width + 14}px, ${((1 - y) / 2) * size.height - 8}px)`;
      if (arrow) arrow.style.display = "none";
      return;
    }
    // push the direction out to the edge of the view, keeping a margin for the text
    const k = 0.88 / Math.max(Math.abs(x), Math.abs(y) / 0.92, 1e-6);
    const ex = ((x * k + 1) / 2) * size.width, ey = ((1 - y * k) / 2) * size.height;
    el.style.transform = `translate(${Math.min(size.width - 70, Math.max(8, ex - 30))}px, ${ey - 8}px)`;
    if (arrow) {
      arrow.style.display = "inline-block";
      arrow.style.transform = `rotate(${Math.atan2(-y, x)}rad)`;
    }
  });
  return null;
}

export function Globe(props: GlobeProps & { sky: Sky | null; sunLabel?: React.RefObject<HTMLElement | null> }) {
  const { sky, sunLabel, ...planet } = props;
  return (
    <Canvas camera={{ position: [2.4, 0.3, 2.3], fov: 40, far: 2000 }} dpr={[1, 2]} gl={{ preserveDrawingBuffer: true }}>
      <color attach="background" args={[COLORS.space]} />
      {props.layers.sky && !props.flatLight && <StarSky sky={sky} />}
      {!props.flatLight && <Sun position={[SUN_DISTANCE, 0, 0]} radius={SUN_RADIUS} glow={40} />}
      {sunLabel && <SunTracker label={sunLabel} />}
      <Planet {...planet} sun={SUN_DIR} />
      <OrbitControls enablePan={false} minDistance={1.6} maxDistance={6} />
    </Canvas>
  );
}
