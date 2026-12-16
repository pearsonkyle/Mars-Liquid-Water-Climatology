// The stars, constellation figures and the Sun, shared by the globe and the orbit view.
import { Billboard } from "@react-three/drei";
import { useFrame, useThree } from "@react-three/fiber";
import { useEffect, useMemo, useRef } from "react";
import * as THREE from "three";
import { glowFrag, glowVert, starFrag, starVert, sunFrag, sunVert } from "./shaders";
import { bvToRgb, type Sky } from "./sky";

const SKY_RADIUS = 400;
const SUN_COLOR = new THREE.Color(1.0, 0.93, 0.8);

function useDispose(...items: { dispose(): void }[]) {
  useEffect(() => () => items.forEach((i) => i.dispose()), items); // eslint-disable-line react-hooks/exhaustive-deps
}

function Stars({ sky }: { sky: Sky }) {
  const { geometry, material } = useMemo(() => {
    const n = sky.stars.mag.length;
    const pos = new Float32Array(n * 3);
    const color = new Float32Array(n * 3);
    for (let i = 0; i < n; i++) {
      for (let k = 0; k < 3; k++) pos[i * 3 + k] = sky.stars.xyz[i * 3 + k] * SKY_RADIUS;
      color.set(bvToRgb(sky.stars.bv[i]), i * 3);
    }
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.BufferAttribute(pos, 3));
    g.setAttribute("aMag", new THREE.BufferAttribute(Float32Array.from(sky.stars.mag), 1));
    g.setAttribute("aColor", new THREE.BufferAttribute(color, 3));
    const m = new THREE.ShaderMaterial({
      vertexShader: starVert,
      fragmentShader: starFrag,
      uniforms: { uMagLimit: { value: sky.maglim + 0.6 }, uPx: { value: Math.min(2, window.devicePixelRatio || 1) } },
      blending: THREE.AdditiveBlending,
      depthWrite: false,
      transparent: true,
    });
    return { geometry: g, material: m };
  }, [sky]);
  useDispose(geometry, material);
  return <points geometry={geometry} material={material} frustumCulled={false} renderOrder={-2} />;
}

function Figures({ sky }: { sky: Sky }) {
  const geometry = useMemo(() => {
    const seg: number[] = [];
    for (const line of sky.lines) {
      for (let i = 0; i + 5 < line.length; i += 3) seg.push(...line.slice(i, i + 6).map((v) => v * SKY_RADIUS * 0.999));
    }
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.Float32BufferAttribute(seg, 3));
    return g;
  }, [sky]);
  useDispose(geometry);
  return (
    <lineSegments geometry={geometry} frustumCulled={false} renderOrder={-1}>
      <lineBasicMaterial color="#6fa8d6" transparent opacity={0.22} depthWrite={false} />
    </lineSegments>
  );
}

function labelTexture(text: string): THREE.CanvasTexture {
  const c = document.createElement("canvas");
  const ctx = c.getContext("2d")!;
  const font = "500 26px Inter, system-ui, sans-serif";
  ctx.font = font;
  c.width = Math.ceil(ctx.measureText(text).width) + 8;
  c.height = 36;
  ctx.font = font;
  ctx.fillStyle = "rgba(160, 196, 230, 0.55)";
  ctx.textBaseline = "middle";
  ctx.fillText(text, 4, 18);
  const t = new THREE.CanvasTexture(c);
  t.colorSpace = THREE.SRGBColorSpace;
  return t;
}

function Names({ sky }: { sky: Sky }) {
  const labels = useMemo(
    () => sky.labels.map(([name, x, y, z]) => {
      const map = labelTexture(name);
      return { name, map, pos: [x * SKY_RADIUS * 0.99, y * SKY_RADIUS * 0.99, z * SKY_RADIUS * 0.99] as const,
        aspect: map.image.width / map.image.height };
    }),
    [sky],
  );
  useEffect(() => () => labels.forEach((l) => l.map.dispose()), [labels]);
  return (
    <>
      {labels.map((l) => (
        <sprite key={l.name} position={[...l.pos]} scale={[0.016 * l.aspect, 0.016, 1]} renderOrder={-1}>
          <spriteMaterial map={l.map} sizeAttenuation={false} depthWrite={false} transparent />
        </sprite>
      ))}
    </>
  );
}

/** The sky at infinity: it follows the camera so it never comes closer when you zoom. */
export function StarSky({ sky, figures = true }: { sky: Sky | null; figures?: boolean }) {
  const ref = useRef<THREE.Group>(null);
  const { camera } = useThree();
  useFrame(() => ref.current?.position.copy(camera.position));
  if (!sky) return null;
  return (
    <group ref={ref}>
      <Stars sky={sky} />
      {figures && <Figures sky={sky} />}
      {figures && <Names sky={sky} />}
    </group>
  );
}

/** A limb-darkened Sun of the given radius with a corona `glow` radii across. */
export function Sun({ position, radius, glow = 14, strength = 1 }: {
  position: [number, number, number];
  radius: number;
  glow?: number;
  strength?: number;
}) {
  const disc = useMemo(
    () => new THREE.ShaderMaterial({ vertexShader: sunVert, fragmentShader: sunFrag, uniforms: { uColor: { value: SUN_COLOR } } }),
    [],
  );
  const corona = useMemo(
    () => new THREE.ShaderMaterial({
      vertexShader: glowVert,
      fragmentShader: glowFrag,
      uniforms: { uColor: { value: SUN_COLOR }, uScale: { value: glow }, uStrength: { value: strength } },
      blending: THREE.AdditiveBlending,
      transparent: true,
      depthWrite: false,
    }),
    [glow, strength],
  );
  useDispose(disc, corona);
  return (
    <group position={position}>
      <mesh material={disc}>
        <sphereGeometry args={[radius, 48, 24]} />
      </mesh>
      <Billboard>
        <mesh material={corona}>
          <planeGeometry args={[radius * glow, radius * glow]} />
        </mesh>
      </Billboard>
    </group>
  );
}
