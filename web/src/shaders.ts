// GLSL for the globe and the orbit view, adapted from the Exoplanet Science Lab's system view
// (src/viz/shaders.js and src/sky/renderer.js, MIT, (c) Kyle A. Pearson): a soft terminator, a dusty limb,
// a limb-darkened Sun with a corona, and stars sized and coloured by magnitude and B-V.
// three.js injects projectionMatrix, modelViewMatrix, modelMatrix, cameraPosition, position, normal, uv.

const OUTPUT = /* glsl */ `
  #include <tonemapping_fragment>
  #include <colorspace_fragment>`;

// vEast and vNorth are the sphere's local east and north in world space (east = +u of three.js's sphere),
// the frame the normal map is written in.
export const litVert = /* glsl */ `
varying vec3 vNw; varying vec3 vWorld; varying vec2 vUv; varying vec3 vEast; varying vec3 vNorth;
void main(){
  vUv = uv;
  vec3 n0 = normalize(position);
  vec3 e = cross(vec3(0.0, 1.0, 0.0), n0);
  e = length(e) < 1e-4 ? vec3(1.0, 0.0, 0.0) : normalize(e);
  vEast = normalize(mat3(modelMatrix) * e);
  vNorth = normalize(mat3(modelMatrix) * cross(n0, e));
  vec4 w = modelMatrix * vec4(position, 1.0);
  vWorld = w.xyz;
  vNw = normalize(mat3(modelMatrix) * normal);
  gl_Position = projectionMatrix * viewMatrix * w;
}`;

// Mars's surface: the colour mosaic lit by the Sun with a soft terminator (ESL planetFrag), a dim night side so
// the globe still reads in the dark, and a butterscotch haze on the lit limb. uFlat gives even light for figures.
export const marsFrag = /* glsl */ `
uniform sampler2D uMap; uniform sampler2D uNormal; uniform vec3 uTint; uniform vec3 uSun; uniform vec3 uHaze;
uniform float uFlat; uniform float uRelief;
varying vec3 vNw; varying vec3 vWorld; varying vec2 vUv; varying vec3 vEast; varying vec3 vNorth;
void main(){
  vec3 N = normalize(vNw);
  vec3 V = normalize(cameraPosition - vWorld);
  vec3 base = texture2D(uMap, vUv).rgb * uTint;
  // Relief: the normal map (scripts/make_normal_map.py) is east, north, up on the sphere.
  vec3 t = texture2D(uNormal, vUv).xyz * 2.0 - 1.0;
  vec3 Nd = normalize(normalize(vEast) * t.x + normalize(vNorth) * t.y + N * t.z);
  float ndl = dot(N, uSun);
  float diff = smoothstep(-0.08, 0.55, ndl);
  // Slopes facing the Sun brighten and slopes facing away darken, most strongly at low Sun near the terminator.
  float relief = clamp(dot(Nd, uSun) / max(ndl, 0.12), 0.0, 2.2);
  float rim = pow(1.0 - clamp(dot(N, V), 0.0, 1.0), 3.0);
  vec3 lit = base * (0.12 + diff * 1.1 * mix(1.0, relief, uRelief)) + uHaze * rim * (0.04 + 0.85 * smoothstep(-0.35, 0.3, ndl));
  // Even light for figures: a hillshade lit from the upper left of the view.
  vec3 right = vec3(viewMatrix[0][0], viewMatrix[1][0], viewMatrix[2][0]);
  vec3 up = vec3(viewMatrix[0][1], viewMatrix[1][1], viewMatrix[2][1]);
  vec3 Lv = normalize(up * 0.7 - right * 0.5 + V * 0.6);
  float hill = 1.0 + uRelief * 1.6 * (dot(Nd, Lv) - dot(N, Lv));
  vec3 flat_ = base * 1.05 * clamp(hill, 0.4, 1.6) + uHaze * rim * 0.2;
  gl_FragColor = vec4(mix(lit, flat_, uFlat), 1.0);
  ${OUTPUT}
}`;

// Data layers over the globe: shaded with the terrain, but never darker than half so the night side stays readable.
export const overlayFrag = /* glsl */ `
uniform sampler2D uMap; uniform vec3 uSun; uniform float uFlat;
varying vec3 vNw; varying vec3 vWorld; varying vec2 vUv;
void main(){
  vec4 c = texture2D(uMap, vUv);
  float light = mix(0.5 + 0.6 * smoothstep(-0.15, 0.45, dot(normalize(vNw), uSun)), 1.0, uFlat);
  gl_FragColor = vec4(c.rgb * light, c.a);
  ${OUTPUT}
}`;

// The thin atmosphere seen past the limb (ESL haloFrag), brightest on the day side; drawn on the back faces.
export const hazeFrag = /* glsl */ `
uniform vec3 uHaze; uniform vec3 uSun; uniform float uFlat;
varying vec3 vNw; varying vec3 vWorld; varying vec2 vUv;
void main(){
  vec3 N = normalize(vNw);
  vec3 V = normalize(cameraPosition - vWorld);
  float f = pow(clamp(-dot(N, V), 0.0, 1.0), 2.2) * 1.6;
  float lit = mix(smoothstep(-0.45, 0.25, dot(N, uSun)), 0.6, uFlat);
  float a = f * (0.04 + lit);
  gl_FragColor = vec4(uHaze * a, a);
}`;

// The Sun's disc: brightness falls toward the limb (a linear law, u = 0.6) and reddens there.
export const sunVert = /* glsl */ `
varying vec3 vN; varying vec3 vView;
void main(){
  vec4 mv = modelViewMatrix * vec4(position, 1.0);
  vN = normalize(normalMatrix * normal);
  vView = -mv.xyz;
  gl_Position = projectionMatrix * mv;
}`;

export const sunFrag = /* glsl */ `
uniform vec3 uColor;
varying vec3 vN; varying vec3 vView;
void main(){
  float mu = clamp(dot(normalize(vN), normalize(vView)), 0.0, 1.0);
  float I = 1.0 - 0.6 * (1.0 - mu);
  vec3 limbTint = mix(vec3(1.0, 0.55, 0.25), vec3(1.0), pow(I, 0.8));
  gl_FragColor = vec4(uColor * limbTint * I * 1.6, 1.0);
}`;

export const glowVert = /* glsl */ `
varying vec2 vUv;
void main(){ vUv = uv; gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }`;

// Billboard corona (ESL glowFrag); uScale is the quad's width in solar radii.
export const glowFrag = /* glsl */ `
uniform vec3 uColor; uniform float uScale; uniform float uStrength;
varying vec2 vUv;
void main(){
  vec2 p = (vUv - 0.5) * uScale;
  float r = max(length(p), 1.0);
  float a = exp(-(r - 1.0) * 1.2) * 0.55 + 0.35 / (r * r) + 0.9 / (r * r * r);
  a *= smoothstep(uScale * 0.5, uScale * 0.2, r) * uStrength;
  gl_FragColor = vec4(uColor * a, a);
}`;

// Stars as points (ESL STAR_VS / STAR_FS): brighter stars are larger, the brightest get a soft halo.
export const starVert = /* glsl */ `
attribute float aMag; attribute vec3 aColor;
uniform float uMagLimit; uniform float uPx;
varying vec3 vColor; varying float vRadius; varying float vHalf; varying float vGlow; varying float vInt;
void main(){
  gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
  float d = uMagLimit - aMag;
  vRadius = (0.55 + 0.26 * d + 0.03 * d * d) * uPx;
  vGlow = smoothstep(3.0, 7.0, d);
  vHalf = vRadius * (1.0 + 2.4 * vGlow) + 1.5 * uPx;
  vInt = clamp(0.30 + 0.45 * d, 0.0, 1.0);
  vColor = aColor;
  gl_PointSize = 2.0 * vHalf;
}`;

export const starFrag = /* glsl */ `
varying vec3 vColor; varying float vRadius; varying float vHalf; varying float vGlow; varying float vInt;
void main(){
  float r = length(gl_PointCoord - 0.5) * 2.0 * vHalf;
  float core = 1.0 - smoothstep(vRadius * 0.45, vRadius + 0.75, r);
  float halo = vGlow * 0.4 * exp(-1.9 * r / vRadius);
  vec3 col = mix(vColor, vec3(1.0), 0.18 * core * core) * core * vInt + vColor * halo;
  gl_FragColor = vec4(col, 1.0);
}`;
