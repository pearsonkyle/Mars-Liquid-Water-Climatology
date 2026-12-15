// Small SVG charts for the Analyze page: one y-axis each, thin lines, a hover readout.
import { useState, type ReactNode } from "react";

export interface Series {
  name: string;
  color: string;
  x: ArrayLike<number>;
  y: ArrayLike<number>;
  dash?: string;
}

interface Axis {
  min: number;
  max: number;
  ticks: number[];
  log?: boolean;
  invert?: boolean;
  label: string;
  fmt?: (v: number) => string;
}

const W = 760, H = 300, L = 54, R = 14, T = 10, B = 38;

function scale(a: Axis, lo: number, hi: number) {
  const f = (v: number) => (a.log ? Math.log10(v) : v);
  const s0 = f(a.min), s1 = f(a.max);
  return (v: number) => {
    const t = (f(v) - s0) / (s1 - s0);
    return a.invert ? lo + t * (hi - lo) : hi - t * (hi - lo);
  };
}

export function niceTicks(min: number, max: number, n = 6): number[] {
  const span = max - min;
  const step0 = span / n;
  const mag = 10 ** Math.floor(Math.log10(step0));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => s >= step0) ?? mag * 10;
  const out: number[] = [];
  for (let v = Math.ceil(min / step) * step; v <= max + 1e-9; v += step) out.push(+v.toFixed(10));
  return out;
}

export function LineChart({ title, x, y, series, refs = [], hover, children }: {
  title: string;
  x: Axis;
  y: Axis;
  series: Series[];
  refs?: { at: number; label: string; vertical: boolean }[];
  hover: (px: number, py: number) => string | null;
  children?: ReactNode;
}) {
  const sx = scale({ ...x, invert: true }, L, W - R);
  const sy = scale(y, T, H - B);
  const [tip, setTip] = useState<{ x: number; y: number; text: string } | null>(null);
  const toData = (px: number, py: number) => {
    const inv = (a: Axis, p: number, lo: number, hi: number, flip: boolean) => {
      let t = (p - lo) / (hi - lo);
      if (flip) t = 1 - t;
      const f0 = a.log ? Math.log10(a.min) : a.min, f1 = a.log ? Math.log10(a.max) : a.max;
      const v = f0 + t * (f1 - f0);
      return a.log ? 10 ** v : v;
    };
    return [inv(x, px, L, W - R, false), inv(y, py, T, H - B, !y.invert)];
  };
  return (
    <figure className="chart">
      <h3>{title}</h3>
      <div className="keyrow">
        {series.map((s) => (
          <span key={s.name}><i style={{ background: s.color }} />{s.name}</span>
        ))}
      </div>
      <svg viewBox={`0 0 ${W} ${H}`} role="img" aria-label={title}
        onMouseMove={(e) => {
          const r = (e.currentTarget as SVGSVGElement).getBoundingClientRect();
          const px = ((e.clientX - r.left) / r.width) * W, py = ((e.clientY - r.top) / r.height) * H;
          if (px < L || px > W - R || py < T || py > H - B) return setTip(null);
          const [dx, dy] = toData(px, py);
          const text = hover(dx, dy);
          setTip(text ? { x: e.clientX - r.left, y: e.clientY - r.top, text } : null);
        }}
        onMouseLeave={() => setTip(null)}>
        {y.ticks.map((t) => (
          <g key={`y${t}`}>
            <line x1={L} x2={W - R} y1={sy(t)} y2={sy(t)} stroke="#2a303b" strokeWidth={1} />
            <text x={L - 6} y={sy(t) + 4} fill="#9aa3ad" fontSize={11} textAnchor="end">{y.fmt ? y.fmt(t) : t}</text>
          </g>
        ))}
        {x.ticks.map((t) => (
          <text key={`x${t}`} x={sx(t)} y={H - B + 16} fill="#9aa3ad" fontSize={11} textAnchor="middle">{x.fmt ? x.fmt(t) : t}</text>
        ))}
        <text x={(L + W - R) / 2} y={H - 4} fill="#9aa3ad" fontSize={11.5} textAnchor="middle">{x.label}</text>
        <text transform={`translate(13 ${(T + H - B) / 2}) rotate(-90)`} fill="#9aa3ad" fontSize={11.5} textAnchor="middle">{y.label}</text>
        {refs.map((r) => r.vertical ? (
          <g key={r.label}>
            <line x1={sx(r.at)} x2={sx(r.at)} y1={T} y2={H - B} stroke="#9aa3ad" strokeDasharray="3 3" />
            <text x={sx(r.at) + 4} y={T + 11} fill="#9aa3ad" fontSize={10.5}>{r.label}</text>
          </g>
        ) : (
          <g key={r.label}>
            <line x1={L} x2={W - R} y1={sy(r.at)} y2={sy(r.at)} stroke="#9aa3ad" strokeDasharray="3 3" />
            <text x={W - R - 4} y={sy(r.at) - 4} fill="#9aa3ad" fontSize={10.5} textAnchor="end">{r.label}</text>
          </g>
        ))}
        {series.map((s) => {
          let d = "";
          let pen = false;
          for (let i = 0; i < s.x.length; i++) {
            const xv = s.x[i], yv = s.y[i];
            if (!Number.isFinite(xv) || !Number.isFinite(yv)) { pen = false; continue; }
            d += `${pen ? "L" : "M"}${sx(xv).toFixed(1)} ${sy(yv).toFixed(1)}`;
            pen = true;
          }
          return <path key={s.name} d={d} fill="none" stroke={s.color} strokeWidth={2} strokeDasharray={s.dash} strokeLinejoin="round" />;
        })}
        {children}
      </svg>
      {tip && <div className="tip" style={{ left: Math.min(tip.x + 12, 600), top: tip.y + 12 }}>{tip.text}</div>}
    </figure>
  );
}
