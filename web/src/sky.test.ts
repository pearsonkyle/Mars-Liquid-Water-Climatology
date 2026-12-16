import { describe, expect, it } from "vitest";
import { SEMI_MAJOR_AU } from "./model/orbit";
import { bvToRgb, marsPosition, seasonOf, spinAxis, sunDirection } from "./sky";

const today = { obliquity: 25.19, eccentricity: 0.0934, lsPerihelion: 251 };
const dot = (a: number[], b: number[]) => a.reduce((s, v, i) => s + v * b[i], 0);

describe("sky frame", () => {
  it("puts the Sun on +x at northern summer solstice and moves it counterclockwise seen from north", () => {
    const s90 = sunDirection(90);
    expect(s90[0]).toBeCloseTo(1, 12);
    expect(s90[2]).toBeCloseTo(0, 12);
    const a = sunDirection(10), b = sunDirection(11);
    // y component of a × b is positive: counterclockwise about +y
    expect(a[2] * b[0] - a[0] * b[2]).toBeGreaterThan(0);
  });

  it("gives the Sun a declination of ± the obliquity at the solstices and 0 at the equinoxes", () => {
    const axis = spinAxis(25.19);
    const dec = (ls: number) => Math.asin(dot(sunDirection(ls), axis)) * (180 / Math.PI);
    expect(dec(90)).toBeCloseTo(25.19, 9);
    expect(dec(270)).toBeCloseTo(-25.19, 9);
    expect(dec(0)).toBeCloseTo(0, 9);
    expect(dec(180)).toBeCloseTo(0, 9);
  });

  it("puts Mars nearest the Sun at perihelion, a(1 - e) away", () => {
    const r = (ls: number) => Math.hypot(...marsPosition(today, ls));
    expect(r(251)).toBeCloseTo(SEMI_MAJOR_AU * (1 - 0.0934), 10);
    expect(r(71)).toBeCloseTo(SEMI_MAJOR_AU * (1 + 0.0934), 10);
    // Mars sits opposite the Sun's direction
    expect(dot(marsPosition(today, 30), sunDirection(30))).toBeLessThan(0);
  });

  it("names the seasons", () => {
    expect(seasonOf(0)).toBe("northern spring");
    expect(seasonOf(95)).toBe("northern summer");
    expect(seasonOf(-10)).toBe("northern winter");
  });

  it("colours stars by B-V: hot stars blue, cool stars red, the Sun near white", () => {
    const [rb, , bb] = bvToRgb(-0.3);
    expect(bb).toBeGreaterThan(rb);
    const [rr, , br] = bvToRgb(1.6);
    expect(rr).toBeGreaterThan(br);
    const sun = bvToRgb(0.65);
    expect(Math.min(...sun)).toBeGreaterThan(0.7);
    expect(bvToRgb(null)).toEqual(bvToRgb(0.6));
  });
});
