import { describe, expect, it } from "vitest";
import { hrefFor, parseHash } from "./router";

describe("router", () => {
  it("parses pages and method tabs, falling back safely", () => {
    expect(parseHash("")).toEqual({ page: "explore", tab: "methods" });
    expect(parseHash("#/analyze")).toEqual({ page: "analyze", tab: "methods" });
    expect(parseHash("#/methods/validation")).toEqual({ page: "methods", tab: "validation" });
    expect(parseHash("#/methods/<script>")).toEqual({ page: "methods", tab: "methods" });
    expect(parseHash("#/nowhere")).toEqual({ page: "explore", tab: "methods" });
  });
  it("round-trips links", () => {
    expect(parseHash(hrefFor("methods", "cite"))).toEqual({ page: "methods", tab: "cite" });
    expect(parseHash(hrefFor("explore"))).toEqual({ page: "explore", tab: "methods" });
  });
});
