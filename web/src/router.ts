// Hash routes, so the static build works from any folder (GitHub Pages serves it under /<repo>/).
import { useEffect, useState } from "react";

export type Page = "explore" | "analyze" | "methods";
export const METHOD_TABS = ["methods", "data", "validation", "reproduce", "references", "cite"] as const;
export type MethodTab = (typeof METHOD_TABS)[number];

export interface Route {
  page: Page;
  tab: MethodTab;
}

export function parseHash(hash: string): Route {
  const parts = hash.replace(/^#\/?/, "").split("/").filter(Boolean);
  const page: Page = parts[0] === "analyze" || parts[0] === "methods" ? parts[0] : "explore";
  const tab = (METHOD_TABS as readonly string[]).includes(parts[1] ?? "") ? (parts[1] as MethodTab) : "methods";
  return { page, tab };
}

export const hrefFor = (page: Page, tab?: MethodTab): string =>
  page === "explore" ? "#/" : page === "methods" && tab ? `#/methods/${tab}` : `#/${page}`;

export function useRoute(): Route {
  const [route, setRoute] = useState(() => parseHash(window.location.hash));
  useEffect(() => {
    const on = () => setRoute(parseHash(window.location.hash));
    window.addEventListener("hashchange", on);
    return () => window.removeEventListener("hashchange", on);
  }, []);
  return route;
}
