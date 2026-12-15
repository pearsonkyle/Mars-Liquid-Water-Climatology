import { lazy, Suspense } from "react";
import { App as Explorer } from "./App";
import { BRAIN_CORAL_SITE, REPO } from "./links";
import { hrefFor, useRoute } from "./router";

const Analyze = lazy(() => import("./pages/Analyze"));
const Methods = lazy(() => import("./pages/Methods"));

export function Shell() {
  const route = useRoute();
  const tab = (page: typeof route.page, label: string) => (
    <a href={hrefFor(page)} className={route.page === page ? "on" : undefined} aria-current={route.page === page ? "page" : undefined}>
      {label}
    </a>
  );
  return (
    <>
      <nav className="topnav" aria-label="Site">
        <span className="brand">Mars Liquid Water Climatology</span>
        {tab("explore", "Explore")}
        {tab("analyze", "Analyze")}
        {tab("methods", "Methods")}
        <span className="spacer" />
        <a href={BRAIN_CORAL_SITE} target="_blank" rel="noreferrer">
          <span className="long">Brain coral study and classifier ↗</span><span className="short">Brain coral ↗</span>
        </a>
        <a href={REPO} target="_blank" rel="noreferrer">Code ↗</a>
      </nav>
      {route.page === "explore" ? (
        <Explorer />
      ) : (
        <Suspense fallback={<p className="page-loading">Loading…</p>}>
          {route.page === "analyze" ? <Analyze /> : <Methods tab={route.tab} />}
        </Suspense>
      )}
    </>
  );
}
