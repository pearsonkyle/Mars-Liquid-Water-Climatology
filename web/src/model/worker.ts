import { runCase, type CaseParams } from "./analyze";

self.onmessage = (ev: MessageEvent<CaseParams>) => {
  try {
    const t0 = performance.now();
    const result = runCase(ev.data);
    self.postMessage({ ok: true, result, ms: performance.now() - t0 });
  } catch (err) {
    self.postMessage({ ok: false, error: err instanceof Error ? err.message : String(err) });
  }
};
