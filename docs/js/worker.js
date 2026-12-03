// Runs HEI10 simulations off the main thread. Each message is one simulation job (see HEI10.runJob).
importScripts('model.js');

self.onmessage = (ev) => {
  try {
    const result = self.HEI10.runJob(ev.data);
    self.postMessage({ ok: true, result }, self.HEI10.transferables(result));
  } catch (err) {
    self.postMessage({ ok: false, error: String(err && err.message || err) });
  }
};
