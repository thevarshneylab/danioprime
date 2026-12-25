/**
 * Pyodide WebAssembly Worker for danioprime.
 *
 * Runs CPython + the pure-Python danioprime wheel off the main browser thread
 * so the UI never freezes during primer design and users can cancel long runs
 * immediately.
 */

let py = null;

self.addEventListener("message", async (ev) => {
  const msg = ev.data || {};
  if (msg.type === "init") {
    try {
      self.postMessage({ type: "status", message: "Downloading Python WebAssembly runtime (~12 MB, cached)…" });
      const { loadPyodide } = await import(msg.pyodideUrl + "pyodide.mjs");
      py = await loadPyodide({ indexURL: msg.pyodideUrl });

      self.postMessage({ type: "status", message: "Loading danioprime wheel…" });
      const resp = await fetch(msg.wheelUrl);
      if (!resp.ok) throw new Error(`could not fetch ${msg.wheelUrl} (HTTP ${resp.status})`);
      py.FS.writeFile("/danioprime.whl", new Uint8Array(await resp.arrayBuffer()));
      py.runPython('import sys; sys.path.insert(0, "/danioprime.whl")');

      const metaJson = py.runPython(
        "import json\nfrom danioprime.webapp import ui_metadata\njson.dumps(ui_metadata())"
      );
      const pyver = py.runPython(
        'import sys; ".".join(map(str, sys.version_info[:2]))'
      );
      self.postMessage({
        type: "ready",
        meta: JSON.parse(metaJson),
        pyver,
      });
    } catch (err) {
      self.postMessage({
        type: "init_error",
        error: err?.message || String(err),
      });
    }
    return;
  }

  if (msg.type === "run") {
    if (!py) {
      self.postMessage({
        type: "result",
        id: msg.id,
        result: { ok: false, error: "Python WebAssembly worker is not initialised yet." },
      });
      return;
    }
    try {
      py.globals.set("_payload", JSON.stringify(msg.payload));
      const text = py.runPython(
        "from danioprime.webapp import run_json\nrun_json(_payload)"
      );
      self.postMessage({ type: "result", id: msg.id, result: JSON.parse(text) });
    } catch (err) {
      self.postMessage({
        type: "result",
        id: msg.id,
        result: {
          ok: false,
          error: `The Python runtime raised an error: ${err?.message || String(err)}`,
        },
      });
    }
  }
});
