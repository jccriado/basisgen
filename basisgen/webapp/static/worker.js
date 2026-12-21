// BasisGen in Pyodide, for the page (app.js). Messages:
//   in:  {id, call, args, needs}   a call of basisgen/webapp/api.py
//   out: {id, answer}              its JSON answer ({"result": ...} or {"error": ...})
//        {id, progress: [stage, done, total]}
//        {status: text}            while loading; {ready: true} when loaded
//        {failed: text}            if it cannot load: the cause, for the page
const PYODIDE = "https://cdn.jsdelivr.net/pyodide/v314.0.8/full/";

const status = (text) => postMessage({ status: text });
const loaded = new Set();
const message = (error) => String((error && error.message) || error);

// what is being loaded, for the message of a failure
let step = "";

// Pyodide's loadPackage reports some failures without throwing
async function loadPackages(pyodide, names) {
  const errors = [];
  await pyodide.loadPackage(names, { messageCallback: () => {}, errorCallback: (text) => errors.push(text) });
  if (errors.length) throw new Error(errors.join("; "));
}

const ready = (async () => {
  step = "Python (Pyodide)";
  status("Loading Python");
  // imported here, not at the top, so that a failure is reported
  const { loadPyodide } = await import(PYODIDE + "pyodide.mjs");
  const pyodide = await loadPyodide({ indexURL: PYODIDE });
  step = "SymPy";
  status("Loading SymPy");
  await loadPackages(pyodide, ["sympy"]);
  step = "BasisGen (basisgen.zip, from this site)";
  status("Loading BasisGen");
  const response = await fetch(new URL("basisgen.zip", self.location.href));
  if (!response.ok) throw new Error(`basisgen.zip: ${response.status} ${response.statusText}`);
  pyodide.unpackArchive(await response.arrayBuffer(), "zip", { extractDir: "/home/pyodide/basisgen-package" });
  pyodide.runPython(`
import sys
sys.path.insert(0, "/home/pyodide/basisgen-package")
from basisgen.webapp.api import Session
session = Session()
`);
  return pyodide;
})();

ready.then(() => postMessage({ ready: true }),
           (error) => postMessage({ failed: `${step} could not be loaded: ${message(error)}` }));

onmessage = async (event) => {
  const { id, call, args, needs } = event.data;
  let pyodide;
  try {
    pyodide = await ready;
    const missing = (needs || []).filter((name) => !loaded.has(name));
    if (missing.length) {
      postMessage({ id, progress: ["loading " + missing.join(", "), null, null] });
      await loadPackages(pyodide, missing);
      missing.forEach((name) => loaded.add(name));
    }
  } catch (error) {
    postMessage({ id, answer: JSON.stringify({ error: message(error) }) });
    return;
  }
  const progress = (stage, done, total) => postMessage({ id, progress: [stage, done ?? null, total ?? null] });
  const session = pyodide.globals.get("session");
  try {
    postMessage({ id, answer: session.call(call, JSON.stringify(args || {}), progress) });
  } catch (error) {
    postMessage({ id, answer: JSON.stringify({ error: message(error) }) });
  } finally {
    session.destroy();
  }
};
