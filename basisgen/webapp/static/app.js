// The page of the BasisGen web app: the definition of an EFT (view
// "define") and the results of its methods (view "results"). BasisGen runs
// in the browser, in Pyodide, in a worker (worker.js): `call` sends it the
// calls of basisgen/webapp/api.py.
"use strict";

// ---------------------------------------------------------------- helpers

function h(tag, attrs, ...children) {
  const element = document.createElement(tag);
  for (const [key, value] of Object.entries(attrs || {})) {
    if (value === undefined || value === null || value === false) continue;
    if (key === "class") element.className = value;
    else if (key === "dataset") Object.assign(element.dataset, value);
    else if (key.startsWith("on")) element.addEventListener(key.slice(2), value);
    else if (key === "value") element.value = value;
    else if (key === "checked") element.checked = !!value;
    else element.setAttribute(key, value === true ? "" : value);
  }
  for (const child of children.flat(Infinity)) {
    if (child === undefined || child === null || child === false) continue;
    element.append(child instanceof Node ? child : document.createTextNode(String(child)));
  }
  return element;
}

const $ = (id) => document.getElementById(id);

function fraction(text) {
  const [numerator, denominator] = String(text).split("/");
  return Number(numerator) / (denominator === undefined ? 1 : Number(denominator));
}

function number(value) {
  return value === null || value === undefined ? "—" : Number(value).toLocaleString("en-US");
}

function plural(n, word, many) {
  return `${number(n)} ${n === 1 ? word : many || word + "s"}`;
}

// ---------------------------------------------------------------- Python

// `missing`: the ids of the results of the page that Python does not have
// since it was restarted (a cancel): `resultCall` computes them again
const python = { worker: null, ready: false, status: "", failed: null, calls: new Map(), next: 1,
                 missing: new Set(), restoring: new Map() };

function startPython() {
  if (python.worker) python.worker.terminate();
  Object.assign(python, { ready: false, failed: null, status: "Loading Python" });
  try {
    python.worker = new Worker("worker.js", { type: "module" });
  } catch (error) {  // a file:// page, or a browser without module workers
    python.worker = null;
    fail(`the browser did not start its worker (${error.message})`);
    return;
  }
  python.worker.onmessage = (event) => {
    const message = event.data;
    if (message.status) {
      python.status = message.status;
    } else if (message.ready) {
      python.ready = true;
      if (state.meta) renderMethods();
    } else if (message.failed) {
      fail(message.failed);
    } else {
      const pending = python.calls.get(message.id);
      if (!pending) return;
      if (message.progress) {
        if (pending.progress) pending.progress(...message.progress);
        return;
      }
      python.calls.delete(message.id);
      const answer = JSON.parse(message.answer);
      if ("error" in answer) {
        const error = new Error(answer.error);
        error.details = answer.details;
        pending.reject(error);
      } else {
        pending.resolve(answer.result);
      }
      return;
    }
    renderJobs();
  };
  python.worker.onerror = (event) => {
    event.preventDefault();
    fail(event.message || "the worker of the page (worker.js) could not be loaded");
  };
  renderJobs();
  if (!state.meta) $("methods").replaceChildren(h("p", { class: "muted" }, "Loading Python in this page: the first visit downloads about 11 MB."));
}

function fail(message) {
  python.failed = message;
  for (const pending of python.calls.values()) pending.reject(new Error("Python could not start: " + message));
  python.calls.clear();
  renderJobs();
  renderFailure();
}

// what to do when Python cannot start, with a Retry
function renderFailure() {
  const advice = location.protocol === "file:"
    ? ["Browsers do not run the Python worker of a page opened as a file (file://). Serve the page over http: ",
       h("code", {}, "python -m basisgen.webapp"), " serves it at a local address (or run ",
       h("code", {}, "python -m http.server"), " in the directory of the built site), and open that address."]
    : ["The page loads Python (Pyodide), SymPy and NumPy from cdn.jsdelivr.net (about 11 MB on the first visit, "
       + "then from the browser's cache), and runs BasisGen in it. Check that this browser can reach "
       + "cdn.jsdelivr.net (network, proxy, content blocker), then retry."];
  $("methods").replaceChildren(h("div", { class: "failure" },
    h("p", { class: "error" }, "Python could not start: " + python.failed),
    h("p", { class: "small" }, advice),
    h("button", { class: "primary", onclick: () => connect() }, "Retry")));
}

function restartPython() {
  if (python.worker) python.worker.terminate();
  const pending = [...python.calls.values()];
  python.calls.clear();
  startPython();
  for (const call of pending) call.reject(new Error("cancelled"));
}

// A call of basisgen/webapp/api.py: `needs`, the packages of Pyodide that
// it needs; `progress(stage, done, total)`, called while it runs.
function call(name, args, options = {}) {
  return new Promise((resolve, reject) => {
    if (python.failed || !python.worker) return reject(new Error("Python could not start: " + (python.failed || "no worker")));
    const id = python.next++;
    python.calls.set(id, { resolve, reject, progress: options.progress });
    python.worker.postMessage({ id, call: name, args: args || {}, needs: options.needs || [] });
  });
}

// A call about a result (`args.result_id`): if Python lost the result in a
// restart, it is computed again first (a job, which can be cancelled).
async function resultCall(name, args, options) {
  await restoreResult(args.result_id);
  return call(name, args, options);
}

function restoreResult(id) {
  if (!python.missing.has(id)) return Promise.resolve();
  if (!python.restoring.has(id)) {
    const detail = state.details[id];
    const method = state.meta.methods.find((item) => item.id === detail.method);
    const job = { id: state.nextJob++, method: detail.method, status: "running", restore: true,
                  title: detail.title, stage: "computing again" };
    state.jobs.push(job);
    renderJobs();
    const promise = call("restore", { result_id: id, spec: detail.spec, method: detail.method, options: detail.options,
                                      edits: (detail.view && detail.view.edits) || null, parent: detail.parent },
      { needs: method.needs, progress: (stage, done, total) => {
        Object.assign(job, { stage: `computing again: ${stage}`, done, total });
        renderJobs();
      } })
      .then(() => {
        python.missing.delete(id);
        dismiss(job);
      }, (error) => {
        if (job.status !== "cancelled") Object.assign(job, { status: "error", error: error.message });
        renderJobs();
        throw error;
      })
      .finally(() => {
        python.restoring.delete(id);
        pump();
      });
    python.restoring.set(id, promise);
  }
  return python.restoring.get(id);
}

// The text shown while a call waits: Python runs one call at a time, and a
// running method holds the others back.
function waitingText(text) {
  const job = state.jobs.find((item) => item.status === "running");
  return job ? `${text}: Python is busy with ${job.title}, and does this when it ends (or cancel it).` : text + "…";
}

function debounce(fn, ms) {
  let timer = null;
  return (...args) => {
    clearTimeout(timer);
    timer = setTimeout(() => fn(...args), ms);
  };
}

function download(name, content, type) {
  const blob = content instanceof Blob ? content : new Blob([content], { type: type || "text/plain" });
  const url = URL.createObjectURL(blob);
  const link = h("a", { href: url, download: name });
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function math(latex, fallback) {
  // KaTeX when it loaded, the text otherwise
  if (window.katex) {
    const span = h("span", { class: "math" });
    try {
      window.katex.render(latex, span, { throwOnError: true, displayMode: false, strict: "ignore" });
      return span;
    } catch (error) {
      console.warn("KaTeX:", error.message, latex);
    }
  }
  return h("span", { class: "math-text" }, fallback !== undefined ? fallback : latex);
}

function toast(message, kind) {
  const box = $("toasts") || document.body.appendChild(h("div", { id: "toasts" }));
  const item = h("div", { class: "toast " + (kind || "") }, message,
    h("button", { class: "ghost small", "aria-label": "Dismiss", onclick: () => item.remove() }, "×"));
  box.append(item);
  if (kind !== "error") setTimeout(() => item.remove(), 4000);
}

async function copy(text) {
  try {
    await navigator.clipboard.writeText(text);
    toast("Copied");
  } catch (error) {
    toast("Could not copy: " + error.message, "error");
  }
}

// ---------------------------------------------------------------- state

const STORAGE = "basisgen.webapp.v1";

const state = {
  meta: null,
  spec: null,
  check: null,        // the last answer of the check of the spec
  factors: [],        // the simple factors of the algebra (from the last check)
  options: {},        // {method: {option: value}}
  results: [],        // summaries, oldest first
  selected: null,     // the id of the result on show
  details: {},        // {result id: the result and its view}
  shown: null,        // the result whose view is on show
  operators: {},      // {"result/side/class": the operators of a class}
  jobs: [],           // the calls of methods: queued, running, done, ...
  nextJob: 1,
  renames: {},        // {result id: {theory: {parameter: new name}}}: the FeynRules export of a basis
  theoryParameters: {}, // {"result/theory": the parameters of that Lagrangian}
  ui: { render: "latex", query: "", dimensions: null, basisOnly: false, side: "eft",
        format: "text", exportOptions: {} },
};

function emptySpec() {
  return { format: "basisgen.webapp.eft", version: 1, name: "", algebra: "", n_u1: 0, fields: [] };
}

function save() {
  try {
    localStorage.setItem(STORAGE, JSON.stringify({ spec: state.spec, options: state.options,
                                                   render: state.ui.render }));
  } catch (error) { /* storage full or off */ }
}

function load() {
  try {
    const stored = JSON.parse(localStorage.getItem(STORAGE) || "null");
    if (stored) {
      state.spec = stored.spec && typeof stored.spec === "object" && Array.isArray(stored.spec.fields) ? stored.spec : null;
      state.options = stored.options || {};
      state.ui.render = stored.render || "latex";
    }
  } catch (error) { /* ignore */ }
}

// ---------------------------------------------------------------- views

function showView(name) {
  for (const view of ["define", "results"]) {
    $("view-" + view).hidden = view !== name;
    $("tab-" + view).setAttribute("aria-selected", view === name ? "true" : "false");
  }
  if (name === "results") renderResults();
  history.replaceState(null, "", "#" + name);
}

// ---------------------------------------------------------------- define

function newField() {
  const used = new Set(state.spec.fields.map((field) => field.name));
  let n = state.spec.fields.length + 1;
  while (used.has("X" + n)) n += 1;
  return { name: "X" + n, lorentz: "scalar", irrep: state.factors.map(() => ""),
           charges: Array(state.spec.n_u1).fill("0"), flavors: 1, real: false, heavy: false, mass: "" };
}

function setSpec(spec) {
  state.spec = JSON.parse(JSON.stringify(spec));
  checkedFactors = null;  // the irreps of a new spec are not resized
  renderSpecHeader();
  renderFields();
  requestCheck(true);
}

function renderSpecHeader() {
  $("theory-name").value = state.spec.name || "";
  $("algebra").value = state.spec.algebra || "";
  $("n-u1").value = state.spec.n_u1 || 0;
}

// the simple factors of the last check that had a valid algebra (null: none
// since the spec was set): when their number changes, the irreps of the
// fields that were written for them are trimmed or padded with the singlet
let checkedFactors = null;

function resizeIrreps(factors) {
  const previous = checkedFactors;
  checkedFactors = factors;
  if (!previous || previous.length === factors.length) return false;
  let changed = false;
  for (const field of state.spec.fields) {
    if (!Array.isArray(field.irrep) || field.irrep.length !== previous.length) continue;
    field.irrep = factors.map((_, position) => field.irrep[position] ?? "");
    changed = true;
  }
  return changed;
}

const requestCheck = (() => {
  let counter = 0;
  const run = async () => {
    const mine = ++counter;
    save();
    if (!state.meta) return;  // checked when Python is there
    let answer;
    try {
      answer = await call("check", { spec: state.spec });
      if (mine !== counter) return;
    } catch (error) {
      if (mine !== counter || error.message === "cancelled") return;
      answer = { ok: false, errors: [{ field: null, key: null, message: error.message }] };
    }
    state.check = answer;
    if (answer.factors) {
      state.factors = answer.factors;
      if (resizeIrreps(answer.factors)) {
        renderFields();
        return run();  // again, with the irreps resized
      }
    }
    // the table is built again only when its columns or rows change: an
    // input that is being typed in keeps its focus
    if ($("fields-table").dataset.shape !== tableShape()) renderFields();
    else markFields();
    renderMessages();
    renderPython();
    renderMethods();
  };
  const later = debounce(run, 250);
  return (now) => (now ? run() : later());
})();

// {field index: {entry: message}} of the errors of the last check, or of its
// notes (what the FeynRules exports or the matching problem refuse)
function fieldErrors(notes = false) {
  const out = {};
  const check = state.check || {};
  const list = notes ? (check.model && check.model.notes) || [] : check.errors || [];
  for (const error of list) {
    if (error.field === null || error.field === undefined) continue;
    const entry = out[error.field] = out[error.field] || {};
    const key = error.key || "name";
    entry[key] = entry[key] ? entry[key] + "\n" + error.message : error.message;
  }
  return out;
}

function lorentzType(id) {
  return state.meta.lorentz.find((type) => type.id === id) || {};
}

// what the rows and columns of the field table depend on
function tableShape() {
  return JSON.stringify([state.factors.map((factor) => [factor.id, factor.rank]), Number(state.spec.n_u1) || 0,
    state.spec.fields.map((field) => {
      const type = lorentzType(field.lorentz);
      return [field.lorentz, !type.heavy && !!field.heavy, !type.massive && !!field.mass];
    })]);
}

// the Dynkin labels typed for a factor of rank `rank`, as "1 0" (empty: the
// singlet), or null if they are not labels
function normalLabels(text, rank) {
  const parts = String(text || "").replace(/,/g, " ").trim().split(/\s+/).filter(Boolean);
  if (!parts.length) return Array(rank).fill("0").join(" ");
  return parts.every((part) => /^\d+$/.test(part)) ? parts.map(Number).join(" ") : null;
}

// a menu of the common irreps of `factor` (see `spec.named_irreps`) next to
// the `input` of the Dynkin labels of the irrep of `field` at `position`:
// it shows the name of the irrep typed, and a choice types its labels
function irrepMenu(factor, field, position, input) {
  const named = factor.irreps || [];
  const name = h("span", { class: "irrep-name" });
  const select = h("select", { "aria-label": `Common irreps of ${factor.id}`,
      onchange: (event) => {
        input.value = field.irrep[position] = event.target.value;
        show();
        requestCheck();
      } },
    h("option", { value: "", disabled: true }, "Other: type its Dynkin labels"),
    named.map((irrep) => h("option", { value: irrep.labels },
      `${irrep.name}${irrep.title ? " · " + irrep.title : ""}  (${irrep.labels})`)));
  const show = () => {
    const labels = normalLabels(input.value, factor.rank);
    const index = named.findIndex((irrep) => irrep.labels === labels);
    select.selectedIndex = index + 1;
    name.textContent = index < 0 ? "other" : named[index].name;
    name.classList.toggle("other", index < 0);
  };
  input.addEventListener("input", show);
  show();
  return h("span", { class: "irrep-menu", title: `A common irrep of ${factor.id}` }, name, select);
}

function renderFields() {
  const table = $("fields-table");
  const factors = state.factors;
  const nU1 = Number(state.spec.n_u1) || 0;
  // the input being typed in, to give it back its focus and caret
  const active = table.contains(document.activeElement) && document.activeElement.dataset.key
    ? { row: document.activeElement.closest("tr").sectionRowIndex, key: document.activeElement.dataset.key,
        position: document.activeElement.dataset.position, start: document.activeElement.selectionStart,
        end: document.activeElement.selectionEnd } : null;
  const head = h("tr", {},
    h("th", {}, "Name"),
    h("th", {}, "Lorentz"),
    factors.length ? factors.map((factor) => h("th", { title: `The irrep of ${factor.id}: a common one from the menu, or its ${factor.rank} Dynkin label${factor.rank === 1 ? "" : "s"}` }, factor.id))
                   : h("th", { class: "muted" }, "Gauge"),
    Array.from({ length: nU1 }, (_, i) => h("th", { title: "U(1) charge" }, nU1 === 1 ? "U(1)" : `U(1)${"₁₂₃₄₅₆₇₈"[i]}`)),
    h("th", { title: "Number of flavors" }, "Flavors"),
    h("th", { title: "Listed without its conjugate" }, "Real"),
    h("th", { title: "Heavy, for the matching problem (scalars, Dirac spinors and massive vectors)" }, "Heavy"),
    h("th", { title: "The name of its mass parameter (empty: massless; scalars, Dirac spinors and massive vectors)" }, "Mass"),
    h("th", {}, "Irrep"),
    h("th", {}, ""));
  const body = state.spec.fields.map((field, index) => {
    const update = (key, value) => {
      field[key] = value;
      requestCheck();
    };
    const input = (key, className, attrs, position) => h("input", Object.assign({
      class: className, spellcheck: "false", dataset: { key, position },
    }, attrs));
    if (!Array.isArray(field.irrep)) field.irrep = [];
    const type = lorentzType(field.lorentz);
    return h("tr", {},
      h("td", {}, input("name", "name", { type: "text", value: field.name,
        "aria-label": "Name", oninput: (event) => update("name", event.target.value) })),
      h("td", {}, h("select", { "aria-label": "Lorentz type", dataset: { key: "lorentz" }, onchange: (event) => {
          const value = event.target.value;
          field.lorentz = value;
          field.real = state.meta.real_by_default.includes(value) ? true
            : value.endsWith("spinor") ? false : field.real;
          renderFields();
          requestCheck();
        } },
        state.meta.lorentz.map((type) => h("option", { value: type.id, selected: type.id === field.lorentz }, type.title)))),
      factors.length ? factors.map((factor, position) => {
          const labels = input("irrep", "irrep", {
            type: "text", value: field.irrep[position] || "",
            placeholder: Array(factor.rank).fill("0").join(" "), "aria-label": `Dynkin labels of the irrep of ${factor.id}`,
            oninput: (event) => { field.irrep[position] = event.target.value; requestCheck(); } }, String(position));
          return h("td", {}, h("span", { class: "irrep-cell" }, irrepMenu(factor, field, position, labels), labels));
        })
        : h("td", { class: "muted" }, "—"),
      Array.from({ length: nU1 }, (_, i) => h("td", {}, input("charges", "charge", {
        type: "text", value: (field.charges || [])[i] ?? "0",
        "aria-label": "Charge", oninput: (event) => {
          field.charges = field.charges || [];
          while (field.charges.length < nU1) field.charges.push("0");
          field.charges[i] = event.target.value;
          requestCheck();
        } }, String(i)))),
      h("td", {}, input("flavors", "flavors", { type: "number", min: 1, step: 1,
        value: field.flavors, "aria-label": "Flavors",
        oninput: (event) => update("flavors", event.target.value === "" ? "" : Number(event.target.value)) })),
      h("td", { class: "center" }, h("input", { type: "checkbox", checked: field.real, "aria-label": "Real",
        dataset: { key: "real" }, onchange: (event) => update("real", event.target.checked) })),
      // a field that cannot be heavy, or have a mass, has no box for it
      // (unless it has one already, as an error to undo)
      h("td", { class: "center" }, type.heavy || field.heavy
        ? h("input", { type: "checkbox", checked: field.heavy, "aria-label": "Heavy", dataset: { key: "heavy" },
            onchange: (event) => update("heavy", event.target.checked) })
        : h("span", { class: "muted", title: `A ${type.title || "field"} cannot be heavy` }, "—")),
      h("td", {}, type.massive || field.mass
        ? input("mass", "mass", { type: "text", value: field.mass, "aria-label": "Mass",
            oninput: (event) => update("mass", event.target.value) })
        : h("span", { class: "muted", title: `A ${type.title || "field"} is massless` }, "—")),
      h("td", { class: "summary" }),
      h("td", {}, h("button", { class: "ghost small", title: "Remove the field", "aria-label": "Remove",
        onclick: () => { state.spec.fields.splice(index, 1); renderFields(); requestCheck(); } }, "×")));
  });
  table.tHead.replaceChildren(head);
  table.tBodies[0].replaceChildren(...body);
  table.dataset.shape = tableShape();
  if (!state.spec.fields.length) {
    table.tBodies[0].append(h("tr", {}, h("td", { colspan: 99, class: "empty" },
      "No fields yet: add one, or load a preset.")));
  }
  markFields();
  if (active) {
    const row = table.tBodies[0].rows[active.row];
    const selector = `[data-key="${active.key}"]` + (active.position !== undefined ? `[data-position="${active.position}"]` : "");
    const element = row && row.querySelector(selector);
    if (element) {
      element.focus();
      try { element.setSelectionRange(active.start, active.end); } catch (error) { /* not a text input */ }
    }
  }
}

// the errors of the last check, and the summaries of the fields, on the
// table as it is
function markFields() {
  const table = $("fields-table");
  const errors = fieldErrors();
  const notes = fieldErrors(true);
  const summaries = (state.check && state.check.model && state.check.model.fields) || [];
  state.spec.fields.forEach((field, index) => {
    const row = table.tBodies[0].rows[index];
    if (!row) return;
    const bad = errors[index] || {};
    const noted = notes[index] || {};
    for (const element of row.querySelectorAll("[data-key]")) {
      const message = bad[element.dataset.key];
      const note = noted[element.dataset.key];
      element.classList.toggle("invalid", !!message);
      element.classList.toggle("noted", !message && !!note);
      element.title = message || note || "";
    }
    const mass = row.querySelector('input[data-key="mass"]');
    if (mass) mass.placeholder = field.heavy ? "required" : "massless";
    const summary = summaries[index];
    row.querySelector("td.summary").replaceChildren(...(summary ? [
      h("span", { class: "dim" }, summary.irrep),
      h("span", { class: "muted small" }, ` ${summary.statistics}, d=${summary.dimension}`),
    ] : []));
  });
  const algebra = $("algebra");
  const algebraError = ((state.check && state.check.errors) || []).find((error) => error.key === "algebra");
  algebra.classList.toggle("invalid", !!algebraError);
  algebra.title = algebraError ? algebraError.message : "";
  const global = (state.check && state.check.model && state.check.model.global) || [];
  $("algebra-factors").textContent = algebraError ? "" : (state.factors.length
    ? state.factors.map((factor) => `${factor.id} (rank ${factor.rank})`).join(" × ") : "no simple factors")
    + (global.length ? ` · global, with no field strength: ${global.join(", ")}` : "");
  const nameNote = ((state.check && state.check.model && state.check.model.notes) || [])
    .find((note) => note.key === "theory_name");
  $("theory-name").classList.toggle("noted", !!nameNote);
  $("theory-name").title = nameNote ? nameNote.message : "";
}

function renderMessages() {
  const box = $("spec-messages");
  const check = state.check || {};
  const errors = check.errors || [];
  const warnings = [...((check.model && check.model.warnings) || []),
                    ...((check.model && check.model.notes) || []).map((note) => note.message)];
  box.replaceChildren(
    errors.length ? h("ul", { class: "messages errors" }, errors.map((error) => h("li", {}, error.message))) : "",
    warnings.length ? h("ul", { class: "messages warnings" }, warnings.map((warning) => h("li", {}, warning))) : "");
}

function renderPython() {
  const check = state.check || {};
  $("python-code").textContent = check.ok ? check.python : "# fix the errors of the theory first";
}

function optionValue(method, entry) {
  const stored = (state.options[method] || {})[entry.name];
  return stored === undefined ? entry.default : stored;
}

function setOption(method, name, value) {
  (state.options[method] = state.options[method] || {})[name] = value;
  save();
}

// the dimensions above which a method takes long: a hint, not a limit
const COSTLY = {
  max_dimension: { default: 8, invariants: 14, green_basis_4D: 6, on_shell_basis: 8, counterterm_basis: 6 },
  eft_dimension: { default: 8 },
  uv_dimension: { default: 5 },
};

function optionInput(method, entry) {
  const value = optionValue(method, entry);
  const id = `option-${method}-${entry.name}`;
  let control;
  if (entry.type === "bool") {
    control = h("input", { id, type: "checkbox", checked: value,
      onchange: (event) => setOption(method, entry.name, event.target.checked) });
    return h("label", { class: "option check", title: entry.help }, control, " ", entry.label);
  }
  if (entry.type === "choice") {
    control = h("select", { id, onchange: (event) => {
        const choice = entry.choices.find((item) => String(item[0]) === event.target.value);
        setOption(method, entry.name, choice[0]);
      } },
      entry.choices.map(([choice, label]) => h("option", { value: String(choice), selected: choice === value }, label)));
  } else if (entry.type === "int") {
    const cost = COSTLY[entry.name] ? h("p", { class: "hint cost", "aria-live": "polite" }) : null;
    const drawCost = (dimension) => {
      if (!cost) return;
      const limit = COSTLY[entry.name][method] || COSTLY[entry.name].default;
      cost.textContent = dimension > limit
        ? `Above ${limit}, the time and memory grow fast: minutes to hours for a large theory. `
          + "Counts in 4D gives the numbers of operators quickly." : "";
    };
    control = h("input", { id, type: "number", step: 1, min: entry.min, max: entry.max, value,
      oninput: (event) => {
        const dimension = event.target.value === "" ? entry.default : Number(event.target.value);
        setOption(method, entry.name, dimension);
        drawCost(dimension);
      } });
    drawCost(value);
    // the hint goes under the option (`label.cost`: see renderMethods)
    return Object.assign(h("label", { class: "option", title: entry.help, for: id }, h("span", {}, entry.label), control),
                         { cost });
  } else {
    control = h("input", { id, type: "text", value, spellcheck: "false",
      oninput: (event) => setOption(method, entry.name, event.target.value) });
  }
  return h("label", { class: "option", title: entry.help, for: id }, h("span", {}, entry.label), control);
}

function renderMethods() {
  const box = $("methods");
  const ok = state.check && state.check.ok;
  const heavy = state.spec.fields.filter((field) => field.heavy).map((field) => field.name);
  const open = new Set([...box.querySelectorAll("details[open]")].map((element) => element.dataset.method));
  box.replaceChildren(...state.meta.methods.map((method) => {
    const [first, ...rest] = method.options;
    const firstInput = optionInput(method.id, first);
    const matching = (ok && state.check.model.matching) || [];
    const blocked = !ok ? "Fix the theory first"
      : method.id === "matching_problem" && !heavy.length ? "Mark a heavy field (with a mass) first"
      : method.id === "matching_problem" && matching.length ? matching[0].message : null;
    return h("div", { class: "method", dataset: { method: method.id } },
      h("div", { class: "method-head" },
        h("div", {}, h("h3", {}, method.title), h("p", { class: "muted small" }, method.summary),
          method.id === "matching_problem" ? h("p", { class: "small" },
            heavy.length ? `Heavy: ${heavy.join(", ")}` : "No heavy fields") : "",
          method.id === "matching_problem" && heavy.length && matching.length
            ? h("p", { class: "small error" }, matching.map((note) => note.message).join("; ")) : ""),
        h("div", { class: "method-run" },
          firstInput,
          h("button", { class: "primary", disabled: !!blocked, title: blocked || `Run ${method.title}`,
            onclick: () => runMethod(method.id) }, "Run"))),
      firstInput.cost,
      rest.length ? h("details", { dataset: { method: method.id }, open: open.has(method.id) },
        h("summary", { class: "small" }, "Options"),
        h("div", { class: "options" }, rest.map((entry) => {
            const input = optionInput(method.id, entry);
            return [input, input.cost];
          }),
          h("button", { class: "ghost small", onclick: () => { delete state.options[method.id]; save(); renderMethods(); } },
            "Defaults"))) : "");
  }));
}

function runMethod(method) {
  const options = {};
  const entries = state.meta.methods.find((item) => item.id === method).options;
  for (const entry of entries) options[entry.name] = optionValue(method, entry);
  state.jobs.push({ id: state.nextJob++, method, status: "queued",
                    title: state.meta.methods.find((item) => item.id === method).title,
                    args: { spec: JSON.parse(JSON.stringify(state.spec)), method, options } });
  renderJobs();
  pump();
}

// ---------------------------------------------------------------- jobs

// The jobs run one at a time: Python runs one call at a time.
async function pump() {
  if (state.jobs.some((job) => job.status === "running")) return;
  const job = state.jobs.find((job) => job.status === "queued");
  if (!job) return;
  job.status = "running";
  renderJobs();
  const needs = state.meta.methods.find((item) => item.id === job.method).needs;
  try {
    const result = await call("run", job.args, { needs, progress: (stage, done, total) => {
      Object.assign(job, { stage, done, total });
      renderJobs();
    } });
    job.status = "done";
    addResult(result);
    state.selected = result.id;
    showView("results");
    setTimeout(() => dismiss(job), 1500);
  } catch (error) {
    if (job.status !== "cancelled") {
      job.status = "error";
      job.error = error.message;
      toast(`${job.title}: ${error.message}`, "error");
    }
  }
  renderJobs();
  pump();
}

function dismiss(job) {
  state.jobs = state.jobs.filter((other) => other !== job);
  renderJobs();
}

function cancel(job) {
  if (job.status === "queued") {
    job.status = "cancelled";
    renderJobs();
    return;
  }
  // Python cannot be interrupted: it is restarted. The results of the page
  // stay (their views, operators and parameters are kept here), and Python
  // computes one again when it is needed (`resultCall`).
  job.status = "cancelled";
  for (const other of state.jobs) {
    if (other.restore && other.status === "running") other.status = "cancelled";
  }
  for (const summary of state.results) python.missing.add(summary.id);
  restartPython();
  if (state.results.length) {
    toast(`Python was restarted: the results stay, and are computed again when an export, an edit or unopened operators need them`);
  }
  renderJobs();
  requestCheck(true);
}

function renderJobs() {
  const box = $("jobs");
  const chips = [];
  if (python.failed) {
    chips.push(h("div", { class: "job error", title: python.failed },
      h("span", { class: "job-title" }, "Python failed to start"),
      h("span", { class: "job-stage" }, python.failed)));
  } else if (!python.ready) {
    chips.push(h("div", { class: "job running", title: "The first visit downloads about 11 MB" },
      h("span", { class: "job-title" }, python.status + "…"),
      h("span", { class: "bar indeterminate" }, h("span", {}))));
  }
  for (const job of state.jobs) {
    const active = ["queued", "running"].includes(job.status);
    const fraction = job.total ? Math.min(1, (job.done || 0) / job.total) : null;
    const label = job.status === "running"
      ? `${job.stage || "running"}${job.total ? ` ${job.done}/${job.total}` : ""}` : job.status;
    chips.push(h("div", { class: "job " + job.status, title: job.error || "" },
      h("span", { class: "job-title" }, job.title),
      h("span", { class: "job-stage" }, label),
      active ? h("span", { class: "bar" + (fraction === null ? " indeterminate" : "") },
        h("span", { style: fraction === null ? "" : `width:${(fraction * 100).toFixed(0)}%` })) : "",
      active ? h("button", { class: "ghost small", onclick: () => cancel(job) }, "Cancel")
        : h("button", { class: "ghost small", "aria-label": "Dismiss", onclick: () => dismiss(job) }, "×")));
  }
  box.replaceChildren(...chips);
}

// ---------------------------------------------------------------- results

function addResult(result) {
  const summary = Object.assign({}, result);
  delete summary.view;
  state.results.push(summary);
  state.details[result.id] = result;
  updateBadge();
}

// drop what the page keeps of a result
function forget(id) {
  delete state.details[id];
  delete state.renames[id];
  for (const cache of [state.operators, state.theoryParameters]) {
    for (const key of Object.keys(cache)) if (key.startsWith(id + "/")) delete cache[key];
  }
}

function updateBadge() {
  const badge = $("results-badge");
  badge.hidden = !state.results.length;
  badge.textContent = state.results.length;
}

function optionsText(summary) {
  const method = state.meta.methods.find((item) => item.id === summary.method);
  const parts = [];
  for (const entry of method.options) {
    const value = summary.options[entry.name];
    if (value === entry.default || entry.name === "max_dimension" || entry.name === "eft_dimension") continue;
    if (entry.name === "uv_name" && value === "") continue;
    const shown = entry.type === "choice"
      ? (entry.choices.find((choice) => choice[0] === value) || [value, value])[1]
      : entry.type === "bool" ? (value ? "yes" : "no") : value;
    parts.push(`${entry.label}: ${shown}`);
  }
  return parts.join(" · ");
}

function renderResultList() {
  const box = $("result-list");
  const head = h("div", { class: "card-head" }, h("h2", {}, "Results"));
  if (!state.results.length) {
    box.replaceChildren(head, h("p", { class: "muted" }, "No results yet."));
    return;
  }
  box.replaceChildren(head,
    ...[...state.results].reverse().map((summary) => h("div", {
        class: "result-item" + (summary.id === state.selected ? " selected" : ""), role: "button", tabindex: 0,
        onclick: () => { state.selected = summary.id; renderResults(); },
        onkeydown: (event) => { if (event.key === "Enter") { state.selected = summary.id; renderResults(); } } },
      h("div", { class: "result-item-head" },
        h("strong", {}, summary.title),
        h("button", { class: "ghost small", title: "Delete the result", "aria-label": "Delete",
          onclick: async (event) => {
            event.stopPropagation();
            if (python.missing.has(summary.id)) {
              python.missing.delete(summary.id);
            } else {
              try {
                await call("delete", { result_id: summary.id });
              } catch (error) { /* gone already */ }
            }
            forget(summary.id);
            state.results = state.results.filter((other) => other.id !== summary.id);
            if (state.selected === summary.id) state.selected = null;
            updateBadge();
            renderResults();
          } }, "×")),
      h("div", { class: "small" }, `${summary.name || "unnamed"} · d ≤ ${summary.dimension}${summary.parent ? " · edited" : ""}`),
      h("div", { class: "small muted" }, summary.kind === "matching"
        ? `EFT: ${plural(summary.count, "operator")}` : plural(summary.count, "operator"),
        ` · ${summary.seconds} s`))));
}

function renderResults() {
  renderResultList();
  const main = $("result-main");
  if (!state.results.length) {
    main.replaceChildren(h("div", { class: "card empty-state" },
      h("h2", {}, "No results yet"),
      h("p", {}, "Define a theory and run one of its methods."),
      h("button", { class: "primary", onclick: () => showView("define") }, "Define a theory")));
    return;
  }
  if (!state.results.some((summary) => summary.id === state.selected)) {
    state.selected = state.results[state.results.length - 1].id;
    renderResultList();
  }
  if (state.shown !== state.selected) {
    state.shown = state.selected;
    state.ui.dimensions = null;
  }
  renderResult(state.details[state.selected]);
}

function statTile(label, value, note) {
  return h("div", { class: "tile" }, h("div", { class: "tile-value" }, value),
    h("div", { class: "tile-label" }, label), note ? h("div", { class: "tile-note" }, note) : "");
}

function secondsTile(result) {
  return statTile("seconds", result.seconds.toFixed(2),
    result.parent ? "of the edit, with its view" : "to compute it and its view");
}

function renderResult(result) {
  const main = $("result-main");
  const view = result.view;
  let parts;
  if (view.kind === "matching") {
    parts = matchingParts(result);
  } else {
    parts = [overviewCard(result, statsBlock(view, result)), exportCard(result)];
    if (view.plain_text !== undefined) {
      parts.push(h("div", { class: "card role-output" }, h("div", { class: "card-head" }, h("h2", {}, "Operators")),
        view.note ? h("p", { class: "muted small" }, view.note) : "",
        h("pre", { class: "code" }, view.plain_text)));
    } else {
      parts.push(classesCard(view.classes, result));
    }
  }
  main.replaceChildren(...parts);
}

// the result: its method, theory and options, `stats`, and its Python
function overviewCard(result, stats) {
  const fields = result.spec.fields.map((field) => field.name + (field.heavy ? " (heavy)" : "")).join(", ");
  const algebra = [result.spec.algebra || "", ...Array(result.spec.n_u1).fill("U(1)")].filter(Boolean).join(" × ") || "no gauge group";
  return h("div", { class: "card role-output result-head" },
    h("div", { class: "card-head" },
      h("h2", {}, "Overview"),
      h("div", { class: "actions" },
        h("button", { class: "ghost", title: "Load this theory into the Define view",
          onclick: () => { setSpec(result.spec); state.options[result.method] = Object.assign({}, result.options); save(); showView("define"); } },
          "Load theory"))),
    h("h3", {}, `${result.title} · ${result.name || "unnamed"} · d ≤ ${result.dimension}`),
    h("p", { class: "muted small" }, `${algebra}; ${fields}`),
    optionsText(result) ? h("p", { class: "small" }, optionsText(result)) : "",
    h("div", { class: "stats" }, stats),
    h("details", { class: "python" }, h("summary", { class: "small" }, "Python"),
      h("div", { class: "code-wrap" },
        h("button", { class: "ghost copy", onclick: () => copy(result.code) }, "Copy"),
        h("pre", { class: "code" }, result.code))));
}

// the counts of a view: tiles, and a table by dimension
function statsBlock(view, result, seconds = true) {
  const tiles = [
    statTile("operators", number(view.count),
      view.kind === "basis4d" ? `of ${number(view.green_count)} in the Green's basis` : null),
    statTile("flavor components", number(view.components), "real parameters"),
  ];
  if (view.classes) tiles.push(statTile("classes", number(view.classes.length)));
  if (seconds) tiles.push(secondsTile(result));
  const dimensions = view.by_dimension || [];
  return h("div", {},
    h("div", { class: "tiles" }, tiles),
    dimensions.length > 1 || (dimensions.length && view.kind !== "matching") ? h("table", { class: "by-dimension" },
      h("thead", {}, h("tr", {}, h("th", {}, "dimension"), dimensions.map((entry) => h("th", {}, entry.dimension)))),
      h("tbody", {},
        h("tr", {}, h("th", {}, "operators"), dimensions.map((entry) => h("td", {}, number(entry.count)))),
        h("tr", {}, h("th", {}, "flavor components"), dimensions.map((entry) => h("td", {}, number(entry.components)))),
        h("tr", {}, h("th", {}, "classes"), dimensions.map((entry) => h("td", {}, number(entry.classes))))))
      : "");
}

// ------------------------------------------------ classes and operators

function matches(cls, query) {
  if (!query) return true;
  const haystack = (cls.header + " " + cls.names.join(" ")).toLowerCase();
  return query.toLowerCase().split(/\s+/).filter(Boolean).every((word) => haystack.includes(word));
}

// `view`: the view of the classes (on a matching problem, that of one side);
// `result`: the result on show, which the toolbar renders again; `before`:
// what goes before the toolbar.
function classesCard(classes, result, side = "", view = result.view, before = []) {
  const card = h("div", { class: "card role-output classes-card" },
    h("div", { class: "card-head" }, h("h2", {}, view.kind === "invariants" ? "Invariants" : "Operators")), before);
  const fourD = view.kind === "basis4d";
  const hasOperators = view.kind !== "invariants";
  const dimensions = [...new Set(classes.map((cls) => cls.dimension))].sort((a, b) => fraction(a) - fraction(b));
  if (!state.ui.dimensions) state.ui.dimensions = new Set(dimensions);
  const list = h("div", { class: "classes" });

  const draw = () => {
    const shown = classes.filter((cls) => state.ui.dimensions.has(cls.dimension) && matches(cls, state.ui.query)
      && (!state.ui.basisOnly || !fourD || cls.count > 0));
    const groups = [];
    for (const dimension of dimensions) {
      const members = shown.filter((cls) => cls.dimension === dimension);
      if (!members.length) continue;
      const count = members.reduce((sum, cls) => sum + cls.count, 0);
      const components = members.reduce((sum, cls) => sum + cls.components, 0);
      groups.push(h("h3", { class: "dimension-head" }, `Dimension ${dimension}`,
        h("span", { class: "muted small" }, ` ${plural(count, "operator")}, ${plural(components, "flavor component")}`)));
      if (!hasOperators) {
        groups.push(h("table", { class: "counts" },
          h("thead", {}, h("tr", {}, h("th", {}, "class"), h("th", { class: "num" }, "operators"),
            h("th", { class: "num" }, "flavor components"))),
          h("tbody", {}, members.map((cls) => h("tr", {},
            h("td", {}, state.ui.render === "latex" ? math(cls.latex, cls.header) : cls.header),
            h("td", { class: "num" }, number(cls.count)), h("td", { class: "num" }, number(cls.components)))))));
        continue;
      }
      for (const cls of members) groups.push(classBlock(cls, view, result.id, side));
    }
    list.replaceChildren(...(groups.length ? groups : [h("p", { class: "muted" }, "No classes match.")]));
  };

  const search = h("input", { type: "search", placeholder: "Filter classes: H D^2, W…", value: state.ui.query,
    "aria-label": "Filter classes", oninput: debounce((event) => { state.ui.query = event.target.value; draw(); }, 150) });
  const chips = dimensions.length > 1 ? h("div", { class: "chips" }, dimensions.map((dimension) => h("button", {
      class: "chip" + (state.ui.dimensions.has(dimension) ? " on" : ""), "aria-pressed": state.ui.dimensions.has(dimension) ? "true" : "false",
      onclick: (event) => {
        const set = state.ui.dimensions;
        set.has(dimension) ? set.delete(dimension) : set.add(dimension);
        event.target.classList.toggle("on", set.has(dimension));
        event.target.setAttribute("aria-pressed", set.has(dimension) ? "true" : "false");
        draw();
      } }, `d = ${dimension}`))) : "";
  const render = h("div", { class: "segmented", role: "group", "aria-label": "Show operators as" },
    ["latex", "text"].map((mode) => h("button", { class: state.ui.render === mode ? "on" : "", "aria-pressed": state.ui.render === mode ? "true" : "false",
      onclick: () => { state.ui.render = mode; save(); renderResult(result); } }, mode === "latex" ? "Typeset" : "Text")));
  const basisOnly = fourD ? h("label", { class: "check small", title: "Hide the operators outside the basis" },
    h("input", { type: "checkbox", checked: state.ui.basisOnly,
      onchange: (event) => { state.ui.basisOnly = event.target.checked; draw(); } }),
    view.on_shell ? " Only the on-shell basis" : " Only the 4D basis") : "";
  const toggles = hasOperators ? [
    h("button", { class: "ghost small", onclick: () => list.querySelectorAll("details.cls").forEach((element) => { element.open = true; }) }, "Expand all"),
    h("button", { class: "ghost small", onclick: () => list.querySelectorAll("details.cls").forEach((element) => { element.open = false; }) }, "Collapse all"),
  ] : [];
  card.append(h("div", { class: "toolbar" }, search, chips, basisOnly, h("span", { class: "spacer" }), toggles, render), list);
  draw();
  return card;
}

function classBlock(cls, view, resultId, side) {
  const fourD = view.kind === "basis4d";
  const details = h("details", { class: "cls" + (fourD && cls.count === 0 ? " none" : "") });
  const summary = h("summary", {},
    h("span", { class: "cls-name" }, state.ui.render === "latex" ? math(cls.latex, cls.header) : cls.header),
    h("span", { class: "cls-count" }, plural(cls.count, "operator"),
      h("span", { class: "muted" }, ` · ${plural(cls.components, "component")}`)));
  details.append(summary);
  let filled = false;
  const fill = async () => {
    if (filled) return;
    filled = true;
    const key = `${resultId}/${side}/${cls.index}`;
    if (!state.operators[key]) {
      const waiting = h("p", { class: "muted small" }, waitingText("Writing the operators"));
      details.append(waiting);
      try {
        state.operators[key] = await resultCall("operators", { result_id: resultId, side, index: cls.index });
      } catch (error) {
        filled = false;
        if (error.message === "cancelled") {  // Python was restarted: again
          waiting.remove();
          if (details.open && details.isConnected) fill();
          return;
        }
        waiting.replaceWith(h("p", { class: "error small" }, error.message));
        return;
      }
      waiting.remove();
    }
    details.append(operatorTable(state.operators[key], view));
  };
  details.addEventListener("toggle", () => { if (details.open) fill(); });
  return details;
}

const STATUS = {
  kept: ["in basis", "The operator is in the basis."],
  partial: ["partly", "In the basis in some of its flavor symmetries only."],
  removed: ["related", "Not in the basis: a combination of the operators before it (0: evanescent)."],
};

function operatorTable(operators, view) {
  const fourD = view.kind === "basis4d";
  const hasCoefficient = operators.some((op) => op.coefficient);
  const rows = operators
    .filter((op) => !(fourD && state.ui.basisOnly && op.status === "removed"))
    .map((op) => {
      const expression = state.ui.render === "latex"
        ? math(op.latex + (op.hc ? " + \\mathrm{h.c.}" : ""), op.text + (op.hc ? " + h.c." : ""))
        : h("span", { class: "math-text" }, op.text + (op.hc ? " + h.c." : ""));
      return h("tr", { class: op.status ? "status-" + op.status : "" },
        h("td", { class: "op-name" }, op.name),
        h("td", { class: "op-expr" }, h("div", { class: "scroll" }, expression),
          op.conjugate_of_kept ? h("div", { class: "small muted" }, "the h.c. of a kept operator") : "",
          op.relations.length ? h("ul", { class: "relations" }, op.relations.map((text) => h("li", {}, text))) : ""),
        h("td", { class: "op-sym small" }, op.symmetry || ""),
        h("td", { class: "num small", title: "Flavor components" }, number(op.components)),
        fourD ? h("td", {}, op.status ? h("span", { class: "status " + op.status, title: STATUS[op.status][1] },
          STATUS[op.status][0]) : "") : "",
        hasCoefficient ? h("td", { class: "op-coefficient small" }, (op.coefficient || []).join(", ")) : "");
    });
  return h("div", { class: "table-wrap" }, h("table", { class: "operators" },
    h("thead", {}, h("tr", {}, h("th", {}, "coefficient"), h("th", {}, "operator"), h("th", {}, "flavor symmetry"),
      h("th", { class: "num" }, "comp."), fourD ? h("th", {}, "4D") : "", hasCoefficient ? h("th", {}, "in the Lagrangian") : "")),
    h("tbody", {}, rows)));
}

// ------------------------------------------------ export

// A filterable list of `parameters` ([{name, real, wilson}]) to rename: `names`
// ({parameter: new name}) is filled in as they are typed. `locked(parameter)`
// gives the reason a parameter cannot be renamed here, or null.
function renameList(parameters, names, { hint = "", locked = () => null, onchange = () => {}, actions = [] } = {}) {
  const rows = parameters.map((parameter) => {
    const reason = locked(parameter);
    const notes = [parameter.real ? "" : "complex", parameter.wilson ? "Wilson coefficient" : "", reason || ""]
      .filter(Boolean).join(", ");
    const row = h("tr", {},
      h("td", { class: "op-name" }, parameter.name, notes ? h("span", { class: "muted small" }, ` (${notes})`) : ""),
      h("td", {}, h("input", { type: "text", spellcheck: "false", value: names[parameter.name] || "", placeholder: parameter.name,
        disabled: !!reason, "aria-label": `Rename ${parameter.name}`,
        oninput: (event) => {
          const value = event.target.value.trim();
          if (value && value !== parameter.name) names[parameter.name] = value; else delete names[parameter.name];
          onchange();
        } })));
    row.dataset.name = parameter.name.toLowerCase();
    return row;
  });
  const filter = h("input", { type: "search", placeholder: "Filter parameters", spellcheck: "false", "aria-label": "Filter parameters",
    oninput: (event) => {
      const query = event.target.value.trim().toLowerCase();
      for (const row of rows) row.hidden = !!query && !row.dataset.name.includes(query);
    } });
  return h("div", { class: "rename-list" },
    h("div", { class: "toolbar" }, filter, hint ? h("span", { class: "hint" }, hint) : "", h("span", { class: "spacer" }), actions),
    h("div", { class: "rename-scroll" }, h("table", { class: "edit-table" },
      h("thead", {}, h("tr", {}, h("th", {}, "parameter"), h("th", {}, "rename to"))),
      h("tbody", {}, rows))));
}

function exportCard(result) {
  const view = result.view;
  const formats = state.meta.formats.filter((format) => !(view.kind === "invariants" && format.id === "feynrules"));
  if (!formats.some((format) => format.id === state.ui.format)) state.ui.format = "text";
  const card = h("div", { class: "card role-action export" }, h("div", { class: "card-head" }, h("h2", {}, "Export")));
  const preview = h("div", { class: "preview" });
  const optionsBox = h("div", { class: "export-options" });
  const exportOptions = state.ui.exportOptions;
  const isBasis = view.kind === "basis" || view.kind === "basis4d";

  // renames of the parameters of the Lagrangian of a basis, in its FeynRules model
  const renameBox = h("div", { class: "renames", hidden: true });
  let renameOpen = false;
  const theoryOf = () => (exportOptions.theory === "canonical" ? "canonical" : "free");
  const renamesOf = (theory) => {
    const all = state.renames[result.id] || (state.renames[result.id] = {});
    return all[theory] || (all[theory] = {});
  };
  const renameCount = h("span", { class: "rename-count" });
  const drawCount = () => {
    const count = Object.keys(renamesOf(theoryOf())).length;
    renameCount.textContent = count ? ` (${count})` : "";
  };
  const drawRenames = async () => {
    if (!(isBasis && state.ui.format === "feynrules" && renameOpen)) {
      renameBox.hidden = true;
      return;
    }
    renameBox.hidden = false;
    const theory = theoryOf();
    const names = renamesOf(theory);
    const key = `${result.id}/${theory}`;
    if (!state.theoryParameters[key]) {
      renameBox.replaceChildren(h("p", { class: "muted small" }, waitingText("Loading the parameters")));
      try {
        state.theoryParameters[key] = await resultCall("parameters", { result_id: result.id, theory });
      } catch (error) {
        renameBox.replaceChildren(h("p", { class: "error" }, error.message));
        return;
      }
      if (theoryOf() !== theory || !renameOpen) return;  // changed while loading
    }
    const parameters = state.theoryParameters[key];
    renameBox.replaceChildren(renameList(parameters, names, {
      hint: `${parameters.length} parameters of the ${theory} Lagrangian. Leave a name empty to keep it.`,
      onchange: drawCount,
      actions: [h("button", { class: "ghost small", onclick: () => {
        for (const name of Object.keys(names)) delete names[name];
        drawCount();
        drawRenames();
      } }, "Clear the renames")],
    }));
  };

  const drawOptions = () => {
    const format = state.ui.format;
    const controls = [];
    if (format === "latex" && view.kind !== "invariants") {
      controls.push(h("label", { class: "check small" }, h("input", { type: "checkbox", checked: exportOptions.standalone,
        onchange: (event) => { exportOptions.standalone = event.target.checked; } }), " A document to compile (not a fragment)"));
    }
    if (format === "feynrules") {
      if (view.kind === "matching") {
        controls.push(h("label", { class: "small" }, "Model ",
          h("select", { onchange: (event) => { exportOptions.side = event.target.value; } },
            h("option", { value: "uv", selected: exportOptions.side !== "eft" }, `the UV theory (${view.sides.uv.name})`),
            h("option", { value: "eft", selected: exportOptions.side === "eft" }, `the EFT (${view.sides.eft.name})`))));
      } else {
        controls.push(h("label", { class: "small" }, "Lagrangian ",
          h("select", { onchange: (event) => { exportOptions.theory = event.target.value; drawCount(); drawRenames(); } },
            h("option", { value: "free", selected: exportOptions.theory !== "canonical" }, "free: a coefficient α for every operator (an EFT)"),
            h("option", { value: "canonical", selected: exportOptions.theory === "canonical" }, "canonical: kinetic terms, masses and couplings λ (a UV theory)"))));
      }
      controls.push(h("label", { class: "small" }, "Model name ",
        h("input", { type: "text", value: exportOptions.model || "", placeholder: "default", spellcheck: "false",
          oninput: (event) => { exportOptions.model = event.target.value; } })));
      if (isBasis) {
        drawCount();
        controls.push(h("button", { class: "ghost small", "aria-expanded": renameOpen ? "true" : "false",
          onclick: (event) => {
            renameOpen = !renameOpen;
            event.currentTarget.setAttribute("aria-expanded", renameOpen ? "true" : "false");
            event.currentTarget.firstChild.textContent = renameOpen ? "Hide the renames" : "Rename parameters";
            drawRenames();
          } }, renameOpen ? "Hide the renames" : "Rename parameters", renameCount));
      }
    }
    optionsBox.replaceChildren(...controls);
    drawRenames();
  };

  const request = (archive) => resultCall(archive ? "archive" : "export", {
    result_id: result.id, format: state.ui.format,
    options: { standalone: !!exportOptions.standalone, theory: exportOptions.theory || "free",
               side: exportOptions.side || "uv", model: (exportOptions.model || "").trim(),
               names: isBasis ? renamesOf(theoryOf()) : {} },
  });

  const showPreview = async () => {
    preview.replaceChildren(h("p", { class: "muted small" }, waitingText("Preparing the export")));
    try {
      const files = await request(false);
      let current = 0;
      const tabs = h("div", { class: "file-tabs" });
      const body = h("div", {});
      const drawFile = () => {
        const file = files[current];
        const limit = 200000;
        tabs.replaceChildren(...files.map((entry, index) => h("button", {
          class: "chip" + (index === current ? " on" : ""), onclick: () => { current = index; drawFile(); } }, entry.name)));
        body.replaceChildren(
          h("div", { class: "file-actions" },
            h("span", { class: "muted small" }, `${number(file.content.length)} characters`),
            h("button", { class: "ghost small", onclick: () => copy(file.content) }, "Copy"),
            h("button", { class: "ghost small", onclick: () => download(file.name, file.content) }, "Download")),
          h("pre", { class: "code preview-code" }, file.content.length > limit
            ? file.content.slice(0, limit) + `\n… (${number(file.content.length - limit)} more characters: download the file)` : file.content));
      };
      drawFile();
      preview.replaceChildren(tabs, body);
    } catch (error) {
      preview.replaceChildren(h("p", { class: "error" }, error.message === "cancelled"
        ? "Python was restarted: preview again." : error.message));
    }
  };

  const downloadExport = async () => {
    if (state.jobs.some((job) => job.status === "running")) toast(waitingText("Downloading"));
    try {
      const files = await request(false);
      if (files.length === 1) return download(files[0].name, files[0].content);
      const bytes = Uint8Array.from(atob(await request(true)), (character) => character.charCodeAt(0));
      download(`${result.base}_${state.ui.format}.zip`, new Blob([bytes], { type: "application/zip" }));
    } catch (error) {
      toast(error.message, "error");
    }
  };

  const segmented = h("div", { class: "segmented", role: "group", "aria-label": "Format" },
    formats.map((format) => h("button", { class: state.ui.format === format.id ? "on" : "",
      "aria-pressed": state.ui.format === format.id ? "true" : "false",
      onclick: (event) => {
        state.ui.format = format.id;
        segmented.querySelectorAll("button").forEach((button) => {
          const on = button === event.target;
          button.classList.toggle("on", on);
          button.setAttribute("aria-pressed", on ? "true" : "false");
        });
        drawOptions();
        if (preview.childNodes.length) showPreview();
      } }, format.title)));
  card.append(h("div", { class: "export-row" }, segmented, optionsBox,
    h("span", { class: "spacer" }),
    h("button", { class: "ghost", onclick: showPreview }, "Preview"),
    h("button", { class: "primary", onclick: downloadExport }, "Download")), renameBox, preview);
  drawOptions();
  return card;
}

// ------------------------------------------------ matching problems

function matchingParts(result) {
  const view = result.view;
  const side = state.ui.side in view.sides ? state.ui.side : "eft";
  const data = view.sides[side];
  const pick = (key, keyboard) => {
    state.ui.side = key;
    state.ui.dimensions = null;
    renderResult(result);
    if (keyboard) document.getElementById(`side-tab-${key}`).focus();
  };
  const sides = h("div", { class: "side-tabs", role: "tablist", "aria-label": "Model",
      onkeydown: (event) => {
        if (event.key === "ArrowLeft" || event.key === "ArrowRight") pick(side === "eft" ? "uv" : "eft", true);
      } },
    ["eft", "uv"].map((key) => {
      const label = key === "eft" ? "EFT" : "UV";
      const name = view.sides[key].name;
      return h("button", { id: `side-tab-${key}`, role: "tab", "aria-selected": key === side ? "true" : "false",
          "aria-controls": "side-panel", tabindex: key === side ? "0" : "-1", onclick: () => pick(key) },
        h("span", { class: "side-tab-label" }, label), name && name !== label ? h("span", { class: "side-tab-name" }, name) : "");
    }));
  const overview = overviewCard(result, [
    h("div", { class: "tiles" },
      statTile("heavy fields", view.heavy.join(", ")),
      statTile(`${view.sides.uv.name} parameters`, number(view.sides.uv.parameters.length), `UV, d ≤ ${view.sides.uv.max_dimension}`),
      statTile(`${view.sides.eft.name} operators`, number(view.sides.eft.count), `EFT, d ≤ ${view.sides.eft.max_dimension}`),
      statTile(`${view.sides.eft.name} parameters`, number(view.sides.eft.parameters.length)),
      secondsTile(result)),
    view.edits ? h("p", { class: "small" }, "Edits: ", editsText(view.edits)) : ""]);
  const sideView = { kind: "basis", count: data.count, components: data.components, by_dimension: data.by_dimension,
                     classes: data.classes };
  return [overview, exportCard(result), sides,
    h("div", { class: "side-panel", id: "side-panel", role: "tabpanel", "aria-labelledby": `side-tab-${side}` },
      parametersCard(data),
      side === "uv" ? editCard(result) : eftEditCard(result),
      classesCard(data.classes, result, side, sideView, h("div", { class: "stats" }, statsBlock(sideView, result, false))))];
}

function editsText(edits) {
  const parts = [];
  if (edits.baryon && Object.keys(edits.baryon).length) parts.push("baryon numbers " + Object.entries(edits.baryon).map(([field, value]) => `${field}: ${value}`).join(", "));
  if (edits.zero && edits.zero.length) parts.push("zero: " + edits.zero.join(", "));
  if (edits.names && Object.keys(edits.names).length) parts.push("renamed: " + Object.entries(edits.names).map(([from, to]) => `${from} → ${to}`).join(", "));
  if (edits.eft_names && Object.keys(edits.eft_names).length) parts.push("renamed in the EFT: " + Object.entries(edits.eft_names).map(([from, to]) => `${from} → ${to}`).join(", "));
  return parts.join("; ") || "none";
}

function parametersCard(data) {
  if (!data.parameters) return "";
  return h("details", { class: "card role-output" }, h("summary", {}, h("h3", {}, `Parameters (${data.parameters.length})`)),
    h("div", { class: "parameter-list" }, data.parameters.map((parameter) => h("span", {
      class: "parameter" + (parameter.wilson ? " wilson" : ""),
      title: `${parameter.real ? "real" : "complex"}, ${parameter.indices} flavor indices${parameter.wilson ? ", Wilson coefficient" : ""}`,
    }, parameter.name))));
}

// a new result: the matching problem `result` with `edits` (see the call `edit`)
async function applyEdits(result, edits) {
  try {
    if (state.jobs.some((job) => job.status === "running")) toast(waitingText("Editing"));
    const edited = await resultCall("edit", Object.assign({ result_id: result.id }, edits));
    addResult(edited);
    state.selected = edited.id;
    renderResults();
    toast("Edited: a new result");
  } catch (error) {
    toast(error.message, "error");
  }
}

function eftEditCard(result) {
  const parameters = result.view.sides.eft.parameters;
  const names = {};
  return h("details", { class: "card role-action" }, h("summary", {}, h("h3", {}, "Edit the EFT")),
    h("p", { class: "small muted" }, "Rename the parameters of the EFT. The masses of the light fields are those of the UV theory: "
      + "rename them in the UV tab. The edits make a new result."),
    renameList(parameters, names, {
      hint: `${parameters.length} parameters. Leave a name empty to keep it.`,
      locked: (parameter) => (parameter.mass ? "a light mass: rename it in the UV tab" : null),
    }),
    h("button", { class: "primary apply", onclick: () => {
      if (!Object.keys(names).length) return toast("Nothing to rename", "error");
      applyEdits(result, { eft_names: names });
    } }, "Apply edits"));
}

function editCard(result) {
  const view = result.view;
  const parameters = view.sides.uv.parameters;
  const zero = new Set();
  const names = {};
  const baryon = {};
  const fields = result.spec.fields.map((field) => field.name);
  const table = h("table", { class: "edit-table" },
    h("thead", {}, h("tr", {}, h("th", {}, "parameter"), h("th", {}, "rename to"), h("th", {}, "set to zero"))),
    h("tbody", {}, parameters.map((parameter) => h("tr", {},
      h("td", { class: "op-name" }, parameter.name, h("span", { class: "muted small" }, parameter.real ? "" : " (complex)")),
      h("td", {}, h("input", { type: "text", spellcheck: "false", placeholder: parameter.name, "aria-label": `Rename ${parameter.name}`,
        oninput: (event) => {
          const value = event.target.value.trim();
          if (value) names[parameter.name] = value; else delete names[parameter.name];
        } })),
      h("td", { class: "center" }, h("input", { type: "checkbox", "aria-label": `Set ${parameter.name} to zero`,
        onchange: (event) => { event.target.checked ? zero.add(parameter.name) : zero.delete(parameter.name); } }))))));
  const baryonRow = h("div", { class: "baryon" }, h("span", { class: "small" }, "Baryon numbers (drop the terms that violate it): "),
    fields.map((field) => h("label", { class: "small" }, field, " ",
      h("input", { type: "text", class: "charge", placeholder: "0", "aria-label": `Baryon number of ${field}`,
        oninput: (event) => {
          const value = event.target.value.trim();
          if (value) baryon[field] = value; else delete baryon[field];
        } }))));
  // the baryon numbers go as text: Python reads them as exact numbers
  const apply = () => {
    if (!Object.keys(names).length && !zero.size && !Object.keys(baryon).length) {
      return toast("Nothing to edit: rename a parameter, set one to zero or give baryon numbers", "error");
    }
    applyEdits(result, { names, zero: [...zero], baryon });
  };
  return h("details", { class: "card role-action" }, h("summary", {}, h("h3", {}, "Edit the UV theory")),
    h("p", { class: "small muted" }, "Rename parameters, set them to zero, or drop the terms that violate baryon number. The edits make a new result."),
    h("div", { class: "table-wrap" }, table), baryonRow,
    h("button", { class: "primary", onclick: apply }, "Apply edits"));
}

// ---------------------------------------------------------------- start

// The controls work from the start; those that need Python wait for it
// (`state.meta`), and say so if it could not start.
function setupControls() {
  const needsPython = () => {
    if (state.meta && state.spec) return true;
    toast(python.failed ? "Python could not start: see the Methods card" : "Python is still loading", "error");
    return false;
  };
  const preset = $("preset");
  preset.addEventListener("change", () => {
    const item = state.meta && state.meta.presets.find((entry) => entry.id === preset.value);
    if (item) setSpec(item.spec);
    preset.value = "";
  });
  $("new-theory").addEventListener("click", () => { if (needsPython()) setSpec(emptySpec()); });
  $("save-theory").addEventListener("click", () => {
    if (!state.spec) return toast("No theory to save yet", "error");
    const name = (state.spec.name || "theory").replace(/[^A-Za-z0-9_-]+/g, "_");
    download(name + ".json", JSON.stringify(state.spec, null, 1) + "\n", "application/json");
  });
  $("open-theory").addEventListener("click", () => { if (needsPython()) $("open-file").click(); });
  $("open-file").addEventListener("change", async (event) => {
    const file = event.target.files[0];
    event.target.value = "";
    if (!file) return;
    // Python checks the file and normalizes it; the theory on the page
    // changes only if it is right
    try {
      let spec;
      try {
        spec = JSON.parse(await file.text());
      } catch (error) {
        throw new Error("not JSON (" + error.message + ")");
      }
      setSpec(await call("load", { spec }));
    } catch (error) {
      toast("Cannot open " + file.name + ": " + error.message, "error");
    }
  });
  // the header edits the theory even before Python is there (it is saved,
  // and checked when Python is)
  $("theory-name").addEventListener("input", (event) => {
    if (!state.spec) return;
    state.spec.name = event.target.value;
    requestCheck();
  });
  $("algebra").addEventListener("input", (event) => {
    if (!state.spec) return;
    state.spec.algebra = event.target.value;
    requestCheck();
  });
  $("n-u1").addEventListener("input", (event) => {
    if (!state.spec) return;
    const value = Math.max(0, Math.min(8, Math.floor(Number(event.target.value) || 0)));
    // the box shows the number used: at once out of range, else when it is left
    const typed = Number(event.target.value);
    if (event.target.value !== "" && (typed < 0 || typed > 8)) event.target.value = value;
    state.spec.n_u1 = value;
    for (const field of state.spec.fields) {
      field.charges = (field.charges || []).slice(0, value);
      while (field.charges.length < value) field.charges.push("0");
    }
    renderFields();
    requestCheck();
  });
  $("n-u1").addEventListener("change", (event) => { if (state.spec) event.target.value = state.spec.n_u1; });
  $("add-field").addEventListener("click", () => {
    if (!needsPython()) return;
    state.spec.fields.push(newField());
    renderFields();
    requestCheck();
    const names = document.querySelectorAll("#fields-table input.name");
    if (names.length) names[names.length - 1].select();
  });
  for (const button of document.querySelectorAll(".tabs button")) {
    button.addEventListener("click", () => showView(button.dataset.view));
  }
  for (const button of document.querySelectorAll("button[data-copy]")) {
    button.addEventListener("click", () => copy($(button.dataset.copy).textContent));
  }
}

// Python, its metadata and the theory of the last visit: at the start, and
// again with Retry after a failure
async function connect() {
  startPython();
  if (python.failed) return;
  let meta;
  try {
    meta = await call("meta");
  } catch (error) {
    if (!python.failed) fail(error.message);
    return;
  }
  const first = !state.meta;
  state.meta = meta;
  $("version").textContent = state.meta.version;
  if (first) {
    for (const item of state.meta.presets) $("preset").append(h("option", { value: item.id }, item.title));
  }
  // the theory of the last visit (or of this page before a retry), if it is
  // still right
  if (state.spec) {
    try {
      state.spec = await call("load", { spec: state.spec });
    } catch (error) {
      toast("The theory of the last visit could not be restored: " + error.message, "error");
      state.spec = null;
    }
  }
  if (!state.spec) state.spec = JSON.parse(JSON.stringify(state.meta.presets[0].spec));
  renderSpecHeader();
  renderFields();
  renderMethods();
  await requestCheck(true);
  updateBadge();
}

async function start() {
  load();
  if (state.spec) renderSpecHeader();
  setupControls();
  showView(location.hash === "#results" ? "results" : "define");
  await connect();
}

// the theme: "auto" (the system's), "light" or "dark"; index.html applies
// the stored one before the first paint

const THEME = "basisgen.webapp.theme";
const darkSystem = matchMedia("(prefers-color-scheme: dark)");

function storedTheme() {
  try {
    const theme = localStorage.getItem(THEME);
    return theme === "light" || theme === "dark" ? theme : "auto";
  } catch (error) {
    return "auto";
  }
}

function applyTheme(choice) {
  const theme = choice === "auto" ? (darkSystem.matches ? "dark" : "light") : choice;
  document.documentElement.dataset.theme = theme;
  for (const button of document.querySelectorAll("#theme button")) {
    const on = button.dataset.theme === choice;
    button.classList.toggle("on", on);
    button.setAttribute("aria-pressed", String(on));
  }
}

function setupTheme() {
  applyTheme(storedTheme());
  for (const button of document.querySelectorAll("#theme button")) {
    button.addEventListener("click", () => {
      try {
        if (button.dataset.theme === "auto") localStorage.removeItem(THEME);
        else localStorage.setItem(THEME, button.dataset.theme);
      } catch (error) { /* not remembered */ }
      applyTheme(button.dataset.theme);
    });
  }
  darkSystem.addEventListener("change", () => applyTheme(storedTheme()));
}

document.addEventListener("DOMContentLoaded", setupTheme);
document.addEventListener("DOMContentLoaded", start);
