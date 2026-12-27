#!/usr/bin/env python3
"""
Builds the self-contained 11-view ONCOVEX-8 Scientific Research Dashboard
into docs/index.html and copies it byte-identically to docs/dashboard.html.
Embeds the real Python SciPy BDF snapshot from results/oncovex8_snapshot.json
so the dashboard works seamlessly on GitHub Pages and offline.
"""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SNAP_PATH = ROOT / "results" / "oncovex8_snapshot.json"
OUT_INDEX = ROOT / "docs" / "index.html"
OUT_DASH = ROOT / "docs" / "dashboard.html"


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en" data-theme="dark">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>ONCOVEX-8 · Multi-Omics Cancer Digital Twin &amp; Discovery Platform</title>
  <style>
    :root {
      --bg: #080d16;
      --bg-elev: #0e1624;
      --card: #121c2e;
      --card-2: #162238;
      --border: #24324c;
      --fg: #e5ecf7;
      --muted: #93a4be;
      --accent: #38bdf8;
      --accent-soft: rgba(56, 189, 248, 0.14);
      --ok: #10b981;
      --warn: #f59e0b;
      --bad: #ef4444;
      --info: #818cf8;
      --mono: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
      --sans: ui-sans-serif, system-ui, -apple-system, Segoe UI, Roboto, Helvetica, Arial, sans-serif;
    }
    [data-theme="light"] {
      --bg: #f4f6fa;
      --bg-elev: #ebeef5;
      --card: #ffffff;
      --card-2: #f8fafd;
      --border: #d4dce9;
      --fg: #0f172a;
      --muted: #475569;
      --accent: #0369a1;
      --accent-soft: rgba(3, 105, 161, 0.10);
      --ok: #047857;
      --warn: #b45309;
      --bad: #b91c1c;
      --info: #4338ca;
    }
    * { box-sizing: border-box; }
    body {
      margin: 0;
      font-family: var(--sans);
      background: var(--bg);
      color: var(--fg);
      font-size: 13.5px;
      line-height: 1.5;
      -webkit-font-smoothing: antialiased;
    }
    .app { max-width: 1380px; margin: 0 auto; padding: 14px 16px 48px; }
    .scope-bar {
      background: rgba(245, 158, 11, 0.11);
      border: 1px solid rgba(245, 158, 11, 0.35);
      color: var(--warn);
      border-radius: 8px;
      padding: 6px 12px;
      font-size: 11.5px;
      font-weight: 600;
      letter-spacing: 0.02em;
      display: flex;
      flex-wrap: wrap;
      justify-content: space-between;
      gap: 8px;
      margin-bottom: 12px;
    }
    header {
      background: var(--card);
      border: 1px solid var(--border);
      border-radius: 12px;
      padding: 16px 20px;
      margin-bottom: 12px;
      display: flex;
      flex-wrap: wrap;
      justify-content: space-between;
      align-items: flex-start;
      gap: 12px;
    }
    h1 { margin: 0; font-size: 1.38rem; letter-spacing: -0.02em; font-weight: 700; }
    .subtitle { margin: 4px 0 8px; color: var(--muted); font-size: 0.87rem; max-width: 780px; }
    .meta-row { display: flex; flex-wrap: wrap; gap: 6px; }
    .pill {
      display: inline-flex; align-items: center; gap: 4px;
      font-size: 11px; font-weight: 600; font-family: var(--mono);
      padding: 2px 8px; border-radius: 999px;
      border: 1px solid var(--border); background: var(--bg-elev); color: var(--fg);
      white-space: nowrap;
    }
    .pill.ok { border-color: rgba(16,185,129,.45); color: var(--ok); }
    .pill.warn { border-color: rgba(245,158,11,.45); color: var(--warn); }
    .pill.bad { border-color: rgba(239,68,68,.45); color: var(--bad); }
    .pill.accent { border-color: rgba(56,189,248,.45); color: var(--accent); }
    .pill.info { border-color: rgba(129,140,248,.45); color: var(--info); }
    .btn {
      cursor: pointer; border: 1px solid var(--border); background: var(--card-2);
      color: var(--fg); font-weight: 600; font-size: 12px; padding: 6px 12px;
      border-radius: 8px; font-family: var(--sans);
    }
    .btn:hover { border-color: var(--accent); }
    .btn.primary { background: var(--accent); color: #04101d; border-color: var(--accent); }
    nav.tabs {
      display: flex; gap: 5px; overflow-x: auto; padding-bottom: 6px; margin-bottom: 14px;
      border-bottom: 1px solid var(--border);
    }
    .tab {
      cursor: pointer; white-space: nowrap; padding: 7px 11px; border-radius: 7px 7px 0 0;
      border: 1px solid transparent; border-bottom: none;
      background: transparent; color: var(--muted); font-weight: 600; font-size: 12px;
      font-family: var(--sans);
    }
    .tab:hover { color: var(--fg); background: var(--bg-elev); }
    .tab.active {
      background: var(--card); color: var(--accent);
      border-color: var(--border); border-bottom-color: var(--card);
    }
    .panel { display: none; }
    .panel.active { display: block; }
    .grid { display: grid; gap: 12px; }
    .g2 { grid-template-columns: repeat(auto-fit, minmax(360px, 1fr)); }
    .g3 { grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); }
    .g4 { grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); }
    .card {
      background: var(--card); border: 1px solid var(--border);
      border-radius: 10px; padding: 14px 16px; min-width: 0;
    }
    .card h2 {
      margin: 0 0 8px; font-size: 13.5px; font-weight: 700;
      display: flex; justify-content: space-between; align-items: center; gap: 8px;
      border-bottom: 1px solid var(--border); padding-bottom: 6px;
    }
    .card h3 {
      margin: 12px 0 6px; font-size: 11px; text-transform: uppercase;
      letter-spacing: 0.06em; color: var(--muted);
    }
    .kpi {
      background: var(--bg-elev); border: 1px solid var(--border);
      border-radius: 8px; padding: 10px 12px;
    }
    .kpi-label { font-size: 11px; color: var(--muted); }
    .kpi-val { font-family: var(--mono); font-size: 1.25rem; font-weight: 700; margin-top: 2px; }
    .kpi-sub { font-size: 10.5px; color: var(--muted); font-family: var(--mono); margin-top: 2px; }
    .table-wrap { overflow-x: auto; }
    table { width: 100%; border-collapse: collapse; font-size: 12px; }
    th, td {
      padding: 6px 8px; border-bottom: 1px solid var(--border);
      text-align: left; vertical-align: top;
    }
    th {
      font-size: 11px; text-transform: uppercase; letter-spacing: 0.04em;
      color: var(--muted); font-weight: 600; background: var(--bg-elev);
      position: sticky; top: 0;
    }
    td.num, th.num { font-family: var(--mono); text-align: right; white-space: nowrap; }
    .mono { font-family: var(--mono); }
    .muted { color: var(--muted); }
    .ok-t { color: var(--ok); }
    .warn-t { color: var(--warn); }
    .bad-t { color: var(--bad); }
    .accent-t { color: var(--accent); }
    .chart-box {
      width: 100%; background: var(--bg-elev); border: 1px solid var(--border);
      border-radius: 8px; padding: 8px; overflow: hidden;
    }
    .chart-box svg { width: 100%; height: auto; display: block; }
    .ctrl-row { display: flex; flex-wrap: wrap; gap: 10px; align-items: flex-end; margin-bottom: 10px; }
    .field { display: flex; flex-direction: column; gap: 3px; font-size: 11.5px; color: var(--muted); }
    input[type="text"], input[type="number"], select, textarea {
      background: var(--bg-elev); color: var(--fg); border: 1px solid var(--border);
      border-radius: 6px; padding: 6px 9px; font-size: 12px; font-family: var(--sans);
    }
    textarea { width: 100%; font-family: var(--mono); resize: vertical; }
    .callout {
      border-left: 3px solid var(--accent); background: var(--accent-soft);
      padding: 8px 12px; border-radius: 0 6px 6px 0; font-size: 12px; margin: 8px 0;
    }
    .callout.warn { border-left-color: var(--warn); background: rgba(245,158,11,.10); }
    .callout.bad { border-left-color: var(--bad); background: rgba(239,68,68,.10); }
    .callout.ok { border-left-color: var(--ok); background: rgba(16,185,129,.10); }
    .bar-track {
      height: 8px; border-radius: 4px; background: var(--bg-elev);
      border: 1px solid var(--border); overflow: hidden; min-width: 80px;
    }
    .bar-fill { height: 100%; background: var(--accent); }
    .legend { display: flex; flex-wrap: wrap; gap: 10px; font-size: 11px; color: var(--muted); margin-top: 6px; }
    .legend span { display: inline-flex; align-items: center; gap: 4px; }
    .swatch { width: 10px; height: 3px; display: inline-block; border-radius: 2px; }
    footer {
      margin-top: 28px; padding-top: 12px; border-top: 1px solid var(--border);
      font-size: 11.5px; color: var(--muted); display: flex; flex-wrap: wrap; justify-content: space-between; gap: 8px;
    }
    a { color: var(--accent); text-decoration: none; }
    a:hover { text-decoration: underline; }
    .ai-log { display: flex; flex-direction: column; gap: 10px; max-height: 460px; overflow-y: auto; }
    .ai-msg { background: var(--bg-elev); border: 1px solid var(--border); border-radius: 8px; padding: 10px 12px; }
    .ai-msg ul { margin: 4px 0 6px 18px; padding: 0; }
    .svg-gallery { display: grid; grid-template-columns: repeat(auto-fit, minmax(300px, 1fr)); gap: 10px; }
    .svg-gallery img { width: 100%; border: 1px solid var(--border); border-radius: 8px; background: #fff; }
  </style>
</head>
<body>
<div class="app">
  <div class="scope-bar">
    <span>IN-SILICO COMPUTATIONAL ONCOLOGY RESEARCH PLATFORM &mdash; NOT A CLINICAL TREATMENT RECOMMENDATION SYSTEM</span>
    <span>ALL VIRTUAL PATIENTS &amp; DEFAULT OMICS ARE SYNTHETIC &middot; HYPOTHETICAL COMPOUNDS ARE NOT SYNTHESIZED OR APPROVED</span>
  </div>

  <header>
    <div>
      <h1>ONCOVEX-8 &middot; Adaptive Multi-Omics Cancer Digital Twin Lab</h1>
      <p class="subtitle">
        Evolution of ONCOVEX-7 (v2.0&ndash;v3.5) into a 56-state, 7-organ QSP-PBPK, multi-omics, tumour-evolution,
        uncertainty-quantification, scientific-falsification, and evidence-tracking research environment.
      </p>
      <div class="meta-row" id="header-badges"></div>
    </div>
    <div style="display:flex;gap:8px;align-items:center;">
      <button class="btn" id="theme-toggle" type="button">Light / Dark</button>
      <button class="btn primary" id="export-json-btn" type="button">Export Snapshot JSON</button>
    </div>
  </header>

  <nav class="tabs" role="tablist" id="main-tabs">
    <button class="tab active" data-tab="overview" type="button">1. Overview</button>
    <button class="tab" data-tab="patients" type="button">2. Virtual Patients</button>
    <button class="tab" data-tab="evolution" type="button">3. Tumour Evolution</button>
    <button class="tab" data-tab="omics" type="button">4. Multi-Omics</button>
    <button class="tab" data-tab="organs" type="button">5. Multi-Organ PBPK</button>
    <button class="tab" data-tab="drug" type="button">6. Drug &amp; QSP</button>
    <button class="tab" data-tab="uq" type="button">7. Uncertainty (UQ)</button>
    <button class="tab" data-tab="sfe" type="button">8. Falsification (SFE)</button>
    <button class="tab" data-tab="evidence" type="button">9. Evidence Registry</button>
    <button class="tab" data-tab="validation" type="button">10. Validation</button>
    <button class="tab" data-tab="assistant" type="button">11. AI Assistant</button>
    <button class="tab" data-tab="audit81" type="button">12. v8.1 Audit &amp; Spatial</button>
    <button class="tab" data-tab="v82" type="button">13. v8.2 Conserved &amp; SBML</button>
    <button class="tab" data-tab="v83" type="button">14. v8.3 12-Organ &amp; Zero-Leak</button>
    <button class="tab" data-tab="v84" type="button">15. v8.4 Cohort &amp; Profile Lik.</button>
    <button class="tab" data-tab="v85" type="button">16. v8.5 Safety Sandbox</button>
    <button class="tab" data-tab="v86" type="button">17. v8.6 Math &amp; Causal Lab</button>
    <button class="tab" data-tab="v87" type="button">18. v8.7 Virtual Lab &amp; Trials</button>
    <button class="tab" data-tab="v88" type="button">19. v8.8 Bayes &amp; Schedules</button>
  </nav>

  <!-- 1. OVERVIEW -->
  <section id="tab-overview" class="panel active"></section>
  <!-- 2. VIRTUAL PATIENTS -->
  <section id="tab-patients" class="panel"></section>
  <!-- 3. TUMOUR EVOLUTION -->
  <section id="tab-evolution" class="panel"></section>
  <!-- 4. MULTI-OMICS -->
  <section id="tab-omics" class="panel"></section>
  <!-- 5. MULTI-ORGAN PBPK -->
  <section id="tab-organs" class="panel"></section>
  <!-- 6. DRUG & QSP -->
  <section id="tab-drug" class="panel"></section>
  <!-- 7. UNCERTAINTY QUANTIFICATION -->
  <section id="tab-uq" class="panel"></section>
  <!-- 8. SCIENTIFIC FALSIFICATION ENGINE -->
  <section id="tab-sfe" class="panel"></section>
  <!-- 9. EVIDENCE REGISTRY -->
  <section id="tab-evidence" class="panel"></section>
  <!-- 10. INDEPENDENT VALIDATION -->
  <section id="tab-validation" class="panel"></section>
  <!-- 11. AI RESEARCH ASSISTANT -->
  <section id="tab-assistant" class="panel"></section>
  <!-- 12. V8.1 SCIENTIFIC AUDIT & MULTISCALE SPATIAL -->
  <section id="tab-audit81" class="panel"></section>
  <!-- 13. V8.2 CONSERVED PBPK, SBML, LOSO-CV & SOBOL -->
  <section id="tab-v82" class="panel"></section>
  <!-- 14. V8.3 ZERO-LEAK 66-STATE 12-ORGAN WHOLE-BODY ENGINE -->
  <section id="tab-v83" class="panel"></section>
  <!-- 15. V8.4 POWERED COHORTS, HTN AUDIT, COUPLED SPATIAL & PROFILE LIKELIHOOD -->
  <section id="tab-v84" class="panel"></section>
  <!-- 16. V8.5 VIRTUAL HUMAN SAFETY SANDBOX & 10K POPULATION STRESS -->
  <section id="tab-v85" class="panel"></section>
  <!-- 17. V8.6 MATHEMATICAL REASONING, CAUSAL PHYSICS & TRI-TRIAL SHOWDOWN -->
  <section id="tab-v86" class="panel"></section>
  <!-- 18. V8.7 VIRTUAL PRECLINICAL LABORATORY & VIRTUAL CLINICAL TRIALS -->
  <section id="tab-v87" class="panel"></section>
  <!-- 19. V8.8 EXPOSURE-GATED HOMEOSTASIS, BAYESIAN SIR & SCHEDULE PARETO -->
  <section id="tab-v88" class="panel"></section>

  <footer>
    <span id="footer-meta">ONCOVEX-8 v8.8 &middot; Built on preserved ONCOVEX-7 core</span>
    <span>
      Docs:
      <a href="PHYSICS_AND_MATH_SPEC.md">Math Spec</a> &middot;
      <a href="VIRTUAL_CHEM_AND_INGREDIENTS.md">Virtual Chemistry</a> &middot;
      <a href="CONFERENCE_RESEARCH_BRIEF.md">Research Brief</a> &middot;
      <a href="2026_CANCER_LUNG_UPDATES.md">2026 Updates</a> &middot;
      <a href="https://github.com/8souldee/oncovex7-qsp-research">Source Repo</a>
    </span>
  </footer>
</div>

<script id="oncovex8-data" type="application/json">__SNAPSHOT_JSON__</script>
<script id="oncovex8-audit-data" type="application/json">__AUDIT81_JSON__</script>
<script id="oncovex8-v82-data" type="application/json">__V82_JSON__</script>
<script id="oncovex8-v83-data" type="application/json">__V83_JSON__</script>
<script id="oncovex8-v84-data" type="application/json">__V84_JSON__</script>
<script id="oncovex8-v85-data" type="application/json">__V85_JSON__</script>
<script id="oncovex8-v86-data" type="application/json">__V86_JSON__</script>
<script id="oncovex8-v87-data" type="application/json">__V87_JSON__</script>
<script id="oncovex8-v88-data" type="application/json">__V88_JSON__</script>
<script>
(function() {
  const DATA = JSON.parse(document.getElementById("oncovex8-data").textContent);
  const R = DATA.results;
  const UQ = DATA.uncertainty;
  const VAL = DATA.validation;
  const CFG = DATA.config;

  const esc = (s) => String(s ?? "").replace(/[&<>"]/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));
  const fmt = (v, d=2) => (typeof v === "number" && Number.isFinite(v)) ? v.toFixed(d) : String(v ?? "n/a");
  const statusPill = (ok, yes="PASS", no="FLAG") => `<span class="pill ${ok ? 'ok' : 'bad'}">${ok ? yes : no}</span>`;

  // Simple SVG multi-line chart builder (scientific axes, zero gimmicks)
  function lineChart(series, xVals, opts={}) {
    const w = opts.width || 620, h = opts.height || 230;
    const pad = { l: 48, r: 16, t: 14, b: 28 };
    const iw = w - pad.l - pad.r, ih = h - pad.t - pad.b;
    const allY = series.flatMap(s => s.data.filter(Number.isFinite));
    if (opts.refLine !== undefined) allY.push(opts.refLine);
    let ymin = opts.ymin !== undefined ? opts.ymin : Math.min(...allY);
    let ymax = opts.ymax !== undefined ? opts.ymax : Math.max(...allY);
    if (ymax === ymin) { ymax += 1; ymin -= 1; }
    const ypad = (ymax - ymin) * 0.08;
    if (opts.ymin === undefined) ymin -= ypad;
    if (opts.ymax === undefined) ymax += ypad;
    const xmin = xVals[0], xmax = xVals[xVals.length - 1] || 1;
    const sx = x => pad.l + ((x - xmin) / (xmax - xmin || 1)) * iw;
    const sy = y => pad.t + ih - ((y - ymin) / (ymax - ymin || 1)) * ih;

    let grid = "";
    for (let i = 0; i <= 4; i++) {
      const yv = ymin + (ymax - ymin) * (i / 4);
      const yy = sy(yv);
      grid += `<line x1="${pad.l}" y1="${yy}" x2="${w-pad.r}" y2="${yy}" stroke="currentColor" stroke-opacity="0.12" />`;
      grid += `<text x="${pad.l-6}" y="${yy+3}" text-anchor="end" font-size="10" fill="var(--muted)" font-family="var(--mono)">${yv.toFixed(Math.abs(yv)<10?2:0)}</text>`;
    }
    for (let i = 0; i <= 4; i++) {
      const xv = xmin + (xmax - xmin) * (i / 4);
      const xx = sx(xv);
      const xLab = (xmax - xmin) < 5 ? xv.toFixed(2) : Math.round(xv);
      const xU = opts.xUnit !== undefined ? opts.xUnit : 'd';
      grid += `<text x="${xx}" y="${h-8}" text-anchor="middle" font-size="10" fill="var(--muted)" font-family="var(--mono)">${xLab}${xU}</text>`;
    }
    let refSvg = "";
    if (opts.refLine !== undefined) {
      const ry = sy(opts.refLine);
      refSvg = `<line x1="${pad.l}" y1="${ry}" x2="${w-pad.r}" y2="${ry}" stroke="#ef4444" stroke-dasharray="4,3" stroke-width="1.2"/>` +
               `<text x="${w-pad.r-4}" y="${ry-4}" text-anchor="end" font-size="9.5" fill="#ef4444" font-family="var(--mono)">${esc(opts.refLabel||'threshold')}</text>`;
    }
    const paths = series.map(s => {
      const d = s.data.map((y, idx) => `${idx===0?'M':'L'}${sx(xVals[idx]).toFixed(1)},${sy(y).toFixed(1)}`).join(" ");
      return `<path d="${d}" fill="none" stroke="${s.color}" stroke-width="${s.width||1.8}" ${s.dash?`stroke-dasharray="${s.dash}"`:""}/>`;
    }).join("");
    const legend = `<div class="legend">${series.map(s => `<span><i class="swatch" style="background:${s.color}"></i>${esc(s.label)}</span>`).join("")}</div>`;
    return `<div class="chart-box"><svg viewBox="0 0 ${w} ${h}" role="img">${grid}${refSvg}${paths}</svg>${legend}</div>`;
  }

  // Header & Footer
  const gate = R.conservation_gate_v8;
  document.getElementById("header-badges").innerHTML = [
    `<span class="pill accent">v${esc(DATA.version)}</span>`,
    `<span class="pill ok">${gate.active_states}/${gate.n_states} ODE States Active</span>`,
    `<span class="pill ok">Flow Error ${gate.flow_closure_error_L_h.toFixed(1)} L/h</span>`,
    `<span class="pill ok">Molar Drift ${gate.molar_drift_72h.toExponential(2)}</span>`,
    `<span class="pill info">${esc(CFG.experiment_id)}</span>`,
    `<span class="pill warn">Seed ${CFG.random_seed}</span>`,
    `<span class="pill bad">Lab Validation: NOT COMPLETED</span>`
  ].join("");
  document.getElementById("footer-meta").textContent =
    `ONCOVEX-8 v${DATA.version} · Experiment ${CFG.experiment_id} · Git ${CFG.git_commit} · SHA-256 ${DATA.results_hash.slice(0,16)}...`;

  // Theme & Export
  document.getElementById("theme-toggle").addEventListener("click", () => {
    const cur = document.documentElement.getAttribute("data-theme");
    document.documentElement.setAttribute("data-theme", cur === "dark" ? "light" : "dark");
  });
  document.getElementById("export-json-btn").addEventListener("click", () => {
    const blob = new Blob([JSON.stringify(DATA, null, 2)], { type: "application/json" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `oncovex8_snapshot_${CFG.experiment_id}.json`;
    a.click();
  });

  // Tab switching
  document.querySelectorAll(".tab").forEach(btn => {
    btn.addEventListener("click", () => {
      document.querySelectorAll(".tab").forEach(b => b.classList.remove("active"));
      document.querySelectorAll(".panel").forEach(p => p.classList.remove("active"));
      btn.classList.add("active");
      document.getElementById("tab-" + btn.dataset.tab).classList.add("active");
    });
  });

  // ---------------- 1. OVERVIEW ----------------
  const cin = R.virtual_populations.central_indian.summary;
  const eur = R.virtual_populations.european_default.summary;
  const evSum = R.evidence_registry.summary;
  const sfe = R.falsification;
  document.getElementById("tab-overview").innerHTML = `
    <div class="grid g4" style="margin-bottom:12px;">
      <div class="kpi"><div class="kpi-label">Active ODE States (7 Organs)</div><div class="kpi-val ok-t">${gate.active_states} / ${gate.n_states}</div><div class="kpi-sub">Upgraded from 46 (ONCOVEX-7 v3.3)</div></div>
      <div class="kpi"><div class="kpi-label">ONCOVEX-X2 7-Organ Win (CIN)</div><div class="kpi-val">${fmt(cin.seven_organ_win_pct_95ci.estimate,1)}%</div><div class="kpi-sub">95% CI: ${fmt(cin.seven_organ_win_pct_95ci.low,1)}–${fmt(cin.seven_organ_win_pct_95ci.high,1)}% (n=${cin.n})</div></div>
      <div class="kpi"><div class="kpi-label">Evidence Registry</div><div class="kpi-val">${evSum.total_parameters} params</div><div class="kpi-sub">${evSum.anchored_pct}% ext. anchored · ${evSum.experimental_measurements_count} lab-measured</div></div>
      <div class="kpi"><div class="kpi-label">SFE Contradictions Triggered</div><div class="kpi-val warn-t">${sfe.contradictions_triggered_count} / ${sfe.contradictory_scenarios.length}</div><div class="kpi-sub">${sfe.discrepancies_flagged_count} benchmark discrepancies flagged</div></div>
    </div>
    <div class="grid g2">
      <div class="card">
        <h2>Platform Architecture &amp; Reproducibility</h2>
        <p class="muted" style="margin-top:0;">${esc(DATA.disclaimer)}</p>
        <table>
          <tr><th>Field</th><th>Value</th></tr>
          <tr><td>Experiment ID</td><td class="mono">${esc(CFG.experiment_id)}</td></tr>
          <tr><td>Random Seed</td><td class="mono">${CFG.random_seed}</td></tr>
          <tr><td>Dataset Version</td><td class="mono">${esc(CFG.dataset_version)}</td></tr>
          <tr><td>Git Commit</td><td class="mono">${esc(CFG.git_commit)}</td></tr>
          <tr><td>Canonical SHA-256</td><td class="mono" style="word-break:break-all;font-size:10.5px;">${esc(DATA.results_hash)}</td></tr>
          <tr><td>Solver</td><td class="mono">SciPy BDF (conservation rtol=1e-10, atol=1e-14)</td></tr>
          <tr><td>Runtime</td><td class="mono">${R.elapsed_sec} s (real ODE integration)</td></tr>
        </table>
      </div>
      <div class="card">
        <h2>Honest Limitations &amp; Validation Maturity</h2>
        <div class="callout bad"><strong>Overall Maturity:</strong> ${esc(VAL.overall_maturity)}</div>
        <ul style="margin:6px 0 0 18px;padding:0;font-size:12px;">
          ${DATA.limitations.map(l => `<li style="margin-bottom:4px;">${esc(l)}</li>`).join("")}
        </ul>
      </div>
    </div>
    <div class="card" style="margin-top:12px;">
      <h2>Preserved ONCOVEX-7 Heritage Visuals (v2.0 &rarr; v3.4)</h2>
      <div class="svg-gallery">
        <div><img src="system_v33_overview.svg" alt="v3.3 Overview"/><div class="muted" style="font-size:11px;margin-top:3px;">ONCOVEX-7 v3.3 46-state benchmark</div></div>
        <div><img src="survival_curve.svg" alt="Survival Curve"/><div class="muted" style="font-size:11px;margin-top:3px;">v3.0 24-month OS/PFS model vs benchmarks</div></div>
        <div><img src="oncovex_x_comparison.svg" alt="ONCOVEX-X Scorecard"/><div class="muted" style="font-size:11px;margin-top:3px;">v3.1 dual cancer-lung scorecard</div></div>
      </div>
    </div>`;

  // ---------------- 2. VIRTUAL PATIENTS ----------------
  const vpComp = R.virtual_populations.comparison;
  const vpRows = Object.entries(vpComp.comparisons).map(([m, c]) => `
    <tr>
      <td class="mono">${esc(m)}</td>
      <td class="num">${fmt(c.CENTRAL_INDIAN_mean,2)} (${fmt(c.CENTRAL_INDIAN_median,2)})</td>
      <td class="num">${fmt(c.EUROPEAN_DEFAULT_mean,2)} (${fmt(c.EUROPEAN_DEFAULT_median,2)})</td>
      <td class="num">${fmt(c.mean_diff_b_minus_a,2)}</td>
      <td class="num">[${fmt(c.bootstrap_95ci_low,2)}, ${fmt(c.bootstrap_95ci_high,2)}]</td>
      <td class="num">${fmt(c.mann_whitney_p,4)}</td>
    </tr>`).join("");
  const sampleVPs = R.virtual_populations.central_indian.sample_patients;
  const vpCardRows = sampleVPs.map(p => `
    <tr>
      <td class="mono">${esc(p.patient_id)}</td>
      <td>${p.age_yr}${esc(p.sex)} · ${p.pk.bw_kg}kg</td>
      <td class="mono">${p.genomics.cyp2d6_activity_score} / ${p.genomics.cyp3a4_base_activity}</td>
      <td>${p.organs.is_ild_comorbid?'<span class="pill warn">ILD</span>':'<span class="pill ok">Normal</span>'} eGFR=${p.organs.renal_rel}</td>
      <td>${esc(p.metabolism.comedication)}</td>
      <td>PD-L1 ${p.immune.pdl1_tps_pct}% · IL-6 ${p.immune.il6_base_pg_ml}</td>
      <td><span class="pill info">SYNTHETIC</span></td>
    </tr>`).join("");
  document.getElementById("tab-patients").innerHTML = `
    <div class="callout warn"><strong>Data Origin Guarantee:</strong> Every profile below is strictly labeled <code>SYNTHETIC_VIRTUAL_PATIENT</code>. p-values reflect synthetic sample size (n=${vpComp.n_a} vs n=${vpComp.n_b}), not clinical trial findings.</div>
    <div class="card" style="margin-bottom:12px;">
      <h2>Synthetic Population Comparison: Central Indian vs European Default (ONCOVEX-X2 + Auto-Rx)</h2>
      <div class="table-wrap"><table>
        <tr><th>Metric</th><th class="num">Central Indian Mean (Med)</th><th class="num">European Mean (Med)</th><th class="num">Diff (EU&minus;IN)</th><th class="num">Bootstrap 95% CI</th><th class="num">Mann-Whitney p</th></tr>
        ${vpRows}
      </table></div>
    </div>
    <div class="card">
      <h2>Sample Synthetic Digital Twins (Central Indian Cohort Preview)</h2>
      <div class="table-wrap"><table>
        <tr><th>ID</th><th>Demo / BW</th><th>CYP2D6 AS / 3A4</th><th>Lung &amp; Kidney</th><th>Co-Med</th><th>Immune</th><th>Origin</th></tr>
        ${vpCardRows}
      </table></div>
    </div>`;

  // ---------------- 3. TUMOUR EVOLUTION ----------------
  const evo = R.cancer_evolution;
  const evoRunCont = evo.runs.continuous;
  const evoRunAdap = evo.runs.adaptive;
  const evoDays = evoRunCont.timeseries.day;
  const evoSumRows = Object.entries(evo.summary).map(([s, m]) => `
    <tr>
      <td class="mono">${esc(s)}</td>
      <td class="num">${fmt(m.drug_on_fraction*100,1)}%</td>
      <td class="num">${fmt(m.nadir_diameter_change_pct,1)}%</td>
      <td class="num">${fmt(m.end_diameter_change_pct,1)}%</td>
      <td class="num">${fmt(m.final_resistant_fraction*100,1)}%</td>
      <td class="num">${m.time_to_resistance_50pct_days ?? '—'}</td>
      <td class="num">${m.time_to_progression_days ?? '—'}</td>
      <td class="num">${fmt(m.final_shannon_entropy,3)}</td>
    </tr>`).join("");
  document.getElementById("tab-evolution").innerHTML = `
    <div class="callout"><strong>Hypothesis Note:</strong> ${esc(evo.runs.continuous.disclaimer)}</div>
    <div class="grid g2" style="margin-bottom:12px;">
      <div class="card">
        <h2>4-Clone Dynamics: Continuous Treatment (360 d)</h2>
        ${lineChart([
          { label: "Sensitive (S)", data: evoRunCont.timeseries.S_cm3, color: "#38bdf8" },
          { label: "Persister (P)", data: evoRunCont.timeseries.P_cm3, color: "#f59e0b" },
          { label: "Resistant (R_acq)", data: evoRunCont.timeseries.R_acq_cm3, color: "#ef4444" },
          { label: "Resistant (R_pre)", data: evoRunCont.timeseries.R_pre_cm3, color: "#a855f7" },
          { label: "Total Volume", data: evoRunCont.timeseries.total_cm3, color: "#10b981", dash: "4,3" },
        ], evoDays, { ymin: 0 })}
      </div>
      <div class="card">
        <h2>Continuous vs Adaptive Resistance Fraction &amp; Entropy</h2>
        ${lineChart([
          { label: "Continuous R-frac", data: evoRunCont.timeseries.resistant_fraction, color: "#ef4444" },
          { label: "Adaptive R-frac", data: evoRunAdap.timeseries.resistant_fraction, color: "#10b981" },
          { label: "Continuous Shannon H", data: evoRunCont.timeseries.shannon_entropy, color: "#38bdf8", dash: "4,2" },
          { label: "Adaptive Shannon H", data: evoRunAdap.timeseries.shannon_entropy, color: "#f59e0b", dash: "4,2" },
        ], evoDays, { ymin: 0 })}
      </div>
    </div>
    <div class="grid g2">
      <div class="card">
        <h2>Strategy Comparison Summary (Logistic Competition, K=220 cm&sup3;)</h2>
        <div class="table-wrap"><table>
          <tr><th>Schedule</th><th class="num">Drug On</th><th class="num">Nadir &Delta;D</th><th class="num">End &Delta;D</th><th class="num">Final R%</th><th class="num">T<sub>R&gt;50%</sub> (d)</th><th class="num">TTP (d)</th><th class="num">Entropy H</th></tr>
          ${evoSumRows}
        </table></div>
      </div>
      <div class="card">
        <h2>Documented Mathematical Assumptions</h2>
        <ul style="margin:4px 0 0 18px;padding:0;font-size:12px;">
          ${evo.assumptions.map(a => `<li style="margin-bottom:5px;">${esc(a)}</li>`).join("")}
        </ul>
      </div>
    </div>
    <div class="card" style="margin-top:12px;">
      <h2>Interactive Live 4-Clone Evolution Sandbox (Client-Side RK4) <span class="pill accent">REAL-TIME</span></h2>
      <div class="ctrl-row">
        <label class="field">Schedule<select id="evo-sched"><option value="continuous">Continuous</option><option value="intermittent">Intermittent (2w/1w)</option><option value="adaptive" selected>Adaptive (pause 50%, resume 100%)</option><option value="none">Untreated</option></select></label>
        <label class="field">Growth Model<select id="evo-gm"><option value="logistic" selected>Logistic</option><option value="gompertz">Gompertz</option></select></label>
        <label class="field">Resistant Fitness Cost (%)<input type="number" id="evo-fc" value="18" min="0" max="60" style="width:74px;"/></label>
        <label class="field">Kill Multiplier<input type="number" id="evo-kill" value="1.0" min="0.2" max="2.5" step="0.1" style="width:74px;"/></label>
        <label class="field">Hypoxia Penalty<input type="number" id="evo-hyp" value="0.35" min="0.05" max="0.85" step="0.05" style="width:74px;"/></label>
        <label class="field">Plasticity Mult<input type="number" id="evo-pl" value="3.0" min="0.5" max="10" step="0.5" style="width:74px;"/></label>
        <button class="btn primary" id="evo-run-btn" type="button">Run 360-Day RK4</button>
      </div>
      <div id="evo-live-kpi" class="grid g4" style="margin-bottom:8px;"></div>
      <div id="evo-live-chart"></div>
    </div>`;
  function runLiveEvo() {
    const sched = document.getElementById("evo-sched").value;
    const gm = document.getElementById("evo-gm").value;
    const fc = Math.max(0, Math.min(0.8, (+document.getElementById("evo-fc").value || 0) / 100));
    const km = Math.max(0.1, +document.getElementById("evo-kill").value || 1.0);
    const hyp = Math.max(0.05, Math.min(0.9, +document.getElementById("evo-hyp").value || 0.35));
    const plm = Math.max(0.1, +document.getElementById("evo-pl").value || 3.0);
    const v0 = 35.0, K = 220.0, rS = 0.0110, rP = 0.0040, rRa = rS * (1 - fc), rRp = rS * (1 - fc - 0.04);
    let s = v0*0.935, p = v0*0.050, ra = v0*0.005, rp = v0*0.010;
    let on = true, onDays = 0, tR50 = null;
    const days = [0], arrS = [s], arrP = [p], arrR = [ra+rp], arrT = [s+p+ra+rp];
    function deriv(st, act) {
      const [cs, cp, cra, crp] = st.map(v => Math.max(0, v));
      const vt = cs + cp + cra + crp;
      const gf = gm === "logistic" ? Math.max(0, 1 - vt / K) : Math.max(0, Math.log(K / Math.max(1e-6, Math.min(vt, K))) / Math.log(K / v0));
      const pen = Math.max(0.35, 1 - 0.25 * hyp * (vt / (vt + 18)));
      const kT = act * km * 0.022 * pen, kI = act * km * 0.011 * 0.85;
      const mSP = 3e-4 * (1 + plm * act), mPS = 4e-5 * (act < 0.5 ? 1.5 : 0.5), mPR = 4.5e-5 * (1 + 0.8 * act);
      return [
        rS*gf*cs - (kT+kI)*cs - mSP*cs + mPS*cp,
        rP*gf*cp + mSP*cs - (mPS+mPR)*cp - 0.2*(kT+kI)*cp,
        rRa*gf*cra + mPR*cp - (0.04*kT+0.3*kI)*cra,
        rRp*gf*crp - (0.04*kT+0.3*kI)*crp,
      ];
    }
    const dt = 0.5;
    for (let d = 0; d < 360; d++) {
      const vt = s+p+ra+rp;
      let act = 0;
      if (sched === "continuous") act = 1;
      else if (sched === "intermittent") act = (d % 21) < 14 ? 1 : 0;
      else if (sched === "adaptive") {
        if (on && vt <= 0.5 * v0) on = false;
        else if (!on && vt >= v0) on = true;
        act = on ? 1 : 0;
      }
      if (act > 0.5) onDays++;
      let st = [s, p, ra, rp];
      for (let sub = 0; sub < 2; sub++) {
        const k1 = deriv(st, act);
        const k2 = deriv(st.map((v,i)=>v+0.5*dt*k1[i]), act);
        const k3 = deriv(st.map((v,i)=>v+0.5*dt*k2[i]), act);
        const k4 = deriv(st.map((v,i)=>v+dt*k3[i]), act);
        st = st.map((v,i)=>Math.max(0, v + (dt/6)*(k1[i]+2*k2[i]+2*k3[i]+k4[i])));
      }
      [s, p, ra, rp] = st;
      const tot = s+p+ra+rp;
      const rf = (ra+rp) / Math.max(1e-9, tot);
      if (tR50 === null && rf >= 0.5) tR50 = d+1;
      if ((d+1) % 3 === 0) { days.push(d+1); arrS.push(s); arrP.push(p); arrR.push(ra+rp); arrT.push(tot); }
    }
    const endDD = 100 * (Math.pow(arrT[arrT.length-1]/v0, 1/3) - 1);
    const endRF = 100 * (arrR[arrR.length-1] / Math.max(1e-9, arrT[arrT.length-1]));
    document.getElementById("evo-live-kpi").innerHTML = [
      `<div class="kpi"><div class="kpi-label">End &Delta;D (360 d)</div><div class="kpi-val">${endDD.toFixed(1)}%</div></div>`,
      `<div class="kpi"><div class="kpi-label">Final Resistant %</div><div class="kpi-val ${endRF>50?'bad-t':'ok-t'}">${endRF.toFixed(1)}%</div></div>`,
      `<div class="kpi"><div class="kpi-label">Time to R &gt; 50%</div><div class="kpi-val">${tR50 ?? '>360'} d</div></div>`,
      `<div class="kpi"><div class="kpi-label">Drug-On Days</div><div class="kpi-val">${onDays} / 360</div></div>`,
    ].join("");
    document.getElementById("evo-live-chart").innerHTML = lineChart([
      { label: "Sensitive (S)", data: arrS, color: "#38bdf8" },
      { label: "Persister (P)", data: arrP, color: "#f59e0b" },
      { label: "Total Resistant (R_acq + R_pre)", data: arrR, color: "#ef4444" },
      { label: "Total Tumour (cm³)", data: arrT, color: "#10b981", dash: "4,3" },
    ], days, { ymin: 0 });
  }
  document.getElementById("evo-run-btn").addEventListener("click", runLiveEvo);
  ["evo-sched","evo-gm","evo-fc","evo-kill","evo-hyp","evo-pl"].forEach(id => document.getElementById(id).addEventListener("input", runLiveEvo));
  runLiveEvo();

  // ---------------- 4. MULTI-OMICS ----------------
  const om = R.multi_omics;
  const omRows = om.sample_profiles.map((p, idx) => {
    const mod = om.sample_modulators[idx];
    return `<tr>
      <td class="mono">${esc(p.sample_id)}</td>
      <td class="mono">${esc(p.genomics.EGFR)} / ${esc(p.genomics.ALK)} / ${esc(p.genomics.KRAS)} / ${esc(p.genomics.TP53)} / ${esc(p.genomics.MET)}</td>
      <td class="num">${p.proteomics.PD_L1_TPS_pct}%</td>
      <td class="num">${p.genomics.TMB_mut_Mb}</td>
      <td class="num">${p.transcriptomics.IFNG_T_CELL_z}</td>
      <td class="num">${p.epigenomics.PDL1_promoter_methyl}</td>
      <td class="num">${p.metabolomics.lactate_mM} mM</td>
      <td class="num">${mod.tki_sensitivity_mult}&times; / ${mod.immune_sensitivity_mult}&times;</td>
    </tr>`;
  }).join("");
  const corrRows = om.correlations_vs_dD.map(c => `
    <tr>
      <td class="mono">${esc(c.marker)}</td>
      <td class="num">${fmt(c.spearman_rho,3)}</td>
      <td class="num">${fmt(c.p_raw,4)}</td>
      <td class="num">${fmt(c.fdr_q,4)}</td>
      <td><span class="pill warn">HYPOTHESIS ONLY</span></td>
    </tr>`).join("");
  document.getElementById("tab-omics").innerHTML = `
    <div class="callout warn"><strong>No Fabricated Datasets:</strong> Profiles below are <code>is_synthetic: true</code> mock multi-omics layers demonstrating software integration across Genomics, Transcriptomics, Proteomics, Epigenomics, and Metabolomics. Biomarker associations are exploratory, NOT independently validated discoveries.</div>
    <div class="card" style="margin-bottom:12px;">
      <h2>5-Layer Multi-Omics Matrix (Synthetic Cohort Preview)</h2>
      <div class="table-wrap"><table>
        <tr><th>Sample</th><th>EGFR / ALK / KRAS / TP53 / MET</th><th class="num">PD-L1</th><th class="num">TMB</th><th class="num">IFN&gamma; z</th><th class="num">PD-L1 Meth</th><th class="num">Lactate</th><th class="num">Mod (TKI / IMM)</th></tr>
        ${omRows}
      </table></div>
    </div>
    <div class="grid g2">
      <div class="card">
        <h2>Exploratory Spearman Correlations vs Tumour &Delta;D (BH-FDR)</h2>
        <div class="table-wrap"><table>
          <tr><th>Marker</th><th class="num">Spearman &rho;</th><th class="num">p (raw)</th><th class="num">FDR q</th><th>Status</th></tr>
          ${corrRows}
        </table></div>
      </div>
      <div class="card">
        <h2>Public Dataset CSV Schema Validator (TCGA / CPTAC / DepMap-style)</h2>
        <p class="muted" style="margin-top:0;font-size:11.5px;">Paste CSV rows with header <code>sample_id,EGFR,PD_L1_TPS_pct,TMB_mut_Mb,sIL6_pg_mL</code> to validate locally (missing/invalid rows flagged, never fabricated).</p>
        <textarea id="omics-csv-in" rows="4">sample_id,EGFR,PD_L1_TPS_pct,TMB_mut_Mb,sIL6_pg_mL
EXT-001,WT,65,11.4,7.2
EXT-002,MUT,150,8.1,bad_val</textarea>
        <div style="margin-top:8px;display:flex;gap:8px;align-items:center;">
          <button class="btn primary" id="validate-csv-btn" type="button">Validate CSV Schema</button>
          <span id="csv-val-out" class="mono" style="font-size:11.5px;"></span>
        </div>
      </div>
    </div>`;
  document.getElementById("validate-csv-btn").addEventListener("click", () => {
    const lines = document.getElementById("omics-csv-in").value.trim().split(/\r?\n/);
    if (lines.length < 2) { document.getElementById("csv-val-out").textContent = "Need header + >=1 row"; return; }
    const hdr = lines[0].split(",").map(s => s.trim());
    let ok = 0, bad = 0; const msgs = [];
    for (let i = 1; i < lines.length; i++) {
      const cols = lines[i].split(",").map(s => s.trim());
      const row = {}; hdr.forEach((h, j) => row[h] = cols[j] ?? "");
      const errs = [];
      if (!row.sample_id) errs.push("missing sample_id");
      if (row.PD_L1_TPS_pct !== "" && (isNaN(+row.PD_L1_TPS_pct) || +row.PD_L1_TPS_pct < 0 || +row.PD_L1_TPS_pct > 100)) errs.push("PD_L1 out of [0,100]");
      if (row.sIL6_pg_mL !== "" && (isNaN(+row.sIL6_pg_mL) || +row.sIL6_pg_mL < 0)) errs.push("invalid sIL6");
      if (errs.length) { bad++; msgs.push(`Row ${i}: ${errs.join("; ")}`); } else ok++;
    }
    document.getElementById("csv-val-out").innerHTML = `<span class="${bad?'bad-t':'ok-t'}">Valid: ${ok}, Rejected: ${bad}</span> ${msgs.length ? '· '+esc(msgs.join(' | ')) : ''}`;
  });

  // ---------------- 5. MULTI-ORGAN PBPK (7 ORGANS) ----------------
  const refLeg = R.reference_patient_curves.legacy.simulation;
  const refX = R.reference_patient_curves.oncovex_x.simulation;
  const refX2 = R.reference_patient_curves.oncovex_x2.simulation;
  const refOD = R.reference_patient_curves.oncovex_x2_5x_od.simulation;
  const organMetaRows = Object.entries(R.organ_physiology_metadata).map(([k, v]) => `
    <tr>
      <td style="text-transform:capitalize;font-weight:600;">${esc(k.replace("_"," "))}</td>
      <td class="mono" style="font-size:10.5px;">${esc(v.states.join(", "))}</td>
      <td class="num">${v.volume_70kg_L} L</td>
      <td class="num">${(v.flow_fraction_QCO*100).toFixed(0)}%</td>
      <td style="font-size:11px;">${esc(v.toxicity_gate)}</td>
      <td class="muted" style="font-size:11px;">${esc(v.reference)}</td>
    </tr>`).join("");
  const toxCompareRows = [
    ["Liver: Peak ALT (U/L)", refLeg.organs.liver.peak_ALT_U_L, refX.organs.liver.peak_ALT_U_L, refX2.organs.liver.peak_ALT_U_L, refOD.organs.liver.peak_ALT_U_L, "≥200"],
    ["Kidneys: Min eGFR (rel)", refLeg.organs.kidneys.min_eGFR_rel, refX.organs.kidneys.min_eGFR_rel, refX2.organs.kidneys.min_eGFR_rel, refOD.organs.kidneys.min_eGFR_rel, "drop ≥35%"],
    ["Kidneys: Peak KIM-1 idx", refLeg.organs.kidneys.peak_KIM1_idx, refX.organs.kidneys.peak_KIM1_idx, refX2.organs.kidneys.peak_KIM1_idx, refOD.organs.kidneys.peak_KIM1_idx, "≥3.0"],
    ["Lungs: Peak PNEU idx", refLeg.organs.lungs.peak_PNEU, refX.organs.lungs.peak_PNEU, refX2.organs.lungs.peak_PNEU, refOD.organs.lungs.peak_PNEU, "≥2.2"],
    ["Lungs: FVC (mL/yr)", refLeg.organs.lungs.fvc_change_mL_yr, refX.organs.lungs.fvc_change_mL_yr, refX2.organs.lungs.fvc_change_mL_yr, refOD.organs.lungs.fvc_change_mL_yr, "clinical"],
    ["Heart: Peak SBP (mmHg)", refLeg.organs.heart.peak_SBP_mmHg, refX.organs.heart.peak_SBP_mmHg, refX2.organs.heart.peak_SBP_mmHg, refOD.organs.heart.peak_SBP_mmHg, "≥160"],
    ["Heart: Peak ΔQTcF (ms)", refLeg.organs.heart.peak_dQTcF_ms, refX.organs.heart.peak_dQTcF_ms, refX2.organs.heart.peak_dQTcF_ms, refOD.organs.heart.peak_dQTcF_ms, "≥20"],
    ["Bone Marrow: Nadir ANC", refLeg.organs.bone_marrow.nadir_ANC, refX.organs.bone_marrow.nadir_ANC, refX2.organs.bone_marrow.nadir_ANC, refOD.organs.bone_marrow.nadir_ANC, "<1.0"],
    ["Bone Marrow: Nadir PLT", refLeg.organs.bone_marrow.nadir_PLT, refX.organs.bone_marrow.nadir_PLT, refX2.organs.bone_marrow.nadir_PLT, refOD.organs.bone_marrow.nadir_PLT, "<50"],
    ["GI: Peak Diarrhea/Colitis idx", refLeg.organs.gastrointestinal.peak_GI_TOX, refX.organs.gastrointestinal.peak_GI_TOX, refX2.organs.gastrointestinal.peak_GI_TOX, refOD.organs.gastrointestinal.peak_GI_TOX, "≥2.5"],
    ["CNS: Peak Neurotoxicity idx", refLeg.organs.cns.peak_CNS_TOX, refX.organs.cns.peak_CNS_TOX, refX2.organs.cns.peak_CNS_TOX, refOD.organs.cns.peak_CNS_TOX, "≥2.2"],
    ["Safety: Min TGF-β", refLeg.min_TGFB, refX.min_TGFB, refX2.min_TGFB, refOD.min_TGFB, "<0.40"],
  ].map(r => `<tr><td>${r[0]}</td><td class="num">${r[1]}</td><td class="num">${r[2]}</td><td class="num">${r[3]}</td><td class="num bad-t">${r[4]}</td><td class="mono muted">${r[5]}</td></tr>`).join("");
  document.getElementById("tab-organs").innerHTML = `
    <div class="grid g2" style="margin-bottom:12px;">
      <div class="card">
        <h2>PBPK Organ Distribution (ONCOVEX-X2, 168 d, &mu;M)</h2>
        ${lineChart([
          { label: "Liver", data: refX2.timeseries.C_liv_uM, color: "#f59e0b" },
          { label: "Lung", data: refX2.timeseries.C_lun_uM, color: "#38bdf8" },
          { label: "Kidney", data: refX2.timeseries.C_kid_uM, color: "#a855f7" },
          { label: "Brain (CNS)", data: refX2.timeseries.C_brn_uM, color: "#94a3b8" },
          { label: "Tumour", data: refX2.timeseries.C_tum_uM, color: "#10b981" },
        ], refX2.timeseries.day, { ymin: 0 })}
      </div>
      <div class="card">
        <h2>7-Organ Toxicity Comparison (Reference Twin: ${esc(R.reference_patient_curves.oncovex_x2.patient_id)})</h2>
        <div class="table-wrap"><table>
          <tr><th>Organ Endpoint</th><th class="num">Legacy</th><th class="num">OX-X</th><th class="num">OX-X2</th><th class="num">5&times; OD</th><th>Gate</th></tr>
          ${toxCompareRows}
        </table></div>
      </div>
    </div>
    <div class="card">
      <h2>Physiological 7-Organ Parameters &amp; Traceable References (56/56 Active ODE States)</h2>
      <div class="table-wrap"><table>
        <tr><th>Organ System</th><th>ODE States</th><th class="num">Vol (70kg)</th><th class="num">% Q_CO</th><th>Toxicity Gate</th><th>Reference</th></tr>
        ${organMetaRows}
      </table></div>
    </div>`;

  // ---------------- 6. DRUG RESPONSE & QSP ----------------
  const drugRows = R.drug_profiles.map(d => `
    <tr>
      <td style="font-weight:600;">${esc(d.name)}</td>
      <td class="num">${(d.fm_3A4*100).toFixed(0)} / ${(d.fm_2D6*100).toFixed(0)} / ${(d.fm_ren_ugt*100).toFixed(0)}%</td>
      <td class="num">${d.EC50_ALT_nM} nM</td>
      <td class="num">${d.il6_blockade} / ${d.tgfb_blockade} / ${d.pde4b_antifib}</td>
      <td class="num">${d.k_kill_tki_d} / ${d.k_kill_imm_d}</td>
      <td><span class="pill warn">${esc(d.status)}</span></td>
    </tr>`).join("");
  document.getElementById("tab-drug").innerHTML = `
    <div class="callout warn">All ONCOVEX drug profiles are <code>IN_SILICO_HYPOTHESIS</code> concepts — not synthesized, approved, clinically effective, or safe. Tumour kill constants remain strictly frozen across comparisons.</div>
    <div class="grid g2" style="margin-bottom:12px;">
      <div class="card">
        <h2>168-Day Liver ALT (U/L): Therapeutic vs 5&times; Overdose</h2>
        ${lineChart([
          { label: "Legacy (1×)", data: refLeg.timeseries.ALT, color: "#f59e0b" },
          { label: "ONCOVEX-X (1×)", data: refX.timeseries.ALT, color: "#38bdf8" },
          { label: "ONCOVEX-X2 (1×)", data: refX2.timeseries.ALT, color: "#10b981" },
          { label: "ONCOVEX-X2 (5× OD)", data: refOD.timeseries.ALT, color: "#ef4444" },
        ], refX2.timeseries.day, { refLine: 200, refLabel: "Gr 3+ ALT (200 U/L)", ymin: 0 })}
      </div>
      <div class="card">
        <h2>168-Day TGF-&beta; Bridge &amp; Lung Pneumonitis Index</h2>
        ${lineChart([
          { label: "Legacy TGF-β", data: refLeg.timeseries.TGFB, color: "#94a3b8", dash: "4,3" },
          { label: "OX-X TGF-β (0.55 block!)", data: refX.timeseries.TGFB, color: "#ef4444" },
          { label: "OX-X2 TGF-β (0.15 gentle)", data: refX2.timeseries.TGFB, color: "#10b981" },
          { label: "OX-X2 PNEU idx", data: refX2.timeseries.PNEU, color: "#38bdf8" },
        ], refX2.timeseries.day, { refLine: 0.40, refLabel: "TGF-β safety floor (0.40)", ymin: 0 })}
      </div>
    </div>
    <div class="card" style="margin-bottom:12px;">
      <h2>Interactive Steady-State DDI &amp; AUCR Screening Calculator</h2>
      <div class="ctrl-row">
        <label class="field">Drug<select id="ddi-drug"><option value="legacy">Legacy ONCOVEX-7 (75/20/5)</option><option value="oncovex_x">ONCOVEX-X (30/10/60)</option><option value="oncovex_x2" selected>ONCOVEX-X2 (15/18/67)</option></select></label>
        <label class="field">CYP2D6 AS<select id="ddi-2d6"><option value="0">PM (0.0)</option><option value="0.5">IM (0.5)</option><option value="1" selected>NM (1.0)</option><option value="2">UM (2.0)</option></select></label>
        <label class="field">Co-med<select id="ddi-comed"><option value="none">None</option><option value="tb">TB Rifampin (IND 3.5×)</option><option value="azole">Strong Azole (I 65%)</option></select></label>
        <label class="field">Kidney eGFR<select id="ddi-renal"><option value="1">Normal (100%)</option><option value="0.5">CKD-3 (50%)</option><option value="0.25">CKD-4 (25%)</option></select></label>
        <label class="field">IL-6 (pg/mL)<input type="number" id="ddi-il6" value="6" min="1" max="100" style="width:78px;"/></label>
        <div id="ddi-out" class="kpi" style="min-width:210px;"></div>
      </div>
    </div>
    <div class="card">
      <h2>Preserved Hypothetical Compound Registry</h2>
      <div class="table-wrap"><table>
        <tr><th>Profile</th><th class="num">3A4 / 2D6 / Ren+UGT</th><th class="num">EC50 ALT</th><th class="num">IL-6R / TGF-&beta; / PDE4B</th><th class="num">Kill TKI / IMM (frozen)</th><th>Status</th></tr>
        ${drugRows}
      </table></div>
    </div>`;
  function updateDDI() {
    const k = document.getElementById("ddi-drug").value;
    const d = R.drug_profiles.find(x => x.key === k);
    const as = +document.getElementById("ddi-2d6").value;
    const cm = document.getElementById("ddi-comed").value;
    const ren = +document.getElementById("ddi-renal").value;
    const il6 = +document.getElementById("ddi-il6").value || 6;
    const i3 = cm === "azole" ? 0.65 : 0, ind = cm === "tb" ? 3.5 : 1.0;
    const il6Eff = Math.max(0, il6 - 5) * (1 - d.il6_blockade);
    const cyp3 = Math.max(0.05, 1 - 0.65 * il6Eff / (28 + il6Eff));
    const cl = d.fm_3A4 * cyp3 * (1 - i3) * ind + d.fm_2D6 * as + d.fm_ren_ugt * (0.65 * ren + 0.35);
    const aucr = 1 / Math.max(0.05, cl);
    const cls = aucr >= 1.8 ? "bad-t" : (aucr <= 0.5 ? "warn-t" : "ok-t");
    const zone = aucr >= 1.8 ? "DILI HIGH EXPOSURE" : (aucr <= 0.5 ? "SUBTHERAPEUTIC" : "OPTIMAL WINDOW");
    document.getElementById("ddi-out").innerHTML = `<div class="kpi-label">Predicted AUCR (Analytical Screen)</div><div class="kpi-val ${cls}">${aucr.toFixed(2)}&times;</div><div class="kpi-sub">${zone} · CYP3A4=${cyp3.toFixed(2)}</div>`;
  }
  ["ddi-drug","ddi-2d6","ddi-comed","ddi-renal","ddi-il6"].forEach(id => document.getElementById(id).addEventListener("input", updateDDI));
  updateDDI();

  // ---------------- 7. UNCERTAINTY QUANTIFICATION ----------------
  const uqDists = Object.entries(UQ.distributions).map(([k, d]) => `
    <tr>
      <td class="mono">${esc(k)}</td>
      <td class="num">${d.median}</td>
      <td class="num">[${d.q25}, ${d.q75}]</td>
      <td class="num">[${d.q05}, ${d.q95}]</td>
      <td class="num">[${d.q025}, ${d.q975}]</td>
      <td class="num">${d.sd}</td>
    </tr>`).join("");
  const uqRates = Object.entries(UQ.rate_estimates_pct_95ci).map(([k, c]) => `
    <div class="kpi"><div class="kpi-label">${esc(k)}</div><div class="kpi-val">${fmt(c.estimate,1)}%</div><div class="kpi-sub">95% CI: ${fmt(c.low,1)}–${fmt(c.high,1)}%</div></div>`).join("");
  const sensList = UQ.sensitivity.peak_ALT;
  const tornadoSvg = (() => {
    const w = 540, h = sensList.length * 26 + 24, mid = 290;
    const rows = sensList.map((s, i) => {
      const val = s.prcc !== null ? s.prcc : s.spearman_rho;
      const bw = Math.abs(val) * 190;
      const x = val >= 0 ? mid : mid - bw;
      const y = 14 + i * 26;
      return `<text x="${mid-205}" y="${y+13}" font-size="11" fill="var(--fg)" font-family="var(--mono)">${esc(s.parameter)}</text>` +
             `<rect x="${x}" y="${y+2}" width="${bw.toFixed(1)}" height="14" rx="2" fill="${val>=0?'#f59e0b':'#38bdf8'}"/>` +
             `<text x="${val>=0?x+bw+5:x-5}" y="${y+13}" text-anchor="${val>=0?'start':'end'}" font-size="10" fill="var(--muted)" font-family="var(--mono)">${val.toFixed(2)}</text>`;
    }).join("");
    return `<div class="chart-box"><svg viewBox="0 0 ${w} ${h}"><line x1="${mid}" y1="6" x2="${mid}" y2="${h-10}" stroke="var(--muted)" stroke-dasharray="3,2"/>${rows}</svg><div class="legend"><span><i class="swatch" style="background:#f59e0b"></i>Positive PRCC (raises Peak ALT)</span><span><i class="swatch" style="background:#38bdf8"></i>Negative PRCC (lowers Peak ALT)</span></div></div>`;
  })();
  const scenRows = Object.entries(R.scenarios.oncovex_x2.scenarios).map(([name, sc]) => `
    <tr>
      <td class="mono">${esc(name)}</td>
      <td class="num">${sc.end_d_change_pct}%</td>
      <td class="num">${sc.peak_ALT}</td>
      <td class="num">${sc.peak_PNEU}</td>
      <td class="num">${sc.peak_SBP}</td>
      <td class="num">${sc.peak_dQTcF_ms}</td>
      <td class="num">${sc.min_TGFB}</td>
      <td>${statusPill(sc.seven_organ_safe_win, "7-ORG OK", "FLAG")}</td>
    </tr>`).join("");
  const robRows = Object.entries(R.robustness.robustness).map(([lvl, r]) => `
    <tr>
      <td class="mono">${esc(lvl)}</td>
      <td class="num">${r.n_runs}</td>
      <td class="num">${r.orr_preserved_pct}%</td>
      <td class="num">${r.safe_win_preserved_pct}%</td>
      <td class="num">${r.no_gr3_alt_pct}%</td>
      <td class="num">${r.no_gr3_pneu_pct}%</td>
      <td class="num">[${r.end_d_summary.q05}, ${r.end_d_summary.q95}]%</td>
    </tr>`).join("");
  const mcRows = R.model_comparison.map(m => `
    <tr><td>${esc(m.model_name)}</td><td class="num">${m.n_states}</td><td class="num">${m.n_free_parameters}</td><td class="num">${m.rmse}</td><td class="num">${m.gmfe}</td><td class="num">${m.aic_proxy}</td><td class="num">${m.bic_proxy}</td></tr>`).join("");
  document.getElementById("tab-uq").innerHTML = `
    <div class="callout">${esc(UQ.uncertainty_note)} (Method: <code>${esc(UQ.sampling_method)}</code>, N=${UQ.n_samples}, seed=${UQ.seed}).</div>
    <div class="grid g4" style="margin-bottom:12px;">${uqRates}</div>
    <div class="grid g2" style="margin-bottom:12px;">
      <div class="card"><h2>Global Sensitivity (PRCC Tornado &mdash; Peak ALT)</h2>${tornadoSvg}</div>
      <div class="card">
        <h2>Empirical Prediction Intervals (Sobol QMC)</h2>
        <div class="table-wrap"><table>
          <tr><th>Endpoint</th><th class="num">Median</th><th class="num">IQR (50%)</th><th class="num">90% CI</th><th class="num">95% CI</th><th class="num">SD</th></tr>
          ${uqDists}
        </table></div>
      </div>
    </div>
    <div class="card" style="margin-bottom:12px;">
      <h2>Scenario Stress-Test Matrix (ONCOVEX-X2 + Auto-Rx)</h2>
      <div class="table-wrap"><table>
        <tr><th>Scenario</th><th class="num">&Delta;D</th><th class="num">ALT</th><th class="num">PNEU</th><th class="num">SBP</th><th class="num">&Delta;QTcF</th><th class="num">min TGF-&beta;</th><th>7-Organ</th></tr>
        ${scenRows}
      </table></div>
    </div>
    <div class="grid g2">
      <div class="card"><h2>Robustness Analysis (&plusmn;20% / &plusmn;50% Perturbations)</h2><div class="table-wrap"><table><tr><th>Level</th><th class="num">n</th><th class="num">ORR</th><th class="num">Safe Win</th><th class="num">No Gr3 ALT</th><th class="num">No Gr3 PNEU</th><th class="num">90% &Delta;D</th></tr>${robRows}</table></div></div>
      <div class="card"><h2>Model Comparison (vs Shared Clinical Anchors)</h2><div class="table-wrap"><table><tr><th>Model</th><th class="num">States</th><th class="num">k</th><th class="num">RMSE</th><th class="num">GMFE</th><th class="num">AIC*</th><th class="num">BIC*</th></tr>${mcRows}</table></div></div>
    </div>`;

  // ---------------- 8. SCIENTIFIC FALSIFICATION ENGINE ----------------
  const drvRows = sfe.assumption_drivers.map(d => `
    <tr>
      <td class="mono">${esc(d.parameter_id)}</td>
      <td>${esc(d.parameter_name)}</td>
      <td><span class="pill warn">${esc(d.evidence_category)}</span></td>
      <td class="num">${d.estimated_sensitivity}</td>
      <td class="num">${d.weakness_weight}</td>
      <td class="num"><strong>${d.assumption_risk_score}</strong></td>
    </tr>`).join("");
  const probeRows = sfe.contradictory_scenarios.map(p => `
    <tr>
      <td class="mono">${esc(p.probe)}</td>
      <td class="num">${p.dose_multiplier}&times;</td>
      <td>${p.prediction_broken?'<span class="pill bad">BROKEN</span>':'<span class="pill ok">HELD</span>'}</td>
      <td class="mono" style="font-size:11px;">${p.failure_modes.length?esc(p.failure_modes.join(", ")):"—"}</td>
    </tr>`).join("");
  const discRows = sfe.benchmark_discrepancies.map(b => `
    <tr>
      <td class="mono">${esc(b.metric)}</td>
      <td class="num">${b.observed}</td>
      <td class="num">${b.modeled}</td>
      <td class="num">${b.fold_error}</td>
      <td>${esc(b.direction)}</td>
      <td>${statusPill(b.status==="PASS_2FOLD","PASS 2x","DISCREPANCY")}</td>
    </tr>`).join("");
  let ledgerRows = [...sfe.hypothesis_ledger.records];
  function renderLedger() {
    document.getElementById("sfe-ledger-body").innerHTML = ledgerRows.map(h => `
      <tr>
        <td class="mono">${esc(h.hypothesis_id)}</td>
        <td><span class="pill ${h.status==='FALSIFIED'?'bad':(h.status==='INCONCLUSIVE'?'warn':'accent')}">${esc(h.status)}</span></td>
        <td>${esc(h.statement)}</td>
        <td style="font-size:11.5px;">${esc(h.evidence_observed)}</td>
        <td class="muted" style="font-size:11px;">${esc(h.root_cause_or_lesson)}</td>
      </tr>`).join("");
  }
  document.getElementById("tab-sfe").innerHTML = `
    <div class="callout bad"><strong>SFE Verdict:</strong> ${esc(sfe.sfe_verdict)}</div>
    <div class="grid g2" style="margin-bottom:12px;">
      <div class="card">
        <h2>Adversarial Contradiction Probes (Trying to Break ONCOVEX-X2)</h2>
        <div class="table-wrap"><table><tr><th>Probe</th><th class="num">Dose</th><th>Result</th><th>Triggered Failure Modes</th></tr>${probeRows}</table></div>
      </div>
      <div class="card">
        <h2>Benchmark Discrepancy Check (2-Fold Gate)</h2>
        <div class="table-wrap"><table><tr><th>Metric</th><th class="num">Observed</th><th class="num">Modeled</th><th class="num">FE</th><th>Dir</th><th>Status</th></tr>${discRows}</table></div>
      </div>
    </div>
    <div class="card" style="margin-bottom:12px;">
      <h2>Top Unverified Assumption Drivers (Risk = |Sensitivity| &times; Evidence Weakness)</h2>
      <div class="table-wrap"><table><tr><th>ID</th><th>Parameter</th><th>Evidence Class</th><th class="num">|Sens|</th><th class="num">Weakness</th><th class="num">Risk</th></tr>${drvRows}</table></div>
    </div>
    <div class="card">
      <h2>Failed Hypothesis Registry (Permanent Audit Ledger)</h2>
      <div class="table-wrap"><table><thead><tr><th>ID</th><th>Status</th><th>Hypothesis Statement</th><th>Observed Evidence</th><th>Lesson / Root Cause</th></tr></thead><tbody id="sfe-ledger-body"></tbody></table></div>
      <h3>Document New Hypothesis (Local Session)</h3>
      <div class="ctrl-row">
        <input type="text" id="hyp-stmt" placeholder="Hypothesis statement..." style="flex:2;min-width:200px;"/>
        <select id="hyp-status"><option>FALSIFIED</option><option>INCONCLUSIVE</option><option>UNTESTED</option></select>
        <input type="text" id="hyp-ev" placeholder="Evidence observed..." style="flex:2;min-width:180px;"/>
        <button class="btn" id="hyp-add-btn" type="button">Append to Ledger</button>
      </div>
    </div>`;
  renderLedger();
  document.getElementById("hyp-add-btn").addEventListener("click", () => {
    const st = document.getElementById("hyp-stmt").value.trim();
    if (!st) return;
    ledgerRows.push({
      hypothesis_id: `HYP-${String(ledgerRows.length+1).padStart(3,"0")}`,
      status: document.getElementById("hyp-status").value,
      statement: st,
      evidence_observed: document.getElementById("hyp-ev").value.trim() || "Recorded in browser session",
      root_cause_or_lesson: "User-logged hypothesis entry (not persisted to git).",
    });
    document.getElementById("hyp-stmt").value = "";
    document.getElementById("hyp-ev").value = "";
    renderLedger();
  });

  // ---------------- 9. EVIDENCE REGISTRY ----------------
  const allEv = R.evidence_registry.entries;
  const evCats = [...new Set(allEv.map(e => e.evidence_category))];
  const evMods = [...new Set(allEv.map(e => e.module))];
  document.getElementById("tab-evidence").innerHTML = `
    <div class="callout">${esc(evSum.note)}</div>
    <div class="card">
      <h2>Searchable Scientific Evidence Registry (${evSum.total_parameters} Parameters)</h2>
      <div class="ctrl-row">
        <input type="text" id="ev-q" placeholder="Search parameter, source, formula..." style="min-width:240px;"/>
        <select id="ev-cat"><option value="">All Evidence Categories</option>${evCats.map(c => `<option value="${c}">${c}</option>`).join("")}</select>
        <select id="ev-mod"><option value="">All Modules</option>${evMods.map(m => `<option value="${m}">${m}</option>`).join("")}</select>
        <span id="ev-count" class="mono muted"></span>
      </div>
      <div class="table-wrap" style="max-height:520px;overflow-y:auto;">
        <table>
          <thead><tr><th>ID / Name</th><th>Module</th><th class="num">Value (Units)</th><th class="num">Uncertainty</th><th>Evidence Category</th><th>Status</th><th>Source &amp; Definition</th></tr></thead>
          <tbody id="ev-tbody"></tbody>
        </table>
      </div>
    </div>`;
  function renderEv() {
    const q = document.getElementById("ev-q").value.toLowerCase();
    const cat = document.getElementById("ev-cat").value;
    const mod = document.getElementById("ev-mod").value;
    const filt = allEv.filter(e =>
      (!cat || e.evidence_category === cat) &&
      (!mod || e.module === mod) &&
      (!q || JSON.stringify(e).toLowerCase().includes(q))
    );
    document.getElementById("ev-count").textContent = `Showing ${filt.length} / ${allEv.length}`;
    document.getElementById("ev-tbody").innerHTML = filt.map(e => {
      const cls = e.evidence_category.includes("measured")||e.evidence_category.includes("observed") ? "ok" :
                  (e.evidence_category.includes("literature") ? "accent" : (e.evidence_category==="assumed"?"bad":"warn"));
      return `<tr>
        <td><strong class="mono">${esc(e.parameter_id)}</strong><br/><span>${esc(e.parameter_name)}</span></td>
        <td class="mono" style="font-size:11px;">${esc(e.module)}</td>
        <td class="num">${e.numerical_value} ${esc(e.units)}</td>
        <td class="num">[${e.uncertainty_low}, ${e.uncertainty_high}]<br/><span class="muted" style="font-size:10px;">${esc(e.uncertainty_distribution)}</span></td>
        <td><span class="pill ${cls}">${esc(e.evidence_category)}</span></td>
        <td><span class="pill">${esc(e.validation_status)}</span></td>
        <td style="font-size:11px;"><div>${esc(e.scientific_source)}</div><div class="mono muted">${esc(e.mathematical_definition)}</div></td>
      </tr>`;
    }).join("");
  }
  ["ev-q","ev-cat","ev-mod"].forEach(id => document.getElementById(id).addEventListener("input", renderEv));
  renderEv();

  // ---------------- 10. INDEPENDENT VALIDATION ----------------
  const tierCard = (t, tone, body) => `
    <div class="card">
      <h2>${esc(t.tier)} <span class="pill ${tone}">${esc(t.status)} (${t.passed}/${t.total})</span></h2>
      ${body}
    </div>`;
  const listChecks = (arr) => `<div class="table-wrap"><table><tr><th>Check</th><th>Result</th><th>Detail</th></tr>${
    arr.map(c => `<tr><td class="mono">${esc(c.check)}</td><td>${statusPill(c.passed)}</td><td class="mono" style="font-size:11px;">${esc(c.detail)}</td></tr>`).join("")
  }</table></div>`;
  document.getElementById("tab-validation").innerHTML = `
    <div class="grid g3" style="margin-bottom:12px;">
      <div class="kpi"><div class="kpi-label">A. Computational Verification</div><div class="kpi-val ok-t">${VAL.tier_A_computational.passed}/${VAL.tier_A_computational.total}</div><div class="kpi-sub">${esc(VAL.tier_A_computational.status)}</div></div>
      <div class="kpi"><div class="kpi-label">B. Biological Validation</div><div class="kpi-val warn-t">${VAL.tier_B_biological.passed}/${VAL.tier_B_biological.total}</div><div class="kpi-sub">${esc(VAL.tier_B_biological.status)}</div></div>
      <div class="kpi"><div class="kpi-label">C. Experimental Validation</div><div class="kpi-val bad-t">${VAL.tier_C_experimental.passed}/${VAL.tier_C_experimental.total}</div><div class="kpi-sub">${esc(VAL.tier_C_experimental.status)}</div></div>
    </div>
    <div class="grid g2" style="margin-bottom:12px;">
      ${tierCard(VAL.tier_A_computational, "ok", listChecks(VAL.tier_A_computational.checks))}
      ${tierCard(VAL.tier_B_biological, "warn", `<p class="muted" style="font-size:11.5px;margin-top:0;">${esc(VAL.tier_B_biological.caveat)}</p>` + listChecks(VAL.tier_B_biological.checks))}
    </div>
    ${tierCard(VAL.tier_C_experimental, "bad", `
      <div class="callout bad">${esc(VAL.tier_C_experimental.message)}</div>
      <div class="table-wrap"><table><tr><th>ID</th><th>Required Independent Validation Study</th><th>Status</th></tr>
      ${VAL.tier_C_experimental.pending_requirements.map(p => `<tr><td class="mono">${esc(p.id)}</td><td>${esc(p.name)}</td><td><span class="pill bad">${esc(p.status)}</span></td></tr>`).join("")}
      </table></div>`)}`;

  // ---------------- 11. AI RESEARCH ASSISTANT ----------------
  const aiSamples = R.assistant_samples;
  function renderAiMsg(r) {
    const sec = (title, items, cls) => items && items.length ? `
      <div style="margin-top:6px;"><span class="pill ${cls}">${title}</span>
      <ul>${items.map(it => `<li>${typeof it === "string" ? esc(it) : `<strong>${esc(it.id)}:</strong> ${esc(it.hypothesis)} <span class="muted">(Falsify: ${esc(it.falsification_criterion)})</span>`}</li>`).join("")}</ul></div>` : "";
    return `<div class="ai-msg">
      <div style="display:flex;justify-content:space-between;gap:8px;"><strong>Query: ${esc(r.query)}</strong><span class="pill info">${esc(r.mode)}</span></div>
      ${sec("ESTABLISHED EVIDENCE", r.established_evidence, "ok")}
      ${sec("MODEL OUTPUT + UNCERTAINTY", r.model_output_with_uncertainty, "accent")}
      ${sec("SPECULATION / HYPOTHESIS", r.speculation_or_hypothesis, "warn")}
      ${sec("MISSING VALIDATION", r.missing_validation, "bad")}
      ${sec("VERIFIED CITATIONS", r.citations_used, "info")}
    </div>`;
  }
  function runLocalQuery(q) {
    const ql = q.toLowerCase();
    let res;
    if (ql.includes("assum") || ql.includes("weak") || ql.includes("gap")) res = aiSamples.assumptions;
    else if (ql.includes("lit") || ql.includes("paper") || ql.includes("checkmate") || ql.includes("cit")) res = aiSamples.literature;
    else if (ql.includes("hypo") || ql.includes("next") || ql.includes("idea")) res = aiSamples.hypotheses;
    else if (ql.includes("evol") || ql.includes("clone") || ql.includes("adapt")) {
      res = {
        query: q, mode: "GROUNDED_LOCAL_KNOWLEDGE_ENGINE",
        established_evidence: [],
        model_output_with_uncertainty: [`4-clone ODE (S, P, R_acq, R_pre): continuous final R%=${(evo.summary.continuous.final_resistant_fraction*100).toFixed(1)}% vs adaptive=${(evo.summary.adaptive.final_resistant_fraction*100).toFixed(1)}%.`],
        speculation_or_hypothesis: ["Adaptive dosing only outperforms continuous therapy if resistant clones incur a growth fitness cost."],
        missing_validation: evo.assumptions.slice(0,3),
        citations_used: [],
      };
    } else res = aiSamples.overview;
    const log = document.getElementById("ai-log");
    log.insertAdjacentHTML("afterbegin", renderAiMsg({ ...res, query: q }));
  }
  document.getElementById("tab-assistant").innerHTML = `
    <div class="callout">Grounded offline research assistant backed strictly by local ONCOVEX-8 artifacts (<code>results/clinical_benchmarks.json</code> &amp; Evidence Registry). Never fabricates publications, DOIs, or experimental results.</div>
    <div class="card">
      <h2>Ask the Grounded Research Assistant</h2>
      <div class="ctrl-row">
        <input type="text" id="ai-input" placeholder="Ask about assumptions, evolution, literature, or hypotheses..." style="flex:1;min-width:260px;"/>
        <button class="btn primary" id="ai-send" type="button">Ask</button>
      </div>
      <div style="display:flex;flex-wrap:wrap;gap:6px;margin-bottom:10px;">
        <button class="btn" data-q="Explain ONCOVEX-8 model" type="button">Explain Model</button>
        <button class="btn" data-q="What are the unsupported assumptions?" type="button">Unsupported Assumptions</button>
        <button class="btn" data-q="Summarize CheckMate literature benchmark" type="button">Literature Summary</button>
        <button class="btn" data-q="Generate testable hypotheses" type="button">Generate Hypotheses</button>
        <button class="btn" data-q="Explain tumour evolution & adaptive dosing" type="button">Evolution Analysis</button>
      </div>
      <div class="ai-log" id="ai-log">${renderAiMsg(aiSamples.assumptions)}${renderAiMsg(aiSamples.overview)}</div>
    </div>`;
  document.getElementById("ai-send").addEventListener("click", () => {
    const inp = document.getElementById("ai-input");
    if (inp.value.trim()) { runLocalQuery(inp.value.trim()); inp.value = ""; }
  });
  document.querySelectorAll("#tab-assistant [data-q]").forEach(b => b.addEventListener("click", () => runLocalQuery(b.dataset.q)));

  // ---------------- 12. V8.1 SCIENTIFIC AUDIT & MULTISCALE SPATIAL ----------------
  const A = JSON.parse(document.getElementById("oncovex8-audit-data").textContent);
  const mg = A.math_10_gate_audit;
  const idf = A.parameter_identifiability;
  const rh = A.real_human_benchmark_audit;
  const s3 = A.spatial_3shell_tumour;
  const ml = A.multi_lesion_patient;
  const st = A.stochastic_extinction_rescue;
  const gateRows = mg.gates.map(g => {
    const cls = g.status === "PASS" ? "ok" : (g.status.includes("LEAK") ? "bad" : "warn");
    return `<tr><td class="mono">${esc(g.gate)}</td><td><span class="pill ${cls}">${esc(g.status)}</span></td><td class="mono" style="font-size:11px;">${esc(g.value)}</td></tr>`;
  }).join("");
  const rhRows = rh.comparisons.map(c => {
    const cls = c.classification.includes("OUTSIDE") || c.classification.includes("OVERPREDICTED") ? "bad" :
                (c.classification.includes("CIRCULAR") || c.classification.includes("CALIBRATED") || c.classification.includes("INDICATION") ? "warn" : "accent");
    return `<tr><td>${esc(c.metric)}</td><td class="num">${c.observed_human}</td><td class="num">${c.model_value}</td><td class="num">${c.fold_error}&times;</td><td><span class="pill ${cls}">${esc(c.classification)}</span></td><td class="muted" style="font-size:11px;">${esc(c.note)}</td></tr>`;
  }).join("");
  const lesRows = ml.lesions.map(l => `<tr><td style="font-weight:600;">${esc(l.lesion)}</td><td class="num">${l.d0_cm} &rarr; ${l.d_end_cm} cm</td><td class="num">${l.dd_pct}%</td><td class="num">${l.resistant_plus_escape_pct}%</td><td><span class="pill ${l.lesion_status==='SHRINKING_PR'?'ok':'warn'}">${esc(l.lesion_status)}</span></td></tr>`).join("");
  document.getElementById("tab-audit81").innerHTML = `
    <div class="callout bad"><strong>First-Principles Peer-Review Audit (v8.1):</strong> Directly confronts 4 critiques — incorrect math assumptions, unvalidated parameters, oversimplified tumour biology, and overstated conclusions. Zero spin.</div>
    <div class="grid g4" style="margin-bottom:12px;">
      <div class="kpi"><div class="kpi-label">10-Gate Math Audit</div><div class="kpi-val warn-t">${mg.n_strict_pass} / ${mg.n_gates}</div><div class="kpi-sub">${mg.n_flagged_or_caveated} flagged/caveated (Drug B leak!)</div></div>
      <div class="kpi"><div class="kpi-label">FIM/SVD Identifiability</div><div class="kpi-val bad-t">${idf.effective_rank} / ${idf.n_parameters_tested}</div><div class="kpi-sub">Nullspace dim = ${idf.nullspace_dimension} (fu_A norm=0)</div></div>
      <div class="kpi"><div class="kpi-label">Blind Human Out-of-Sample</div><div class="kpi-val bad-t">${rh.independent_out_of_sample_validated_count} / ${rh.total_comparisons}</div><div class="kpi-sub">Separates circular anchors vs real tests</div></div>
      <div class="kpi"><div class="kpi-label">Stochastic Rare-R (N=${st.n_trajectories})</div><div class="kpi-val">${st.median_final_R_cells} cells</div><div class="kpi-sub">p90=${st.p90_final_R_cells} · cure=${st.true_extinction_cure_pct}%</div></div>
    </div>
    <div class="grid g2" style="margin-bottom:12px;">
      <div class="card">
        <h2>10-Gate Mathematical Audit (No Clamping Tricks)</h2>
        <div class="table-wrap"><table><tr><th>Gate</th><th>Status</th><th>Measured Value</th></tr>${gateRows}</table></div>
      </div>
      <div class="card">
        <h2>Multiscale 3-Shell Radial Diffusion-Reaction Tumour (180 d)</h2>
        ${lineChart([
          { label: "Viable Rim (cm³)", data: s3.rim_cm3, color: "#38bdf8" },
          { label: "Hypoxic Mantle (cm³)", data: s3.mantle_cm3, color: "#f59e0b" },
          { label: "Necrotic Core (cm³)", data: s3.necrotic_cm3, color: "#94a3b8" },
          { label: "Total Volume (cm³)", data: s3.total_cm3, color: "#10b981", dash: "4,3" },
        ], s3.timeseries_sample_days, { ymin: 0 })}
        <p class="muted" style="font-size:11px;margin:6px 0 0;">End state: Rim ${s3.end_viable_rim_cm3} · Mantle ${s3.end_hypoxic_mantle_cm3} · Necrotic ${s3.end_necrotic_core_cm3} cm³ · MDSC ${s3.end_mdsc_rel}&times; · CAF ${s3.end_caf_rel}&times; · R+Esc ${(s3.end_resistant_plus_escape_frac*100).toFixed(1)}%</p>
      </div>
    </div>
    <div class="card" style="margin-bottom:12px;">
      <h2>Real-Human Clinical Benchmark Audit (Separating Circular Anchors vs Mismatches)</h2>
      <div class="table-wrap"><table><tr><th>Metric</th><th class="num">Real Human</th><th class="num">Model</th><th class="num">FE</th><th>Classification</th><th>Honest Note</th></tr>${rhRows}</table></div>
    </div>
    <div class="grid g2">
      <div class="card">
        <h2>4-Lesion Heterogeneous Virtual Human (SoD &Delta;D=${ml.patient_level_sum_of_diameters_dd_pct}%)</h2>
        <div class="table-wrap"><table><tr><th>Lesion</th><th class="num">Diameter</th><th class="num">&Delta;D</th><th class="num">R+Esc</th><th>Status</th></tr>${lesRows}</table></div>
      </div>
      <div class="card">
        <h2>Exact Structural Degeneracies (FIM / SVD)</h2>
        <div class="mono" style="font-size:11px;margin-bottom:6px;">Singular values: [${idf.singular_values.join(", ")}]</div>
        <ul style="margin:4px 0 0 18px;padding:0;font-size:12px;">
          ${idf.exact_structural_degeneracies.map(d => `<li style="margin-bottom:5px;">${esc(d)}</li>`).join("")}
        </ul>
      </div>
    </div>`;

  // ---------------- 13. V8.2 CONSERVED DRUG B, R_BP, SBML, LOSO-CV & SOBOL ----------------
  const V82 = JSON.parse(document.getElementById("oncovex8-v82-data").textContent);
  const cb = V82.conserved_biologic_closure;
  const rbp = V82.rbp_pk_sensitivity;
  const rdi = V82.dose_reduction_rdi_trial;
  const cv = V82.loso_cv_ddi;
  const sob = V82.sobol_saltelli_variance_indices;
  const sobRows = sob.indices.map(r => `
    <tr>
      <td class="mono">${esc(r.parameter)}</td>
      <td class="num">[${r.range[0]}, ${r.range[1]}]</td>
      <td class="num">${r.S1_first_order.toFixed(4)}</td>
      <td class="num">${r.ST_total_order.toFixed(4)}</td>
      <td class="num">${r.interaction_ST_minus_S1.toFixed(4)}</td>
      <td><div class="bar-track"><div class="bar-fill" style="width:${(r.ST_total_order*100).toFixed(1)}%"></div></div></td>
    </tr>`).join("");
  const cvRows = cv.per_study.map(s => `
    <tr>
      <td class="mono">${esc(s.held_out_study)}</td>
      <td class="num">${s.obs_aucr}</td>
      <td class="num">${s.pred_null}</td>
      <td class="num">${s.pred_1param_fm3A4} (fm=${s.fit_fm3A4})</td>
      <td class="num">${s.pred_2param_fm_egut}</td>
    </tr>`).join("");
  const rbpRows = rbp.rows.map(r => `
    <tr><td class="num">${r.R_bp}</td><td class="num">${r.fu_blood}</td><td class="num">${r.E_hepatic}</td><td class="num">${r.F_hepatic}</td><td class="num">${r.CL_plasma_L_h}</td><td class="num">${r.AUC_plasma_ng_mL_h}</td><td class="num">${r.Cu_avg_nM}</td></tr>`).join("");
  const wilRows = Object.entries(V82.wilson_95ci_rates).map(([k, w]) => `
    <tr><td class="mono">${esc(k)}</td><td class="num">${w.k} / ${w.n}</td><td class="num">${w.rate_pct}%</td><td class="num">[${w.ci95_low_pct}%, ${w.ci95_high_pct}%]</td></tr>`).join("");
  document.getElementById("tab-v82").innerHTML = `
    <div class="grid g4" style="margin-bottom:12px;">
      <div class="kpi"><div class="kpi-label">Conserved Drug B Mass Drift</div><div class="kpi-val ok-t">${cb.rel_mass_drift.toExponential(2)}</div><div class="kpi-sub">vs v3.3 -1.76e-4 (${(cb.improvement_factor/1e9).toFixed(0)}B&times; tighter!)</div></div>
      <div class="kpi"><div class="kpi-label">LOSO-CV DDI Error (k=2)</div><div class="kpi-val ok-t">${cv.complex_k2_fm_egut_err}</div><div class="kpi-sub">k0=${cv.null_model_k0_err} · k1=${cv.parsimonious_k1_fm3A4_err}</div></div>
      <div class="kpi"><div class="kpi-label">CheckMate-9ER RDI Sim</div><div class="kpi-val">${rdi.mean_relative_dose_intensity_pct}%</div><div class="kpi-sub">Median 1st reduction: ${rdi.simulated_median_first_reduction_day} d</div></div>
      <div class="kpi"><div class="kpi-label">SBML L3V2 Export</div><div class="kpi-val ok-t">VALID XML</div><div class="kpi-sub">${V82.sbml_export.n_species} species · ${V82.sbml_export.n_reactions} rxns · PEtab TSVs</div></div>
    </div>
    <div class="grid g2" style="margin-bottom:12px;">
      <div class="card">
        <h2>Saltelli / Jansen Variance-Based Sobol Indices (${sob.total_evaluations.toLocaleString()} evals)</h2>
        <div class="table-wrap"><table><tr><th>Parameter</th><th class="num">Range</th><th class="num">S1</th><th class="num">ST</th><th class="num">ST&minus;S1</th><th>Share</th></tr>${sobRows}</table></div>
        <p class="muted" style="font-size:11px;margin:6px 0 0;">${esc(sob.note)} Output mean AUCR=${sob.output_mean}&times; (95% CI: ${sob.output_95ci[0]}&ndash;${sob.output_95ci[1]}&times;).</p>
      </div>
      <div class="card">
        <h2>Real-Molecule LOSO-CV (FDA NDA 203756 Cabozantinib DDI)</h2>
        <div class="table-wrap"><table><tr><th>Held-Out Study</th><th class="num">Obs</th><th class="num">Null (k=0)</th><th class="num">1-Param (k=1)</th><th class="num">2-Param (k=2)</th></tr>${cvRows}</table></div>
        <p class="muted" style="font-size:11px;margin:6px 0 0;">Adding gut CYP3A4 first-pass (k=2) cut held-out log-AUCR error from ${cv.parsimonious_k1_fm3A4_err} &rarr; ${cv.complex_k2_fm_egut_err}.</p>
      </div>
    </div>
    <div class="grid g2" style="margin-bottom:12px;">
      <div class="card">
        <h2>Explicit Blood-to-Plasma Ratio (R<sub>bp</sub>) Sensitivity (Cabozantinib fu=0.01)</h2>
        <div class="table-wrap"><table><tr><th class="num">R_bp</th><th class="num">fu_b</th><th class="num">E_H</th><th class="num">F_H</th><th class="num">CL_p</th><th class="num">AUC</th><th class="num">Cu_avg</th></tr>${rbpRows}</table></div>
      </div>
      <div class="card">
        <h2>Exact Wilson 95% Binomial CIs (No Naked Percentages)</h2>
        <div class="table-wrap"><table><tr><th>Metric</th><th class="num">k / n</th><th class="num">Rate</th><th class="num">Wilson 95% CI</th></tr>${wilRows}</table></div>
        <h3>Interactive Wilson 95% CI Calculator</h3>
        <div class="ctrl-row" style="margin-bottom:0;">
          <label class="field">Events (k)<input type="number" id="wil-k" value="1" min="0" style="width:70px;"/></label>
          <label class="field">Total (n)<input type="number" id="wil-n" value="40" min="1" style="width:70px;"/></label>
          <div id="wil-out" class="kpi" style="min-width:220px;padding:6px 10px;"></div>
        </div>
      </div>
    </div>
    <div class="callout ok"><strong>Open Researcher Interoperability:</strong> Exported standard <code>exports/oncovex8_conserved.xml</code> (SBML Level 3 Version 2) and <code>exports/petab/{parameters,observables,conditions}.tsv</code> for COPASI, Tellurium, MATLAB SimBiology &amp; PySB. Install cleanly via <code>pip install -e .</code> (<code>pyproject.toml</code>).</div>`;
  function updateWilson() {
    const n = Math.max(1, parseInt(document.getElementById("wil-n").value, 10) || 1);
    const k = Math.max(0, Math.min(n, parseInt(document.getElementById("wil-k").value, 10) || 0));
    const z = 1.959963984540054, p = k / n, denom = 1 + z*z/n;
    const ctr = (p + z*z/(2*n)) / denom;
    const half = (z/denom) * Math.sqrt((p*(1-p) + z*z/(4*n)) / n);
    document.getElementById("wil-out").innerHTML = `<div class="kpi-label">Wilson 95% CI (${k}/${n})</div><div class="mono" style="font-weight:700;">${(p*100).toFixed(1)}% [${Math.max(0,(ctr-half)*100).toFixed(1)}%, ${Math.min(100,(ctr+half)*100).toFixed(1)}%]</div>`;
  }
  ["wil-k","wil-n"].forEach(id => document.getElementById(id).addEventListener("input", updateWilson));
  updateWilson();

  // ---------------- 14. V8.3 ZERO-LEAK 66-STATE 12-ORGAN WHOLE-BODY ENGINE ----------------
  const V83 = JSON.parse(document.getElementById("oncovex8-v83-data").textContent);
  const g83 = V83.verification_10_gates_v83;
  const sc83 = V83.scenarios_12_organ;
  const sLeg = sc83.legacy_healthy_1x, sX = sc83.oncovex_x_healthy_1x, sX2 = sc83.oncovex_x2_healthy_1x, sILD = sc83.oncovex_x2_ild_1x, sOD = sc83.oncovex_x2_5x_overdose;
  const g83Rows = g83.gates.map(g => `<tr><td class="mono">${esc(g.gate)}</td><td>${statusPill(g.status==="PASS","PASS","FAIL")}</td><td class="mono" style="font-size:11px;">${esc(g.value)}</td></tr>`).join("");
  const org12Rows = [
    ["1. Liver: ALT (U/L)", sLeg.organs_12.liver.peak_ALT, sX.organs_12.liver.peak_ALT, sX2.organs_12.liver.peak_ALT, sILD.organs_12.liver.peak_ALT, sOD.organs_12.liver.peak_ALT, "≥200"],
    ["1. Liver: Bilirubin (mg/dL)", sLeg.organs_12.liver.peak_BILI, sX.organs_12.liver.peak_BILI, sX2.organs_12.liver.peak_BILI, sILD.organs_12.liver.peak_BILI, sOD.organs_12.liver.peak_BILI, "≥2.4 (Hy's)"],
    ["2. Kidneys: KIM-1 / eGFR", `${sLeg.organs_12.kidneys.peak_KIM1} / ${sLeg.organs_12.kidneys.min_eGFR}`, `${sX.organs_12.kidneys.peak_KIM1} / ${sX.organs_12.kidneys.min_eGFR}`, `${sX2.organs_12.kidneys.peak_KIM1} / ${sX2.organs_12.kidneys.min_eGFR}`, `${sILD.organs_12.kidneys.peak_KIM1} / ${sILD.organs_12.kidneys.min_eGFR}`, `${sOD.organs_12.kidneys.peak_KIM1} / ${sOD.organs_12.kidneys.min_eGFR}`, "KIM1≥3"],
    ["3. Lungs: PNEU idx", sLeg.organs_12.lungs.peak_PNEU, sX.organs_12.lungs.peak_PNEU, sX2.organs_12.lungs.peak_PNEU, sILD.organs_12.lungs.peak_PNEU, sOD.organs_12.lungs.peak_PNEU, "≥2.2"],
    ["4. Heart: SBP / dQTcF", `${sLeg.organs_12.heart.peak_SBP} / +${sLeg.organs_12.heart.peak_dQTcF}`, `${sX.organs_12.heart.peak_SBP} / +${sX.organs_12.heart.peak_dQTcF}`, `${sX2.organs_12.heart.peak_SBP} / +${sX2.organs_12.heart.peak_dQTcF}`, `${sILD.organs_12.heart.peak_SBP} / +${sILD.organs_12.heart.peak_dQTcF}`, `${sOD.organs_12.heart.peak_SBP} / +${sOD.organs_12.heart.peak_dQTcF}`, "160 / 20ms"],
    ["5. Marrow: ANC / PLT / HGB", `${sLeg.organs_12.bone_marrow.nadir_ANC}/${sLeg.organs_12.bone_marrow.nadir_PLT}/${sLeg.organs_12.bone_marrow.nadir_HGB}`, `${sX.organs_12.bone_marrow.nadir_ANC}/${sX.organs_12.bone_marrow.nadir_PLT}/${sX.organs_12.bone_marrow.nadir_HGB}`, `${sX2.organs_12.bone_marrow.nadir_ANC}/${sX2.organs_12.bone_marrow.nadir_PLT}/${sX2.organs_12.bone_marrow.nadir_HGB}`, `${sILD.organs_12.bone_marrow.nadir_ANC}/${sILD.organs_12.bone_marrow.nadir_PLT}/${sILD.organs_12.bone_marrow.nadir_HGB}`, `${sOD.organs_12.bone_marrow.nadir_ANC}/${sOD.organs_12.bone_marrow.nadir_PLT}/${sOD.organs_12.bone_marrow.nadir_HGB}`, "<1/50/8"],
    ["6. GI: Diarrhea/Colitis idx", sLeg.organs_12.gastrointestinal.peak_GI_TOX, sX.organs_12.gastrointestinal.peak_GI_TOX, sX2.organs_12.gastrointestinal.peak_GI_TOX, sILD.organs_12.gastrointestinal.peak_GI_TOX, sOD.organs_12.gastrointestinal.peak_GI_TOX, "≥2.5"],
    ["7. CNS: Neurotoxicity idx", sLeg.organs_12.cns.peak_CNS_TOX, sX.organs_12.cns.peak_CNS_TOX, sX2.organs_12.cns.peak_CNS_TOX, sILD.organs_12.cns.peak_CNS_TOX, sOD.organs_12.cns.peak_CNS_TOX, "≥2.2"],
    ["8. Thyroid: TSH / fT4", `${sLeg.organs_12.thyroid.peak_TSH} / ${sLeg.organs_12.thyroid.nadir_fT4}`, `${sX.organs_12.thyroid.peak_TSH} / ${sX.organs_12.thyroid.nadir_fT4}`, `${sX2.organs_12.thyroid.peak_TSH} / ${sX2.organs_12.thyroid.nadir_fT4}`, `${sILD.organs_12.thyroid.peak_TSH} / ${sILD.organs_12.thyroid.nadir_fT4}`, `${sOD.organs_12.thyroid.peak_TSH} / ${sOD.organs_12.thyroid.nadir_fT4}`, "TSH≥10|fT4<10"],
    ["9. Skin: PPE / Rash idx", sLeg.organs_12.skin.peak_PPE, sX.organs_12.skin.peak_PPE, sX2.organs_12.skin.peak_PPE, sILD.organs_12.skin.peak_PPE, sOD.organs_12.skin.peak_PPE, "≥2.5"],
    ["10. Pancreas: Lipase (×ULN)", sLeg.organs_12.pancreas.peak_LIP, sX.organs_12.pancreas.peak_LIP, sX2.organs_12.pancreas.peak_LIP, sILD.organs_12.pancreas.peak_LIP, sOD.organs_12.pancreas.peak_LIP, "≥3.0"],
    ["11. Adrenal: Cortisol (rel)", sLeg.organs_12.adrenal.nadir_CORT, sX.organs_12.adrenal.nadir_CORT, sX2.organs_12.adrenal.nadir_CORT, sILD.organs_12.adrenal.nadir_CORT, sOD.organs_12.adrenal.nadir_CORT, "<0.55"],
    ["12. Muscle: CK (×ULN)", sLeg.organs_12.skeletal_muscle.peak_CK, sX.organs_12.skeletal_muscle.peak_CK, sX2.organs_12.skeletal_muscle.peak_CK, sILD.organs_12.skeletal_muscle.peak_CK, sOD.organs_12.skeletal_muscle.peak_CK, "≥5.0"],
  ].map(r => `<tr><td style="font-weight:600;">${r[0]}</td><td class="num">${r[1]}</td><td class="num">${r[2]}</td><td class="num">${r[3]}</td><td class="num">${r[4]}</td><td class="num bad-t">${r[5]}</td><td class="mono muted">${r[6]}</td></tr>`).join("");
  document.getElementById("tab-v83").innerHTML = `
    <div class="callout ok"><strong>Gate 3 (G03) FIXED Directly Inside Full Coupled Engine:</strong> Drug B mass-balance drift dropped from <code>-1.763e-04 (-0.0176%)</code> in v8.1 to <code>${g83.drug_b_drift_72h.toExponential(3)}</code> in v8.3 — zero leak with explicit linear, PD-1, and CTLA-4 sinks + two-pore lymphatic return!</div>
    <div class="grid g4" style="margin-bottom:12px;">
      <div class="kpi"><div class="kpi-label">Active ODE States (12 Organs)</div><div class="kpi-val ok-t">${g83.active_states} / ${g83.n_states}</div><div class="kpi-sub">Upgraded from 56 (7 organs)</div></div>
      <div class="kpi"><div class="kpi-label">10-Gate Math Audit (v8.3)</div><div class="kpi-val ok-t">${g83.n_pass} / ${g83.n_gates} PASS</div><div class="kpi-sub">Drug A ${g83.drug_a_drift_72h.toExponential(2)} · B ${g83.drug_b_drift_72h.toExponential(2)}</div></div>
      <div class="kpi"><div class="kpi-label">5&times; OD Organ Flags</div><div class="kpi-val bad-t">${sOD.n_organ_flags} / 12</div><div class="kpi-sub">Hy's Law: ${sOD.hys_law_dili_flag ? 'TRIGGERED' : 'NO'} (BILI ${sOD.peak_BILI})</div></div>
      <div class="kpi"><div class="kpi-label">1&times; OX-X2 Organ Flags</div><div class="kpi-val ok-t">${sX2.n_organ_flags} / 12</div><div class="kpi-sub">BILI ${sX2.peak_BILI} · driftB ${sX2.drug_b_drift.toExponential(2)}</div></div>
    </div>
    <div class="grid g2" style="margin-bottom:12px;">
      <div class="card">
        <h2>10-Gate Verification (Full Coupled 66-State Engine)</h2>
        <div class="table-wrap"><table><tr><th>Gate</th><th>Status</th><th>Measured Value</th></tr>${g83Rows}</table></div>
      </div>
      <div class="card">
        <h2>New Organs 168-Day Curves (OX-X2 5&times; Overdose Stress)</h2>
        ${lineChart([
          { label: "Bilirubin (mg/dL, Hy's Law)", data: sOD.timeseries.BILI, color: "#ef4444" },
          { label: "Thyroid TSH (mIU/L)", data: sOD.timeseries.TSH, color: "#38bdf8" },
          { label: "Skin PPE idx", data: sOD.timeseries.PPE, color: "#f59e0b" },
          { label: "Pancreas Lipase (×ULN)", data: sOD.timeseries.LIP, color: "#a855f7" },
          { label: "Muscle CK (×ULN)", data: sOD.timeseries.CK, color: "#10b981" },
        ], sOD.timeseries.day, { refLine: 2.4, refLabel: "Hy's Law BILI 2×ULN", ymin: 0 })}
      </div>
    </div>
    <div class="card">
      <h2>12-Organ Whole-Body Safety Matrix (v8.3 Zero-Leak Engine)</h2>
      <p class="muted" style="font-size:11.5px;margin-top:0;">${esc(V83.disclaimer)}</p>
      <div class="table-wrap"><table>
        <tr><th>Organ Endpoint</th><th class="num">Legacy 1&times;</th><th class="num">OX-X 1&times;</th><th class="num">OX-X2 1&times;</th><th class="num">OX-X2 ILD</th><th class="num">OX-X2 5&times; OD</th><th>Gate</th></tr>
        ${org12Rows}
      </table></div>
    </div>`;

  // ---------------- 15. V8.4 POWERED COHORTS, HTN AUDIT, COUPLED SPATIAL & PROFILE LIKELIHOOD ----------------
  const V84 = JSON.parse(document.getElementById("oncovex8-v84-data").textContent);
  const nn = V84.normal_nsclc_n40, cm = V84.comorbid_realworld_n16, ha = V84.htn_hyp005_audit, cs = V84.coupled_spatial_tumour, pl = V84.profile_likelihood;
  const fmtW = w => `${w.rate_pct}% [${w.ci95_low_pct}, ${w.ci95_high_pct}%]`;
  const cohRows = [
    ["ORR (RECIST ΔD ≤ -30%)", fmtW(nn.ORR), fmtW(cm.ORR), "55.7% (CM9ER aRCC)"],
    ["Liver: Gr 3+ ALT", fmtW(nn.Gr3_ALT), fmtW(cm.Gr3_ALT), "5.0% (CM9ER)"],
    ["Liver: Hy's Law DILI", fmtW(nn.Hys_Law), fmtW(cm.Hys_Law), "Rare"],
    ["Kidneys: AKI / KIM-1 ≥ 3", fmtW(nn.Gr3_AKI), fmtW(cm.Gr3_AKI), "Class monitor"],
    ["Lungs: Gr 3+ PNEU", fmtW(nn.Gr3_PNEU), fmtW(cm.Gr3_PNEU), "1.6% [0.5, 2.6%]"],
    ["Heart: Gr 3+ HTN (≥160)", fmtW(nn.Gr3_HTN), fmtW(cm.Gr3_HTN), "13.0% (CM9ER)"],
    ["Heart: ΔQTcF ≥ 20 ms", fmtW(nn.QTcF_20ms), fmtW(cm.QTcF_20ms), "NDA 203756 warn"],
    ["GI: Gr 3+ Diarrhea/Colitis", fmtW(nn.Gr3_GI), fmtW(cm.Gr3_GI), "7.0% (CM9ER)"],
    ["CNS: Neurotoxicity ≥ 2.2", fmtW(nn.Gr3_CNS), fmtW(cm.Gr3_CNS), "Assumed"],
    ["Thyroid: Overt Hypothyroid", fmtW(nn.Thyroid_overt), fmtW(cm.Thyroid_overt), "CM9ER ~34% any-gr"],
    ["Skin: PPE / Rash ≥ 2.5", fmtW(nn.Skin_PPE_Gr3), fmtW(cm.Skin_PPE_Gr3), "8.0% (CM9ER)"],
    ["Pancreas: Lipase ≥ 3×ULN", fmtW(nn.Pancreas_Lip_Gr3), fmtW(cm.Pancreas_Lip_Gr3), "Assumed"],
    ["Adrenal: Low Cortisol", fmtW(nn.Adrenal_Low), fmtW(cm.Adrenal_Low), "Assumed"],
    ["Muscle: CK ≥ 5×ULN", fmtW(nn.Muscle_CK_Gr3), fmtW(cm.Muscle_CK_Gr3), "Assumed"],
  ].map(r => `<tr><td style="font-weight:600;">${r[0]}</td><td class="num">${r[1]}</td><td class="num">${r[2]}</td><td class="muted" style="font-size:11px;">${r[3]}</td></tr>`).join("");
  const htnRows = ha.vascular_gain_sweep.map(s => `
    <tr><td class="num">${s.vascular_gain_mult}&times;</td><td class="num">${s.gr3_htn_k} / ${s.n}</td><td class="num">${s.gr3_htn_pct}%</td><td class="num">[${s.wilson_95ci[0]}, ${s.wilson_95ci[1]}]%</td><td class="num">${s.fold_error_vs_CM9ER}&times;</td><td>${statusPill(s.within_2fold,"PASS 2x","FLAG")}</td></tr>`).join("");
  const plRows = Object.entries(pl.profiles).map(([k, p]) => {
    const cls = p.identifiability === "IDENTIFIABLE_BOUNDED" ? "ok" : (p.identifiability.includes("FLAT") ? "bad" : "warn");
    return `<tr><td class="mono">${esc(k)}</td><td><span class="pill ${cls}">${esc(p.identifiability)}</span></td><td class="num">${p.ci95_range_in_grid ? `[${p.ci95_range_in_grid[0]}, ${p.ci95_range_in_grid[1]}]` : '—'}</td><td class="num">${Math.max(...p.delta_chi2).toFixed(2)}</td></tr>`;
  }).join("");
  const plCharts = Object.entries(pl.profiles).map(([k, p]) => {
    return `<div><div class="mono" style="font-size:11px;margin-bottom:3px;font-weight:600;">${esc(k)} (${esc(p.identifiability)})</div>${lineChart([{label:"Δχ²",data:p.delta_chi2,color:p.identifiability.includes("FLAT")?"#ef4444":"#38bdf8"}], p.x, {height:150,refLine:pl.chi2_threshold_95,refLabel:"95% CI (χ²=3.84)",ymin:0,xUnit:""})}</div>`;
  }).join("");
  document.getElementById("tab-v84").innerHTML = `
    <div class="callout warn">${esc(V84.disclaimer)}</div>
    <div class="grid g4" style="margin-bottom:12px;">
      <div class="kpi"><div class="kpi-label">N=40 Normal NSCLC Max Drift B</div><div class="kpi-val ok-t">${nn.max_drug_b_drift.toExponential(2)}</div><div class="kpi-sub">Zero leak across all 40 BDF runs</div></div>
      <div class="kpi"><div class="kpi-label">N=40 Gr 3+ HTN (HYP-005)</div><div class="kpi-val">${nn.Gr3_HTN.rate_pct}%</div><div class="kpi-sub">Wilson 95% CI [${nn.Gr3_HTN.ci95_low_pct}, ${nn.Gr3_HTN.ci95_high_pct}]%</div></div>
      <div class="kpi"><div class="kpi-label">Coupled 3-Shell vs Well-Mixed</div><div class="kpi-val warn-t">${cs.spatial_3shell_end_dD_pct}%</div><div class="kpi-sub">vs well-mixed ${cs.well_mixed_end_dD_pct}% (gap ${cs.gap_pct_points > 0 ? '+' : ''}${cs.gap_pct_points} pt)</div></div>
      <div class="kpi"><div class="kpi-label">12-Organ SBML L3V2</div><div class="kpi-val ok-t">${V84.sbml_12organ_export.n_species} species</div><div class="kpi-sub">${V84.sbml_12organ_export.n_compartments} organs · valid XML</div></div>
    </div>
    <div class="card" style="margin-bottom:12px;">
      <h2>Powered 66-State 12-Organ Virtual Cohorts (Exact Wilson 95% CIs, Auto-CKD Active)</h2>
      <div class="table-wrap"><table><tr><th>Endpoint (All 12 Organs)</th><th class="num">Normal NSCLC (n=${nn.n})</th><th class="num">Comorbid ILD/CKD/TB (n=${cm.n})</th><th>Benchmark Context</th></tr>${cohRows}</table></div>
    </div>
    <div class="grid g2" style="margin-bottom:12px;">
      <div class="card">
        <h2>PK/RO-Coupled 3-Shell Spatial Tumour vs Well-Mixed (168 d)</h2>
        ${lineChart([
          { label: "Well-Mixed v8.3 (cm³)", data: cs.well_mixed_total_cm3, color: "#10b981", dash: "4,3" },
          { label: "3-Shell Spatial Total (cm³)", data: cs.spatial_total_cm3, color: "#38bdf8" },
          { label: "Hypoxic Mantle (cm³)", data: cs.mantle_cm3, color: "#f59e0b" },
          { label: "Necrotic Core (cm³)", data: cs.necrotic_cm3, color: "#94a3b8" },
        ], cs.days, { ymin: 0 })}
        <p class="muted" style="font-size:11px;margin:6px 0 0;">${esc(cs.note)}</p>
      </div>
      <div class="card">
        <h2>HYP-005 Vascular HTN Audit (N=${nn.n} Realistic SBP Spread 126&plusmn;13)</h2>
        <p class="muted" style="font-size:11px;margin-top:0;">${esc(ha.honest_note)}</p>
        <div class="table-wrap"><table><tr><th class="num">Gain</th><th class="num">k / n</th><th class="num">Rate</th><th class="num">Wilson 95% CI</th><th class="num">FE</th><th>2x Gate</th></tr>${htnRows}</table></div>
      </div>
    </div>
    <div class="card">
      <h2>1D Profile Likelihood Identifiability (Threshold &Delta;&chi;&sup2; = 3.841)</h2>
      <div class="table-wrap" style="margin-bottom:10px;"><table><tr><th>Parameter</th><th>Identifiability Class</th><th class="num">95% Profile Range</th><th class="num">Max &Delta;&chi;&sup2;</th></tr>${plRows}</table></div>
      <div class="grid g2">${plCharts}</div>
    </div>`;

  // ---------------- 16. V8.5 VIRTUAL HUMAN SAFETY SANDBOX & 10K POPULATION STRESS ----------------
  const V85 = JSON.parse(document.getElementById("oncovex8-v85-data").textContent);
  const sbxU = V85.cohort_paired_n50.unmanaged, sbxM = V85.cohort_paired_n50.protocol_managed;
  const mc10 = V85.population_mc_10k, mcK = mc10.analytical_constants;
  const fmtW85 = w => `${w.rate_pct}% [${w.ci95_low_pct}, ${w.ci95_high_pct}%]`;

  function histSvg(hU, hM, unitLabel, xRef) {
    const w = 600, h = 190, pad = { l: 42, r: 12, t: 14, b: 28 };
    const iw = w - pad.l - pad.r, ih = h - pad.t - pad.b;
    const n = hU.centers.length;
    const maxC = Math.max(1, ...hU.counts, ...hM.counts);
    const bw = iw / n;
    let bars = "";
    for (let i = 0; i < n; i++) {
      const hu = (hU.counts[i] / maxC) * ih;
      const hm = (hM.counts[i] / maxC) * ih;
      const x = pad.l + i * bw;
      bars += `<rect x="${(x + 1).toFixed(1)}" y="${(pad.t + ih - hu).toFixed(1)}" width="${(bw * 0.45).toFixed(1)}" height="${hu.toFixed(1)}" fill="#ef4444" fill-opacity="0.72"/>`;
      bars += `<rect x="${(x + 1 + bw * 0.46).toFixed(1)}" y="${(pad.t + ih - hm).toFixed(1)}" width="${(bw * 0.45).toFixed(1)}" height="${hm.toFixed(1)}" fill="#10b981" fill-opacity="0.80"/>`;
    }
    const cMin = hU.centers[0], cMax = hU.centers[n - 1];
    let ticks = "";
    for (let i = 0; i <= 4; i++) {
      const val = cMin + (cMax - cMin) * (i / 4);
      const tx = pad.l + (i / 4) * iw;
      ticks += `<text x="${tx.toFixed(1)}" y="${h - 8}" text-anchor="middle" font-size="10" fill="var(--muted)" font-family="var(--mono)">${Math.round(val)}${unitLabel}</text>`;
    }
    let ref = "";
    if (xRef !== undefined && xRef >= cMin && xRef <= cMax) {
      const rx = pad.l + ((xRef - cMin) / (cMax - cMin)) * iw;
      ref = `<line x1="${rx.toFixed(1)}" y1="${pad.t}" x2="${rx.toFixed(1)}" y2="${pad.t + ih}" stroke="#f59e0b" stroke-dasharray="4,3" stroke-width="1.3"/><text x="${(rx - 3).toFixed(1)}" y="${pad.t + 10}" text-anchor="end" font-size="9.5" fill="#f59e0b" font-family="var(--mono)">${xRef}${unitLabel}</text>`;
    }
    return `<div class="chart-box"><svg viewBox="0 0 ${w} ${h}" role="img">${bars}${ref}${ticks}</svg><div class="legend"><span><i class="swatch" style="background:#ef4444"></i>Unmanaged (n=10,000)</span><span><i class="swatch" style="background:#10b981"></i>Sandbox Protocol-Managed</span></div></div>`;
  }

  const dualRows = V85.dual_trial_benchmark.rows.map(r => {
    const cls = r.ci_covers_obs_managed ? "ok" : (r.fold_err_managed && r.fold_err_managed <= 2.0 ? "warn" : "bad");
    const trShort = r.trial.includes("KEYNOTE") ? "KN-426 (OOS)" : "CM-9ER";
    return `<tr><td class="mono" style="font-size:11px;">${trShort}</td><td style="font-weight:600;">${esc(r.endpoint)}</td><td class="num">${r.observed_pct}%</td><td class="num">${r.unmanaged_pct}% [${r.unmanaged_ci95[0]}, ${r.unmanaged_ci95[1]}]</td><td class="num">${r.managed_pct}% [${r.managed_ci95[0]}, ${r.managed_ci95[1]}]</td><td><span class="pill ${cls}">${r.ci_covers_obs_managed ? "CI COVERS" : (r.fold_err_managed ? r.fold_err_managed + "x FE" : "0%")}</span></td></tr>`;
  }).join("");

  const coh85Rows = [
    ["ORR (RECIST ΔD ≤ -30%)", fmtW85(sbxU.ORR), fmtW85(sbxM.ORR)],
    ["Gr 3+ HTN (SBP ≥ 160)", fmtW85(sbxU.Gr3_HTN), fmtW85(sbxM.Gr3_HTN)],
    ["Heart: ΔQTcF ≥ 20 ms", fmtW85(sbxU.QTcF_20ms), fmtW85(sbxM.QTcF_20ms)],
    ["Liver: Gr 3+ ALT (≥200)", fmtW85(sbxU.Gr3_ALT), fmtW85(sbxM.Gr3_ALT)],
    ["Liver: Hy's Law DILI", fmtW85(sbxU.Hys_Law), fmtW85(sbxM.Hys_Law)],
    ["Lungs: Gr 3+ PNEU", fmtW85(sbxU.Gr3_PNEU), fmtW85(sbxM.Gr3_PNEU)],
    ["GI: Gr 3+ Diarrhea/Colitis", fmtW85(sbxU.Gr3_GI), fmtW85(sbxM.Gr3_GI)],
    ["Skin: Gr 3+ PPE/Rash", fmtW85(sbxU.Gr3_PPE), fmtW85(sbxM.Gr3_PPE)],
    ["Kidneys: AKI / KIM-1 ≥ 3", fmtW85(sbxU.Gr3_AKI), fmtW85(sbxM.Gr3_AKI)],
    ["CNS: Neurotoxicity ≥ 2.2", fmtW85(sbxU.Gr3_CNS), fmtW85(sbxM.Gr3_CNS)],
    ["Thyroid: Overt Hypothyroid", fmtW85(sbxU.Thyroid_overt), fmtW85(sbxM.Thyroid_overt)],
    ["Pancreas: Lipase ≥ 3×ULN", fmtW85(sbxU.Pancreas_Lip_Gr3), fmtW85(sbxM.Pancreas_Lip_Gr3)],
    ["Adrenal: Low Cortisol", fmtW85(sbxU.Adrenal_Low), fmtW85(sbxM.Adrenal_Low)],
    ["Muscle: CK ≥ 5×ULN", fmtW85(sbxU.Muscle_CK_Gr3), fmtW85(sbxM.Muscle_CK_Gr3)],
    ["Protocol: Any Dose Hold", "0.0% [0, 7.13%]", fmtW85(sbxM.Any_Hold)],
    ["Protocol: Permanent DLT Stop", "0.0% [0, 7.13%]", fmtW85(sbxM.Discontinued)],
  ].map(r => `<tr><td style="font-weight:600;">${r[0]}</td><td class="num">${r[1]}</td><td class="num">${r[2]}</td></tr>`).join("");

  const archOpts = V85.archetypes_12.map((a, i) => `<option value="${i}">${esc(a.id)} — ${esc(a.name)}</option>`).join("");

  document.getElementById("tab-v85").innerHTML = `
    <div class="callout warn">${esc(V85.disclaimer)}</div>
    <div class="grid g4" style="margin-bottom:12px;">
      <div class="kpi"><div class="kpi-label">Total Virtual Humans</div><div class="kpi-val accent-t">${V85.total_virtual_humans_evaluated.toLocaleString()}</div><div class="kpi-sub">${V85.n_full_ode_runs} full 66-state ODE + 10,000 MC</div></div>
      <div class="kpi"><div class="kpi-label">N=50 Gr 3+ HTN (Unmanaged → Managed)</div><div class="kpi-val ok-t">${sbxU.Gr3_HTN.rate_pct}% &rarr; ${sbxM.Gr3_HTN.rate_pct}%</div><div class="kpi-sub">Antihypertensive rescue (-14 mmHg)</div></div>
      <div class="kpi"><div class="kpi-label">Mean Drug A RDI (Managed)</div><div class="kpi-val">${sbxM.mean_rdi_a_pct}%</div><div class="kpi-sub">Holds ${sbxM.Any_Hold.rate_pct}% · DLT Stop ${sbxM.Discontinued.rate_pct}%</div></div>
      <div class="kpi"><div class="kpi-label">Max Drug B Drift (${V85.n_full_ode_runs} runs)</div><div class="kpi-val ok-t">${Math.max(sbxU.max_drug_b_drift, sbxM.max_drug_b_drift).toExponential(2)}</div><div class="kpi-sub">Zero-leak closed-loop conservation</div></div>
    </div>

    <div class="card" style="margin-bottom:12px;">
      <h2>Interactive "Real Person" Live Safety Sandbox (Instant Rowland &amp; Tozer + Hill Emax Screen)</h2>
      <p class="muted" style="font-size:11px;margin-top:0;">Adjust a hypothetical adult's physiology, pharmacogenomics, DDI co-medications, and supportive-care rules to inspect predicted exposure &amp; CTCAE v5 risk instantaneously. <strong>Research hypothesis sandbox only — NOT clinical dosing advice.</strong></p>
      <div class="grid g3" style="gap:10px;margin-bottom:10px;">
        <label class="muted" style="font-size:11px;">Dose A (mg/d): <strong id="sbx-da-val" class="mono">80</strong><input id="sbx-da" type="range" min="20" max="400" step="10" value="80" style="width:100%;"></label>
        <label class="muted" style="font-size:11px;">Body Weight (kg): <strong id="sbx-bw-val" class="mono">70</strong><input id="sbx-bw" type="range" min="45" max="130" step="1" value="70" style="width:100%;"></label>
        <label class="muted" style="font-size:11px;">Baseline SBP (mmHg): <strong id="sbx-sbp-val" class="mono">126</strong><input id="sbx-sbp" type="range" min="95" max="165" step="1" value="126" style="width:100%;"></label>
        <label class="muted" style="font-size:11px;">eGFR Fraction: <strong id="sbx-ren-val" class="mono">1.00</strong><input id="sbx-ren" type="range" min="0.20" max="1.20" step="0.05" value="1.00" style="width:100%;"></label>
        <label class="muted" style="font-size:11px;">CYP3A4 Activity: <strong id="sbx-c3-val" class="mono">1.00</strong><input id="sbx-c3" type="range" min="0.25" max="2.20" step="0.05" value="1.00" style="width:100%;"></label>
        <label class="muted" style="font-size:11px;">Blood-to-Plasma R_bp: <strong id="sbx-rbp-val" class="mono">1.00</strong><input id="sbx-rbp" type="range" min="0.65" max="1.50" step="0.05" value="1.00" style="width:100%;"></label>
      </div>
      <div class="grid g3" style="gap:10px;margin-bottom:10px;align-items:center;">
        <label class="muted" style="font-size:11px;">CYP3A4 DDI Perpetrator:
          <select id="sbx-ddi" style="width:100%;padding:4px;margin-top:2px;background:var(--panel-2,#0f172a);color:var(--text,#e2e8f0);border:1px solid var(--border,#334155);border-radius:4px;">
            <option value="none">None (I=0, IND=1.0)</option>
            <option value="keto">Strong Inhibitor (Ketoconazole-class, I=0.85)</option>
            <option value="rif">Strong Inducer (Rifampin-class, IND=4.0)</option>
          </select>
        </label>
        <label class="muted" style="font-size:11px;"><input id="sbx-auto" type="checkbox" checked> Auto-CKD / Strong-Inhibitor Dose Reduction</label>
        <label class="muted" style="font-size:11px;"><input id="sbx-antihtn" type="checkbox" checked> Antihypertensive Rescue (&minus;14 mmHg if SBP &ge; 145)</label>
      </div>
      <div id="sbx-live-out" class="grid g4"></div>
    </div>

    <div class="card" style="margin-bottom:12px;">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:10px;">
        <h2 style="margin:0;">12 Real-Person Virtual Human Archetypes (Full 168-Day 66-State ODE Sandbox)</h2>
        <div style="display:flex;gap:8px;align-items:center;">
          <select id="v85-arch-sel" style="padding:5px 8px;background:var(--panel-2,#0f172a);color:var(--text,#e2e8f0);border:1px solid var(--border,#334155);border-radius:4px;">${archOpts}</select>
          <select id="v85-arm-sel" style="padding:5px 8px;background:var(--panel-2,#0f172a);color:var(--text,#e2e8f0);border:1px solid var(--border,#334155);border-radius:4px;">
            <option value="managed">Protocol-Managed (Sandbox)</option>
            <option value="unmanaged">Unmanaged (Raw Drug)</option>
          </select>
        </div>
      </div>
      <div id="v85-arch-body"></div>
    </div>

    <div class="grid g2" style="margin-bottom:12px;">
      <div class="card">
        <h2>10,000-Virtual-Human Unbound Exposure C<sub>u,avg</sub> (nM)</h2>
        ${histSvg(mc10.exposure_cu_nM.hist_unmanaged, mc10.exposure_cu_nM.hist_managed, "", 180)}
        <p class="muted" style="font-size:11px;margin:4px 0 0;">P50/P95/P99: Unmanaged ${mc10.exposure_cu_nM.unmanaged_quantiles.p50} / ${mc10.exposure_cu_nM.unmanaged_quantiles.p95} / ${mc10.exposure_cu_nM.unmanaged_quantiles.p99} nM &rarr; Managed ${mc10.exposure_cu_nM.managed_quantiles.p50} / ${mc10.exposure_cu_nM.managed_quantiles.p95} / ${mc10.exposure_cu_nM.managed_quantiles.p99} nM.</p>
      </div>
      <div class="card">
        <h2>10,000-Virtual-Human Peak SBP Distribution (mmHg)</h2>
        ${histSvg(mc10.sbp_mmHg.hist_unmanaged, mc10.sbp_mmHg.hist_managed, "", 160)}
        <p class="muted" style="font-size:11px;margin:4px 0 0;">Gr 3+ HTN (&ge;160): ${fmtW85(mc10.rates_unmanaged.Gr3_HTN_160)} &rarr; ${fmtW85(mc10.rates_managed.Gr3_HTN_160)} | QTcF &ge;20ms: ${mc10.rates_unmanaged.QTcF_20ms.rate_pct}% &rarr; ${mc10.rates_managed.QTcF_20ms.rate_pct}%.</p>
      </div>
    </div>

    <div class="grid g2">
      <div class="card">
        <h2>Dual-Trial Benchmark: CheckMate 9ER + Out-of-Sample KEYNOTE-426</h2>
        <p class="muted" style="font-size:11px;margin-top:0;">${esc(V85.dual_trial_benchmark.honest_note)}</p>
        <div class="table-wrap"><table><tr><th>Trial</th><th>Endpoint</th><th class="num">Obs.</th><th class="num">Unmanaged [95% CI]</th><th class="num">Managed [95% CI]</th><th>Check</th></tr>${dualRows}</table></div>
      </div>
      <div class="card">
        <h2>Paired N=50 Cohort Summary (All 12 Organs + Protocol Actions)</h2>
        <div class="table-wrap"><table><tr><th>Endpoint (n=50 paired)</th><th class="num">Unmanaged</th><th class="num">Protocol-Managed</th></tr>${coh85Rows}</table></div>
      </div>
    </div>`;

  // Live Interactive Sandbox Calculator
  function updateLiveSandbox() {
    const daIn = +document.getElementById("sbx-da").value;
    const bw = +document.getElementById("sbx-bw").value;
    const sbp0 = +document.getElementById("sbx-sbp").value;
    const ren = +document.getElementById("sbx-ren").value;
    const c3 = +document.getElementById("sbx-c3").value;
    const rbp = +document.getElementById("sbx-rbp").value;
    const ddi = document.getElementById("sbx-ddi").value;
    const autoRx = document.getElementById("sbx-auto").checked;
    const doBp = document.getElementById("sbx-antihtn").checked;

    document.getElementById("sbx-da-val").textContent = daIn;
    document.getElementById("sbx-bw-val").textContent = bw;
    document.getElementById("sbx-sbp-val").textContent = sbp0;
    document.getElementById("sbx-ren-val").textContent = ren.toFixed(2);
    document.getElementById("sbx-c3-val").textContent = c3.toFixed(2);
    document.getElementById("sbx-rbp-val").textContent = rbp.toFixed(2);

    const i3 = ddi === "keto" ? 0.85 : 0.0;
    const ind3 = ddi === "rif" ? 4.0 : 1.0;
    const mult = autoRx ? ((ren < 0.45 ? 0.65 : 1.0) * (i3 > 0.5 ? 0.50 : 1.0)) : 1.0;
    const effDa = daIn * mult;

    const bwCl = Math.pow(bw / 70.0, 0.75);
    const qH = 90.0 * bwCl;
    const fuB = mcK.fu_A / rbp;
    const clInt = mcK.CL_tot_NM_int * bwCl * (mcK.fm_3A4 * c3 * (1 - i3) * ind3 + mcK.fm_2D6 * 1.0);
    const eH = (fuB * clInt) / (qH + fuB * clInt);
    const fH = 1.0 - eH;
    const eGut = Math.max(0, Math.min(0.95, mcK.E_gut_base * c3 * (1 - i3) * ind3));
    const clRen = mcK.CL_tot_NM_int * mcK.fm_ren_ugt * bwCl * (0.65 * ren + 0.35);
    const clTotB = qH * eH + fuB * clRen;
    const doseUmolD = (effDa * 1000.0) / mcK.MW_A;
    const cuNm = 1000.0 * (0.86 * (1 - eGut) * fH * doseUmolD / 24.0) * fuB / Math.max(0.5, clTotB) * mcK.ref_scale_cu;

    const sbpPre = Math.min(230, sbp0 + 36 * cuNm / (45 + cuNm) + 0.055 * Math.max(0, cuNm - 120));
    const antiActive = doBp && sbpPre >= 145;
    const sbp = antiActive ? Math.max(95, sbpPre - 14) : sbpPre;
    const alt = 24 * Math.min(120, 1 + 7 * (cuNm * cuNm) / (mcK.EC50_ALT_nM * mcK.EC50_ALT_nM + cuNm * cuNm));
    const qt = Math.min(85, 18.5 * cuNm / (52 + cuNm) + 0.075 * Math.max(0, cuNm - 120));
    const action = (alt >= 200 || qt >= 45 || sbp >= 180) ? "HOLD / DLT ALERT" : (antiActive ? "ANTIHTN RESCUE" : (mult < 1 ? `DOSE ADJUST (${effDa.toFixed(0)} mg)` : "CONTINUE NOMINAL"));
    const aCls = action.includes("HOLD") ? "bad-t" : (action === "CONTINUE NOMINAL" ? "ok-t" : "warn-t");

    document.getElementById("sbx-live-out").innerHTML = `
      <div class="kpi"><div class="kpi-label">Effective Dose / C<sub>u,avg</sub></div><div class="kpi-val">${effDa.toFixed(0)} mg · ${cuNm.toFixed(0)} nM</div><div class="kpi-sub">E<sub>H</sub>=${eH.toFixed(2)} · F<sub>H</sub>=${fH.toFixed(2)} · R<sub>bp</sub>=${rbp.toFixed(2)}</div></div>
      <div class="kpi"><div class="kpi-label">Predicted SBP (mmHg)</div><div class="kpi-val ${sbp>=160?'bad-t':(sbp>=145?'warn-t':'ok-t')}">${sbp.toFixed(1)}</div><div class="kpi-sub">${antiActive ? `Pre-rescue ${sbpPre.toFixed(1)} (-14)` : 'No BP rescue triggered'}</div></div>
      <div class="kpi"><div class="kpi-label">Predicted ALT / ΔQTcF</div><div class="kpi-val ${(alt>=200||qt>=20)?'bad-t':(alt>=120?'warn-t':'ok-t')}">${alt.toFixed(0)} U/L · ${qt.toFixed(1)} ms</div><div class="kpi-sub">ALT Gr3≥200 · QTcF warn≥20 ms</div></div>
      <div class="kpi"><div class="kpi-label">Sandbox Safety Action</div><div class="kpi-val ${aCls}" style="font-size:15px;">${action}</div><div class="kpi-sub">Analytical screen (in-silico only)</div></div>`;
  }
  ["sbx-da","sbx-bw","sbx-sbp","sbx-ren","sbx-c3","sbx-rbp","sbx-ddi","sbx-auto","sbx-antihtn"].forEach(id => {
    document.getElementById(id).addEventListener("input", updateLiveSandbox);
    document.getElementById(id).addEventListener("change", updateLiveSandbox);
  });
  updateLiveSandbox();

  // Archetype Explorer
  function renderArch() {
    const idx = +document.getElementById("v85-arch-sel").value;
    const arm = document.getElementById("v85-arm-sel").value;
    const arch = V85.archetypes_12[idx];
    const r = arch[arm], other = arch[arm === "managed" ? "unmanaged" : "managed"];
    const ts = r.timeseries;
    const evRows = r.events.length ? r.events.map(e =>
      `<tr><td class="num">${e.day}</td><td class="mono">${esc(e.organ)}</td><td class="num">Gr ${e.grade}</td><td>${esc(e.action)}</td><td class="muted" style="font-size:11px;">${esc(e.trigger)} (${e.dose_before}&rarr;${e.dose_after} mg)</td></tr>`
    ).join("") : `<tr><td colspan="5" class="muted" style="text-align:center;">No protocol interventions triggered (or unmanaged arm).</td></tr>`;
    document.getElementById("v85-arch-body").innerHTML = `
      <p class="muted" style="font-size:11.5px;margin:0 0 8px;"><strong>${esc(arch.name)}</strong> · ${esc(arch.bio)} · Planned ${arch.dose_a_mg} mg Drug A + ${arch.dose_b_mg_kg} mg/kg Drug B</p>
      <div class="grid g4" style="margin-bottom:10px;">
        <div class="kpi"><div class="kpi-label">Tumour ΔD% (End)</div><div class="kpi-val">${r.end_d_change_pct}%</div><div class="kpi-sub">vs ${arm==='managed'?'unmanaged':'managed'} ${other.end_d_change_pct}%</div></div>
        <div class="kpi"><div class="kpi-label">RDI (A / B)</div><div class="kpi-val">${r.rdi_drug_a_pct}% / ${r.rdi_drug_b_pct}%</div><div class="kpi-sub">${r.n_holds} holds · ${r.n_reductions} reductions</div></div>
        <div class="kpi"><div class="kpi-label">Max CTCAE Grade</div><div class="kpi-val ${r.max_ctcae_grade>=3?'bad-t':(r.max_ctcae_grade>=2?'warn-t':'ok-t')}">Gr ${r.max_ctcae_grade}</div><div class="kpi-sub">${r.discontinued ? `DLT Stop d${r.discontinue_day}` : 'Completed 168 d'}</div></div>
        <div class="kpi"><div class="kpi-label">Zero-Leak Drift B</div><div class="kpi-val ok-t">${r.drug_b_drift.toExponential(2)}</div><div class="kpi-sub">Steroid ${r.steroid_days} d · BP rescue ${r.antihtn_started_day ? 'd'+r.antihtn_started_day : 'none'}</div></div>
      </div>
      <div class="grid g2" style="margin-bottom:10px;">
        <div>
          <div class="mono" style="font-size:11px;margin-bottom:3px;font-weight:600;">Liver / Tumour / Dose A (168 d)</div>
          ${lineChart([
            { label: "ALT (U/L)", data: ts.ALT, color: "#ef4444" },
            { label: "Dose A (mg/d)", data: ts.dose_a, color: "#38bdf8", dash: "4,3" },
            { label: "Tumour (cm³)", data: ts.V_tum, color: "#10b981" },
            { label: "SBP (mmHg)", data: ts.SBP, color: "#f59e0b" },
          ], ts.day, { refLine: 200, refLabel: "Gr3 ALT=200", ymin: 0 })}
        </div>
        <div>
          <div class="mono" style="font-size:11px;margin-bottom:3px;font-weight:600;">Multi-Organ Indices (168 d)</div>
          ${lineChart([
            { label: "PNEU idx", data: ts.PNEU, color: "#38bdf8" },
            { label: "GI idx", data: ts.GI, color: "#f59e0b" },
            { label: "PPE idx", data: ts.PPE, color: "#a855f7" },
            { label: "TSH (mIU/L)", data: ts.TSH, color: "#10b981" },
            { label: "LIP (×ULN)", data: ts.LIP, color: "#ef4444" },
            { label: "CK (×ULN)", data: ts.CK, color: "#94a3b8" },
          ], ts.day, { refLine: 2.5, refLabel: "Gr3 proxy ~2.5", ymin: 0 })}
        </div>
      </div>
      <div class="table-wrap"><table><tr><th class="num">Day</th><th>Organ</th><th class="num">Grade</th><th>Protocol Action</th><th>Trigger &amp; Dose</th></tr>${evRows}</table></div>`;
  }
  document.getElementById("v85-arch-sel").addEventListener("change", renderArch);
  document.getElementById("v85-arm-sel").addEventListener("change", renderArch);
  renderArch();

  // ---------------- 17. V8.6 MATHEMATICAL REASONING, CAUSAL PHYSICS & TRI-TRIAL SHOWDOWN ----------------
  const V86 = JSON.parse(document.getElementById("oncovex8-v86-data").textContent);
  const th86 = V86.theorems_and_ddi, pc86 = V86.pearl_causal_do, tt86 = V86.tritrial_showdown, eig86 = V86.experiment_eig;

  const thRows = th86.theorems.map(t => {
    const cls = t.status === "PASS" ? "ok" : (t.status === "COMPUTED" ? "accent" : "warn");
    return `<tr><td class="mono" style="font-size:11px;font-weight:600;">${esc(t.id)}</td><td><span class="pill ${cls}">${esc(t.status)}</span></td><td class="mono" style="font-size:11px;">${esc(t.measured)}</td><td class="muted" style="font-size:11px;">${esc(t.meaning)}</td></tr>`;
  }).join("");

  const ddiRows = th86.ddi_aucr_validation.map(r => `
    <tr><td class="mono" style="font-size:11px;">${esc(r.scenario)}</td><td class="num">${r.ode_aucr}&times;</td><td class="num">${r.fda_cabo_aucr}&times;</td><td class="num">${r.fold_error}&times;</td><td class="num">${r.e_h_ode} vs ${r.e_h_theory}</td><td>${statusPill(r.within_2fold, "PASS 2x", "FLAG")}</td></tr>`).join("");

  const pcMax = Math.max(10, ...pc86.interventions.map(r => Math.abs(r.dD_pct)), Math.abs(pc86.bliss_independence_pct));
  const pcBars = pc86.interventions.concat([{ intervention: "Bliss Independence (predicted)", dD_pct: pc86.bliss_independence_pct }]).map(r => {
    const pctW = Math.min(100, (Math.abs(r.dD_pct) / pcMax) * 100);
    const col = r.intervention.includes("Bliss") ? "#f59e0b" : (r.intervention.includes("Factual") ? "#10b981" : "#38bdf8");
    return `<div style="margin-bottom:6px;"><div style="display:flex;justify-content:space-between;font-size:11px;"><span class="mono">${esc(r.intervention)}</span><span class="mono">${r.dD_pct}%</span></div><div style="background:rgba(148,163,184,.18);height:10px;border-radius:4px;overflow:hidden;"><div style="width:${pctW.toFixed(1)}%;background:${col};height:10px;"></div></div></div>`;
  }).join("");

  const mNames = Object.keys(tt86.predictions);
  const ttPredRows = ["ORR", "Gr3_HTN", "Gr3_GI", "Gr3_ALT", "Gr3_PPE"].map(ep => {
    const oCm = tt86.trials.CheckMate_9ER[ep] !== undefined ? tt86.trials.CheckMate_9ER[ep] + "%" : "—";
    const oKn = tt86.trials.KEYNOTE_426[ep] !== undefined ? tt86.trials.KEYNOTE_426[ep] + "%" : "—";
    const oCl = tt86.trials.CLEAR[ep] !== undefined ? tt86.trials.CLEAR[ep] + "%" : "—";
    return `<tr><td style="font-weight:600;">${ep}</td><td class="num">${oCm}</td><td class="num">${oKn}</td><td class="num">${oCl}</td><td class="num">${tt86.predictions.M0_homogeneous_v85[ep]}%</td><td class="num">${tt86.predictions.M1_prior_IIV_no_fit[ep]}%</td><td class="num">${tt86.predictions.M2_CM9ER_calibrated_OOS[ep]}%</td></tr>`;
  }).join("");

  const scRows = mNames.map(m => {
    const s = tt86.proper_scoring_rules[m];
    const isWin = m === tt86.blind_oos_winner;
    return `<tr><td class="mono" style="font-size:11px;">${esc(m)} ${isWin ? '<span class="pill ok">OOS WINNER</span>' : ''}</td><td class="num">${s.CheckMate_9ER_train.cross_entropy_logloss}</td><td class="num">${s.KEYNOTE_426_OOS.cross_entropy_logloss}</td><td class="num">${s.CLEAR_OOS.cross_entropy_logloss}</td><td class="num">${tt86.mean_oos_logloss[m]}</td><td class="num">${s.KEYNOTE_426_OOS.expected_brier}</td></tr>`;
  }).join("");

  const maxEig = Math.max(0.1, ...eig86.ranking.map(r => r.eig_bits));
  const eigBars = eig86.ranking.map(r => `
    <div style="margin-bottom:8px;">
      <div style="display:flex;justify-content:space-between;font-size:11px;"><strong>${esc(r.assay)}</strong><span class="mono">${r.eig_bits} bits (${esc(r.cost_tier)})</span></div>
      <div style="background:rgba(148,163,184,.18);height:11px;border-radius:4px;overflow:hidden;margin:2px 0;"><div style="width:${(100*r.eig_bits/maxEig).toFixed(1)}%;background:#a855f7;height:11px;"></div></div>
      <div class="muted" style="font-size:10.5px;">Resolves: ${esc(r.resolves_parameters)} &middot; ~${r.variance_reduction_pct}% subspace var. reduction</div>
    </div>`).join("");

  document.getElementById("tab-v86").innerHTML = `
    <div class="callout warn">${esc(V86.disclaimer)}</div>
    <div class="grid g4" style="margin-bottom:12px;">
      <div class="kpi"><div class="kpi-label">Allometry / Flow Closure</div><div class="kpi-val ok-t">BW<sup>0.750</sup> / BW<sup>1.000</sup></div><div class="kpi-sub">Rowland-Tozer ΔE<sub>H</sub> = ${th86.ddi_aucr_validation[0].e_h_abs_diff}</div></div>
      <div class="kpi"><div class="kpi-label">FDA USPI DDI AUCR (ODE)</div><div class="kpi-val warn-t">${th86.ddi_aucr_validation.filter(r=>r.within_2fold).length} / 4 &le; 2&times;</div><div class="kpi-sub">Rifampin 0.497 vs 0.23 flagged</div></div>
      <div class="kpi"><div class="kpi-label">Blind OOS Winner (Log-Loss)</div><div class="kpi-val ok-t" style="font-size:14px;">${esc(tt86.blind_oos_winner)}</div><div class="kpi-sub">Mean OOS LL = ${tt86.mean_oos_logloss[tt86.blind_oos_winner]}</div></div>
      <div class="kpi"><div class="kpi-label">#1 Next Lab Assay (EIG)</div><div class="kpi-val accent-t" style="font-size:13px;">${esc(eig86.ranking[0].eig_bits)} bits</div><div class="kpi-sub">Equilibrium dialysis fu<sub>A</sub> + R<sub>bp</sub></div></div>
    </div>

    <div class="card" style="margin-bottom:12px;">
      <h2>5 First-Principles Mathematical Theorems (Direct 66-State ODE Audits)</h2>
      <div class="table-wrap"><table><tr><th>Theorem</th><th>Status</th><th>Measured Result</th><th>Scientific Meaning</th></tr>${thRows}</table></div>
    </div>

    <div class="grid g2" style="margin-bottom:12px;">
      <div class="card">
        <h2>66-State ODE DDI &amp; Child-Pugh B AUCR vs FDA USPI</h2>
        <div class="table-wrap"><table><tr><th>Scenario</th><th class="num">ODE AUCR</th><th class="num">FDA Cabo</th><th class="num">FE</th><th class="num">E<sub>H</sub> ODE vs Th.</th><th>2&times;</th></tr>${ddiRows}</table></div>
        <p class="muted" style="font-size:11px;margin:8px 0 0;"><strong>Hill Saturation Diagnosis:</strong> ${esc(th86.hill_saturation_diagnosis.explanation)}</p>
      </div>
      <div class="card">
        <h2>Pearl's Causal do() Attribution &amp; Bliss Synergy</h2>
        ${pcBars}
        <p class="muted" style="font-size:11px;margin:6px 0 0;">${esc(pc86.interpretation)}</p>
      </div>
    </div>

    <div class="card" style="margin-bottom:12px;">
      <h2>Tri-Trial Out-of-Sample Showdown (CheckMate 9ER &rarr; Blind KEYNOTE-426 &amp; CLEAR, N=5,000)</h2>
      <p class="muted" style="font-size:11px;margin-top:0;">${esc(tt86.scientific_insight)}</p>
      <div class="table-wrap" style="margin-bottom:10px;"><table><tr><th>Endpoint</th><th class="num">CM-9ER (Train)</th><th class="num">KN-426 (OOS)</th><th class="num">CLEAR (OOS)</th><th class="num">M0 (Homog.)</th><th class="num">M1 (Prior IIV)</th><th class="num">M2 (Calib.)</th></tr>${ttPredRows}</table></div>
      <div class="table-wrap"><table><tr><th>Hypothesis</th><th class="num">CM-9ER LL</th><th class="num">KN-426 LL</th><th class="num">CLEAR LL</th><th class="num">Mean OOS LL</th><th class="num">KN-426 Brier</th></tr>${scRows}</table></div>
    </div>

    <div class="grid g2">
      <div class="card">
        <h2>Fisher D-Optimal EIG: Which Lab Experiment Next?</h2>
        <p class="muted" style="font-size:11px;margin-top:0;">${esc(eig86.note)}</p>
        ${eigBars}
      </div>
      <div class="card">
        <h2>Interactive Goldie-Coldman Resistance Emergence Calculator</h2>
        <p class="muted" style="font-size:11px;margin-top:0;">Exact branching process: <code>P(R &ge; 1) = 1 - exp(-N &middot; &mu; / (1 - d/b))</code>. Explains mathematically why single-agent therapy selects pre-existing clones in solid lesions.</p>
        <label class="muted" style="font-size:11px;">Tumour Diameter (cm): <strong id="gc-d-val" class="mono">4.0</strong><input id="gc-d" type="range" min="0.1" max="8.0" step="0.1" value="4.0" style="width:100%;"></label>
        <label class="muted" style="font-size:11px;">Mutation Rate log<sub>10</sub>(&mu; / div): <strong id="gc-mu-val" class="mono">-7.0</strong><input id="gc-mu" type="range" min="-10.0" max="-6.0" step="0.2" value="-7.0" style="width:100%;"></label>
        <label class="muted" style="font-size:11px;">Turnover ratio d/b: <strong id="gc-db-val" class="mono">0.50</strong><input id="gc-db" type="range" min="0.0" max="0.90" step="0.05" value="0.50" style="width:100%;"></label>
        <div id="gc-out" class="grid g2" style="margin-top:10px;"></div>
      </div>
    </div>`;

  function updateGC() {
    const d = +document.getElementById("gc-d").value;
    const logMu = +document.getElementById("gc-mu").value;
    const db = +document.getElementById("gc-db").value;
    document.getElementById("gc-d-val").textContent = d.toFixed(1);
    document.getElementById("gc-mu-val").textContent = logMu.toFixed(1);
    document.getElementById("gc-db-val").textContent = db.toFixed(2);
    const vol = (Math.PI / 6) * d * d * d;
    const cells = vol * 1e9;
    const mu = Math.pow(10, logMu);
    const lam = cells * mu / Math.max(1e-6, 1 - db);
    const pRes = 1 - Math.exp(-Math.min(700, lam));
    document.getElementById("gc-out").innerHTML = `
      <div class="kpi"><div class="kpi-label">Tumour Volume / Cells</div><div class="kpi-val">${vol.toFixed(1)} cm&sup3;</div><div class="kpi-sub">${cells.toExponential(2)} cells</div></div>
      <div class="kpi"><div class="kpi-label">P(Pre-existing Resistant &ge; 1)</div><div class="kpi-val ${pRes>0.9?'bad-t':(pRes>0.3?'warn-t':'ok-t')}">${(100*pRes).toFixed(2)}%</div><div class="kpi-sub">E[clones] = ${lam < 1000 ? lam.toFixed(2) : lam.toExponential(1)}</div></div>`;
  }
  ["gc-d", "gc-mu", "gc-db"].forEach(id => document.getElementById(id).addEventListener("input", updateGC));
  updateGC();

  // ---------------- 18. V8.7 VIRTUAL PRECLINICAL LABORATORY & VIRTUAL CLINICAL TRIALS ----------------
  const V87 = JSON.parse(document.getElementById("oncovex8-v87-data").textContent);
  const lab87 = V87.virtual_laboratory, tr87 = V87.virtual_clinical_trials;
  const p1 = tr87.phase1_3plus3, p2 = tr87.phase2_rct, p3 = tr87.phase3_power;
  const fmtW87 = w => `${w.rate_pct}% [${w.ci95_low_pct}, ${w.ci95_high_pct}%]`;

  const labRows = lab87.assays.map(a => {
    const tStr = Object.entries(a.true_input).map(([k, v]) => `${k}=${v}`).join(", ");
    const mStr = Object.entries(a.measured_mean).map(([k, v]) => `${k}=${Array.isArray(v)?'['+v.join(',')+']':v}`).join(", ");
    return `<tr><td class="mono" style="font-weight:600;">${esc(a.id)}</td><td>${esc(a.assay)}</td><td class="mono" style="font-size:10.5px;">${esc(tStr)}</td><td class="mono" style="font-size:10.5px;">${esc(mStr)}</td><td class="muted" style="font-size:11px;">${esc(a.qc_metric)}</td><td>${statusPill(a.qc_pass,"QC PASS","QC FLAG")}</td></tr>`;
  }).join("");

  // 4PL Dose-response SVG (LAB-03 vs LAB-04)
  function doseRespSvg(c3, c4) {
    const w = 600, h = 210, pad = { l: 44, r: 16, t: 14, b: 30 };
    const iw = w - pad.l - pad.r, ih = h - pad.t - pad.b;
    const xMin = Math.log10(0.3), xMax = Math.log10(10000);
    const sx = c => pad.l + ((Math.log10(c) - xMin) / (xMax - xMin)) * iw;
    const sy = y => pad.t + ih - (Math.max(0, Math.min(115, y)) / 115) * ih;
    const mkPath = (cs, ys, col) => `<path d="${cs.map((c,i)=>`${i===0?'M':'L'}${sx(c).toFixed(1)},${sy(ys[i]).toFixed(1)}`).join(' ')}" fill="none" stroke="${col}" stroke-width="2"/>`;
    const mkPts = (cs, ys, col) => cs.map((c,i)=>`<circle cx="${sx(c).toFixed(1)}" cy="${sy(ys[i]).toFixed(1)}" r="2.8" fill="${col}"/>`).join('');
    const ticks = [1, 10, 100, 1000, 10000].map(c => `<text x="${sx(c).toFixed(1)}" y="${h-8}" text-anchor="middle" font-size="10" fill="var(--muted)" font-family="var(--mono)">${c>=1000?(c/1000)+'µM':c+'nM'}</text>`).join('');
    const ic50Line = `<line x1="${pad.l}" y1="${sy(50).toFixed(1)}" x2="${w-pad.r}" y2="${sy(50).toFixed(1)}" stroke="#94a3b8" stroke-dasharray="4,3" stroke-width="1"/><text x="${w-pad.r-4}" y="${sy(50)-4}" text-anchor="end" font-size="9.5" fill="var(--muted)" font-family="var(--mono)">50% viability</text>`;
    return `<div class="chart-box"><svg viewBox="0 0 ${w} ${h}" role="img">${ic50Line}${mkPath(c3.conc_nM,c3.viability_pct_fit,"#38bdf8")}${mkPts(c3.conc_nM,c3.viability_pct_obs,"#38bdf8")}${mkPath(c4.conc_nM,c4.viability_pct_fit,"#ef4444")}${mkPts(c4.conc_nM,c4.viability_pct_obs,"#ef4444")}${ticks}</svg><div class="legend"><span><i class="swatch" style="background:#38bdf8"></i>LAB-03 3D Spheroid (IC50_MET)</span><span><i class="swatch" style="background:#ef4444"></i>LAB-04 Hepatocyte DILI (EC50_ALT)</span></div></div>`;
  }

  // Step Kaplan-Meier PFS proxy SVG
  function kmSvg(km) {
    const w = 600, h = 210, pad = { l: 42, r: 16, t: 14, b: 28 };
    const iw = w - pad.l - pad.r, ih = h - pad.t - pad.b;
    const sx = d => pad.l + (d / 168) * iw;
    const sy = s => pad.t + ih - s * ih;
    const stepPath = (ds, ss, col) => {
      let dStr = `M${sx(ds[0]).toFixed(1)},${sy(ss[0]).toFixed(1)}`;
      for (let i = 1; i < ds.length; i++) {
        dStr += ` L${sx(ds[i]).toFixed(1)},${sy(ss[i-1]).toFixed(1)} L${sx(ds[i]).toFixed(1)},${sy(ss[i]).toFixed(1)}`;
      }
      return `<path d="${dStr}" fill="none" stroke="${col}" stroke-width="2.2"/>`;
    };
    const grid = [0,0.25,0.5,0.75,1.0].map(v => `<line x1="${pad.l}" y1="${sy(v)}" x2="${w-pad.r}" y2="${sy(v)}" stroke="currentColor" stroke-opacity="0.12"/><text x="${pad.l-6}" y="${sy(v)+3}" text-anchor="end" font-size="10" fill="var(--muted)" font-family="var(--mono)">${Math.round(v*100)}%</text>`).join('');
    const xTicks = [0,42,84,126,168].map(d => `<text x="${sx(d)}" y="${h-8}" text-anchor="middle" font-size="10" fill="var(--muted)" font-family="var(--mono)">${d}d</text>`).join('');
    return `<div class="chart-box"><svg viewBox="0 0 ${w} ${h}" role="img">${grid}${stepPath(km.combo_days,km.combo_surv,"#10b981")}${stepPath(km.control_days,km.control_surv,"#f59e0b")}${xTicks}</svg><div class="legend"><span><i class="swatch" style="background:#10b981"></i>OX-X2 Combo (${km.events_combo} events)</span><span><i class="swatch" style="background:#f59e0b"></i>TKI Mono Control (${km.events_control} events)</span><span class="mono">Log-rank p = ${km.logrank_p}</span></div></div>`;
  }

  // Waterfall best %ΔD SVG
  function wfSvg(valsC, valsT) {
    const w = 600, h = 210, pad = { l: 42, r: 12, t: 14, b: 22 };
    const iw = w - pad.l - pad.r, ih = h - pad.t - pad.b;
    const all = valsC.map(v => ({ v, col: "#10b981" })).concat(valsT.map(v => ({ v, col: "#f59e0b" }))).sort((a,b) => b.v - a.v);
    const yMin = -70, yMax = 35;
    const sy = y => pad.t + ih - ((Math.max(yMin, Math.min(yMax, y)) - yMin) / (yMax - yMin)) * ih;
    const bw = iw / all.length;
    const bars = all.map((p, i) => {
      const y0 = sy(0), y1 = sy(p.v);
      return `<rect x="${(pad.l + i*bw + 0.8).toFixed(1)}" y="${Math.min(y0,y1).toFixed(1)}" width="${Math.max(2, bw-1.6).toFixed(1)}" height="${Math.max(1, Math.abs(y1-y0)).toFixed(1)}" fill="${p.col}" fill-opacity="0.85"/>`;
    }).join('');
    const lPr = `<line x1="${pad.l}" y1="${sy(-30)}" x2="${w-pad.r}" y2="${sy(-30)}" stroke="#38bdf8" stroke-dasharray="4,3"/><text x="${pad.l+4}" y="${sy(-30)-3}" font-size="9.5" fill="#38bdf8" font-family="var(--mono)">PR -30%</text>`;
    const lPd = `<line x1="${pad.l}" y1="${sy(20)}" x2="${w-pad.r}" y2="${sy(20)}" stroke="#ef4444" stroke-dasharray="4,3"/><text x="${w-pad.r-4}" y="${sy(20)-3}" text-anchor="end" font-size="9.5" fill="#ef4444" font-family="var(--mono)">PD +20%</text>`;
    const l0 = `<line x1="${pad.l}" y1="${sy(0)}" x2="${w-pad.r}" y2="${sy(0)}" stroke="currentColor" stroke-opacity="0.4"/>`;
    return `<div class="chart-box"><svg viewBox="0 0 ${w} ${h}" role="img">${l0}${lPr}${lPd}${bars}</svg><div class="legend"><span><i class="swatch" style="background:#10b981"></i>OX-X2 Combo (n=20)</span><span><i class="swatch" style="background:#f59e0b"></i>TKI Mono Control (n=20)</span></div></div>`;
  }

  const p1Rows = p1.cohorts.map(c => `
    <tr><td class="num">${c.dose_a_mg} mg</td><td class="num">${c.n_dlt} / ${c.n_evaluated} (${c.dlt_rate_pct}%)</td><td class="num">${c.mean_peak_ALT}</td><td class="num">${c.mean_peak_SBP}</td><td class="num">${c.mean_peak_QTcF} ms</td><td class="muted" style="font-size:11px;">${c.dlt_reasons.length?esc(c.dlt_reasons.join(', ')):'—'}</td><td><span class="pill ${c.decision.includes('STOP')?'bad':'ok'}">${esc(c.decision)}</span></td></tr>`).join("");

  const cA = p2.combo_arm, tA = p2.control_tki_mono_arm;
  const p2Rows = [
    ["ORR (RECIST ΔD ≤ -30%)", fmtW87(cA.ORR), fmtW87(tA.ORR), `Fisher p = ${p2.fisher_exact_orr_p}`],
    ["DCR (ΔD ≤ +20%)", fmtW87(cA.DCR), fmtW87(tA.DCR), "—"],
    ["Median ΔD% (End)", `${cA.median_dD_pct}%`, `${tA.median_dD_pct}%`, "—"],
    ["Mean Drug A RDI", `${cA.mean_rdi_a_pct}%`, `${tA.mean_rdi_a_pct}%`, "CTCAE v5 holds"],
    ["Any Dose Hold", fmtW87(cA.any_hold), fmtW87(tA.any_hold), "—"],
    ["Gr 3+ HTN (≥160)", fmtW87(cA.Gr3_HTN), fmtW87(tA.Gr3_HTN), "Partial CCB -14"],
    ["Gr 3+ ALT (≥200)", fmtW87(cA.Gr3_ALT), fmtW87(tA.Gr3_ALT), "—"],
    ["Gr 3+ GI / PPE / PNEU", `${cA.Gr3_GI.rate_pct}% / ${cA.Gr3_PPE.rate_pct}% / ${cA.Gr3_PNEU.rate_pct}%`, `${tA.Gr3_GI.rate_pct}% / ${tA.Gr3_PPE.rate_pct}% / ${tA.Gr3_PNEU.rate_pct}%`, "—"],
    ["ΔQTcF ≥ 20 ms", fmtW87(cA.QTcF_20ms), fmtW87(tA.QTcF_20ms), "—"],
  ].map(r => `<tr><td style="font-weight:600;">${r[0]}</td><td class="num">${r[1]}</td><td class="num">${r[2]}</td><td class="muted" style="font-size:11px;">${r[3]}</td></tr>`).join("");

  document.getElementById("tab-v87").innerHTML = `
    <div class="callout warn">${esc(V87.disclaimer)}</div>
    <div class="grid g4" style="margin-bottom:12px;">
      <div class="kpi"><div class="kpi-label">Synthetic Lab QC Gate</div><div class="kpi-val ok-t">${lab87.n_qc_pass} / ${lab87.n_assays} PASS</div><div class="kpi-sub">All labeled SYNTHETIC_ASSAY</div></div>
      <div class="kpi"><div class="kpi-label">Phase I 3+3 Declared MTD</div><div class="kpi-val accent-t">${p1.declared_mtd_mg} mg/d</div><div class="kpi-sub">RP2D hypothesis ${p1.rp2d_hypothesis_mg} mg/d</div></div>
      <div class="kpi"><div class="kpi-label">Phase II ORR (Combo vs Ctrl)</div><div class="kpi-val ok-t">${cA.ORR.rate_pct}% vs ${tA.ORR.rate_pct}%</div><div class="kpi-sub">Fisher p = ${p2.fisher_exact_orr_p} · Log-rank p = ${p2.km_pfs_proxy.logrank_p}</div></div>
      <div class="kpi"><div class="kpi-label">Phase III N/arm (90% Power)</div><div class="kpi-val">${p3.n_per_arm_90pct_power}</div><div class="kpi-sub">80%: ${p3.n_per_arm_80pct_power} · +20% dropout · maxDriftB ${tr87.max_drug_b_drift_all_trials.toExponential(1)}</div></div>
    </div>

    <div class="card" style="margin-bottom:12px;">
      <h2>Virtual Preclinical Laboratory Bench (5 Synthetic In-Vitro Assay Emulators)</h2>
      <div class="table-wrap" style="margin-bottom:10px;"><table><tr><th>ID</th><th>Assay Emulator</th><th>True Input</th><th>Recovered Estimate</th><th>QC Gate</th><th>Status</th></tr>${labRows}</table></div>
      ${doseRespSvg(lab87.assays[2].curve, lab87.assays[3].curve)}
    </div>

    <div class="card" style="margin-bottom:12px;">
      <h2>TRIAL-01: Synthetic Phase I 3+3 Dose-Escalation Ladder (Cycle-1 28d DLT Window)</h2>
      <div class="table-wrap"><table><tr><th class="num">Dose A</th><th class="num">DLTs</th><th class="num">Mean ALT</th><th class="num">Mean SBP</th><th class="num">Mean ΔQTcF</th><th>DLT Triggers</th><th>Decision</th></tr>${p1Rows}</table></div>
    </div>

    <div class="grid g2" style="margin-bottom:12px;">
      <div class="card">
        <h2>TRIAL-02: Phase II Kaplan-Meier PFS Proxy (n=20/arm)</h2>
        ${kmSvg(p2.km_pfs_proxy)}
      </div>
      <div class="card">
        <h2>TRIAL-02: Best Tumour Response Waterfall (%ΔD)</h2>
        ${wfSvg(cA.waterfall_dD_pct, tA.waterfall_dD_pct)}
      </div>
    </div>

    <div class="grid g2">
      <div class="card">
        <h2>Phase II Efficacy &amp; 12-Organ Safety (Wilson 95% CIs)</h2>
        <div class="table-wrap"><table><tr><th>Endpoint</th><th class="num">OX-X2 Combo (n=20)</th><th class="num">TKI Mono (n=20)</th><th>Note</th></tr>${p2Rows}</table></div>
      </div>
      <div class="card">
        <h2>TRIAL-03: Interactive Phase III Sample-Size &amp; Power Calculator</h2>
        <p class="muted" style="font-size:11px;margin-top:0;">Two-proportion z-test (&alpha;=0.05 two-sided) adjusted for trial dropout/DLT attrition.</p>
        <label class="muted" style="font-size:11px;">Control ORR (%): <strong id="p3-pc-val" class="mono">${Math.round(p3.p_control*100)}</strong><input id="p3-pc" type="range" min="10" max="60" step="1" value="${Math.round(p3.p_control*100)}" style="width:100%;"></label>
        <label class="muted" style="font-size:11px;">Combo ORR (%): <strong id="p3-pt-val" class="mono">${Math.round(p3.p_combo*100)}</strong><input id="p3-pt" type="range" min="20" max="85" step="1" value="${Math.round(p3.p_combo*100)}" style="width:100%;"></label>
        <label class="muted" style="font-size:11px;">Dropout / Attrition (%): <strong id="p3-do-val" class="mono">${Math.round(p3.dropout_pct)}</strong><input id="p3-do" type="range" min="0" max="40" step="2" value="${Math.round(p3.dropout_pct)}" style="width:100%;"></label>
        <div id="p3-live-out" class="grid g2" style="margin-top:10px;"></div>
      </div>
    </div>`;

  function updateP3() {
    const pc = +document.getElementById("p3-pc").value / 100;
    const pt = +document.getElementById("p3-pt").value / 100;
    const dr = +document.getElementById("p3-do").value / 100;
    document.getElementById("p3-pc-val").textContent = Math.round(pc*100);
    document.getElementById("p3-pt-val").textContent = Math.round(pt*100);
    document.getElementById("p3-do-val").textContent = Math.round(dr*100);
    const diff = Math.abs(pt - pc);
    const pb = 0.5 * (pc + pt);
    const need = zb => {
      if (diff < 0.01) return "∞";
      const num = Math.pow(1.96 * Math.sqrt(2*pb*(1-pb)) + zb * Math.sqrt(pc*(1-pc) + pt*(1-pt)), 2);
      return Math.ceil((num / (diff * diff)) / Math.max(0.1, 1 - dr));
    };
    document.getElementById("p3-live-out").innerHTML = `
      <div class="kpi"><div class="kpi-label">N / Arm for 80% Power</div><div class="kpi-val ok-t">${need(0.8416)}</div><div class="kpi-sub">ΔORR = ${(diff*100).toFixed(0)} pct pts</div></div>
      <div class="kpi"><div class="kpi-label">N / Arm for 90% Power</div><div class="kpi-val accent-t">${need(1.2816)}</div><div class="kpi-sub">Incl. ${Math.round(dr*100)}% dropout</div></div>`;
  }
  ["p3-pc","p3-pt","p3-do"].forEach(id => document.getElementById(id).addEventListener("input", updateP3));
  updateP3();

  // ---------------- 19. V8.8 EXPOSURE-GATED HOMEOSTASIS, BAYESIAN SIR & SCHEDULE PARETO ----------------
  const V88 = JSON.parse(document.getElementById("oncovex8-v88-data").textContent);
  const hm88 = V88.homeostasis_and_conservation, by88 = V88.bayesian_assimilation, sc88 = V88.schedule_pareto;

  function densitySvg(param) {
    const w = 360, h = 140, pad = { l: 34, r: 10, t: 12, b: 24 };
    const iw = w - pad.l - pad.r, ih = h - pad.t - pad.b;
    const hObj = param.hist;
    const maxD = Math.max(1e-6, ...hObj.prior_density, ...hObj.post_density);
    const x0 = hObj.centers[0], x1 = hObj.centers[hObj.centers.length - 1];
    const sx = x => pad.l + ((x - x0) / Math.max(1e-6, x1 - x0)) * iw;
    const sy = y => pad.t + ih - (y / maxD) * ih;
    const mkP = arr => `<path d="${arr.map((v,i)=>`${i===0?'M':'L'}${sx(hObj.centers[i]).toFixed(1)},${sy(v).toFixed(1)}`).join(' ')}" fill="none" stroke-width="2" `;
    const tks = [0, 0.5, 1].map(f => {
      const xv = x0 + (x1 - x0) * f;
      return `<text x="${sx(xv).toFixed(1)}" y="${h-6}" text-anchor="middle" font-size="9.5" fill="var(--muted)" font-family="var(--mono)">${xv<1?xv.toFixed(2):xv.toFixed(0)}</text>`;
    }).join('');
    return `<div class="chart-box"><div style="font-size:11px;font-weight:600;margin-bottom:2px;">${esc(param.name)} <span class="pill ok" style="font-size:9.5px;">&minus;${param.ci_width_shrink_pct}% CI</span></div><svg viewBox="0 0 ${w} ${h}" role="img">${mkP(hObj.prior_density)}stroke="#94a3b8" stroke-dasharray="4,3"/>${mkP(hObj.post_density)}stroke="#38bdf8"/>${tks}</svg><div class="legend"><span><i class="swatch" style="background:#94a3b8"></i>Prior [${param.prior_95ci[0]}, ${param.prior_95ci[1]}]</span><span><i class="swatch" style="background:#38bdf8"></i>Post [${param.post_95ci[0]}, ${param.post_95ci[1]}]</span></div></div>`;
  }

  function paretoSvg(list) {
    const w = 620, h = 230, pad = { l: 54, r: 22, t: 18, b: 34 };
    const iw = w - pad.l - pad.r, ih = h - pad.t - pad.b;
    const xs = list.map(s => s.composite_tox_index), ys = list.map(s => -s.end_dD_pct);
    const xmin = Math.min(...xs) * 0.9, xmax = Math.max(...xs) * 1.08;
    const ymin = Math.min(...ys) * 0.85, ymax = Math.max(...ys) * 1.1;
    const sx = x => pad.l + ((x - xmin) / Math.max(1e-6, xmax - xmin)) * iw;
    const sy = y => pad.t + ih - ((y - ymin) / Math.max(1e-6, ymax - ymin)) * ih;
    const pts = list.filter(s => s.is_pareto_optimal).sort((a,b) => a.composite_tox_index - b.composite_tox_index);
    const front = `<path d="${pts.map((p,i)=>`${i===0?'M':'L'}${sx(p.composite_tox_index).toFixed(1)},${sy(-p.end_dD_pct).toFixed(1)}`).join(' ')}" fill="none" stroke="#10b981" stroke-dasharray="4,3" stroke-width="1.6"/>`;
    const dots = list.map(s => {
      const cx = sx(s.composite_tox_index), cy = sy(-s.end_dD_pct);
      const col = s.is_pareto_optimal ? "#10b981" : "#f59e0b";
      return `<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="5.5" fill="${col}" stroke="#0f172a" stroke-width="1.2"/><text x="${(cx+8).toFixed(1)}" y="${(cy+3).toFixed(1)}" font-size="9.5" fill="var(--text,#e2e8f0)" font-family="var(--mono)">${esc(s.schedule.split(' ')[0])}</text>`;
    }).join('');
    const xl = `<text x="${pad.l+iw/2}" y="${h-6}" text-anchor="middle" font-size="10" fill="var(--muted)" font-family="var(--mono)">Composite Peak Organ Burden Index (lower = safer)</text>`;
    const yl = `<text x="12" y="${pad.t+ih/2}" transform="rotate(-90 12 ${pad.t+ih/2})" text-anchor="middle" font-size="10" fill="var(--muted)" font-family="var(--mono)">Shrinkage -ΔD% (higher = better)</text>`;
    return `<div class="chart-box"><svg viewBox="0 0 ${w} ${h}" role="img">${front}${dots}${xl}${yl}</svg><div class="legend"><span><i class="swatch" style="background:#10b981"></i>Pareto-Optimal Frontier</span><span><i class="swatch" style="background:#f59e0b"></i>Dominated Schedule</span></div></div>`;
  }

  const scRows88 = sc88.schedules.map(s => `
    <tr><td class="mono" style="font-size:11px;font-weight:600;">${esc(s.schedule)}</td><td class="num">${s.cycle_21d_mg} mg</td><td class="num">${s.end_dD_pct}%</td><td class="num">${s.end_T_R_cm3}</td><td class="num">${s.peak_ALT} / ${s.peak_SBP} / ${s.peak_QTcF}</td><td class="num">${s.composite_tox_index}</td><td>${statusPill(s.is_pareto_optimal,"PARETO","DOMINATED")}</td></tr>`).join("");

  document.getElementById("tab-v88").innerHTML = `
    <div class="callout warn">${esc(V88.disclaimer)}</div>
    <div class="grid g4" style="margin-bottom:12px;">
      <div class="kpi"><div class="kpi-label">T1 Homeostasis (v8.6 &rarr; v8.8)</div><div class="kpi-val ok-t">${hm88.t1_before_v86_raw_drift} &rarr; ${hm88.t1_after_v88_max_drift}</div><div class="kpi-sub">S57 GI zero-dose leak FIXED (${hm88.t1_status})</div></div>
      <div class="kpi"><div class="kpi-label">72h Zero-Leak Conservation</div><div class="kpi-val ok-t">${hm88.drug_b_drift_72h.toExponential(1)}</div><div class="kpi-sub">Drug A ${hm88.drug_a_drift_72h.toExponential(1)} · Drug B &lt; 1e-11</div></div>
      <div class="kpi"><div class="kpi-label">Bayesian SIR Info Gain (D<sub>KL</sub>)</div><div class="kpi-val accent-t">${by88.kl_divergence_bits} bits</div><div class="kpi-sub">ESS = ${by88.effective_sample_size_ess} (${by88.n_particles.toLocaleString()} particles)</div></div>
      <div class="kpi"><div class="kpi-label">Pareto-Optimal Schedules</div><div class="kpi-val ok-t">${sc88.pareto_optimal_count} / ${sc88.n_schedules}</div><div class="kpi-sub">Non-dominated efficacy vs toxicity</div></div>
    </div>

    <div class="card" style="margin-bottom:12px;">
      <h2>Closed-Loop Bayesian SIR Data Assimilation (v8.7 Synthetic Lab &rarr; Posterior)</h2>
      <p class="muted" style="font-size:11px;margin-top:0;">${esc(by88.note)}</p>
      <div class="grid g3">${Object.values(by88.parameters).map(densitySvg).join('')}</div>
    </div>

    <div class="card" style="margin-bottom:12px;">
      <h2>6-Schedule Iso-Dose Pareto Optimization (Exposure-Gated 66-State ODE, 168 d)</h2>
      ${paretoSvg(sc88.schedules)}
      <div class="table-wrap" style="margin-top:10px;"><table><tr><th>Schedule</th><th class="num">21d Dose</th><th class="num">End ΔD%</th><th class="num">T<sub>R</sub> (cm&sup3;)</th><th class="num">ALT / SBP / QTcF</th><th class="num">Tox Idx</th><th>Frontier</th></tr>${scRows88}</table></div>
    </div>

    <div class="card">
      <h2>Tier C Wet-Lab Pre-Registration Protocol</h2>
      <p class="muted" style="font-size:11.5px;margin-top:0;">Machine-readable protocol bundle saved at <code>${esc(V88.preregistration_export)}</code> specifying <code>LAB-01..LAB-05</code> assays, replicate counts, QC gates, and stop/go criteria for independent physical wet-lab validation.</p>
      <a class="pill accent" href="https://github.com/8souldee/oncovex7-qsp-research/blob/main/${esc(V88.preregistration_export)}" target="_blank" rel="noopener">View Pre-Registration JSON on GitHub &rarr;</a>
    </div>`;
})();
</script>
</body>
</html>
"""


def main() -> None:
    if not SNAP_PATH.exists():
        raise FileNotFoundError(f"Snapshot missing: {SNAP_PATH}. Run: python3 run_oncovex8.py --snapshot")
    audit_path = ROOT / "results" / "oncovex8_v81_audit.json"
    v82_path = ROOT / "results" / "oncovex8_v82_upgrades.json"
    v83_path = ROOT / "results" / "oncovex8_v83_whole_body.json"
    v84_path = ROOT / "results" / "oncovex8_v84_clinical.json"
    v85_path = ROOT / "results" / "oncovex8_v85_safety_sandbox.json"
    v86_path = ROOT / "results" / "oncovex8_v86_math_reasoning.json"
    v87_path = ROOT / "results" / "oncovex8_v87_virtual_trials.json"
    v88_path = ROOT / "results" / "oncovex8_v88_homeostatic_lab.json"
    for p in (audit_path, v82_path, v83_path, v84_path, v85_path, v86_path, v87_path, v88_path):
        if not p.exists():
            raise FileNotFoundError(f"Required JSON missing: {p}")
    snap_raw = json.dumps(json.loads(SNAP_PATH.read_text(encoding="utf-8")), separators=(",", ":"))
    audit_raw = json.dumps(json.loads(audit_path.read_text(encoding="utf-8")), separators=(",", ":"))
    v82_raw = json.dumps(json.loads(v82_path.read_text(encoding="utf-8")), separators=(",", ":"))
    v83_raw = json.dumps(json.loads(v83_path.read_text(encoding="utf-8")), separators=(",", ":"))
    v84_raw = json.dumps(json.loads(v84_path.read_text(encoding="utf-8")), separators=(",", ":"))
    v85_raw = json.dumps(json.loads(v85_path.read_text(encoding="utf-8")), separators=(",", ":"))
    v86_raw = json.dumps(json.loads(v86_path.read_text(encoding="utf-8")), separators=(",", ":"))
    v87_raw = json.dumps(json.loads(v87_path.read_text(encoding="utf-8")), separators=(",", ":"))
    v88_raw = json.dumps(json.loads(v88_path.read_text(encoding="utf-8")), separators=(",", ":"))
    html = (
        HTML_TEMPLATE
        .replace("__SNAPSHOT_JSON__", snap_raw.replace("</script>", "<\\/script>"))
        .replace("__AUDIT81_JSON__", audit_raw.replace("</script>", "<\\/script>"))
        .replace("__V82_JSON__", v82_raw.replace("</script>", "<\\/script>"))
        .replace("__V83_JSON__", v83_raw.replace("</script>", "<\\/script>"))
        .replace("__V84_JSON__", v84_raw.replace("</script>", "<\\/script>"))
        .replace("__V85_JSON__", v85_raw.replace("</script>", "<\\/script>"))
        .replace("__V86_JSON__", v86_raw.replace("</script>", "<\\/script>"))
        .replace("__V87_JSON__", v87_raw.replace("</script>", "<\\/script>"))
        .replace("__V88_JSON__", v88_raw.replace("</script>", "<\\/script>"))
    )
    OUT_INDEX.write_text(html, encoding="utf-8")
    OUT_DASH.write_text(html, encoding="utf-8")
    print(f"Built {OUT_INDEX} and {OUT_DASH} ({len(html):,} bytes, byte-identical).")


if __name__ == "__main__":
    main()
