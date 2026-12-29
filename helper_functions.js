function loadFromURL() {
  const params = new URLSearchParams(window.location.search);
  if (params.size > 0) {
    Object.keys(DEFAULTS).forEach(key => {
        const el = document.getElementById(key);
        const val = params.get(key);
        if (el && val !== null && !isNaN(parseFloat(val))) {
        el.value = val;
        }
    });
  } else {
    Object.entries(DEFAULTS).forEach(([k, v]) => document.getElementById(k).value = v);
  }
}

function syncToURL() {
  const params = new URLSearchParams();
  Object.keys(DEFAULTS).forEach(key => {
    const el = document.getElementById(key);
    if (el && el.value !== "") {
      params.set(key, el.value);
    }
  });
  const newUrl = `${window.location.pathname}?${params.toString()}`;
  window.history.replaceState(null, "", newUrl);
}

function update() {
  syncToURL();
  const errBox = document.getElementById("errBox");
  errBox.style.display = "none";
  const values = Object.fromEntries(Object.keys(DEFAULTS).map(key => [key, document.getElementById(key).value]));

  let result;
  try {
    result = BeamCalculations.calculateAll(values);
  } catch (error) {
    if (error.name !== "RangeError") throw error;
    result = { error: error.message };
  }

  const tableBody = document.getElementById("modeTable");
  if (result.error) {
    errBox.textContent = result.error;
    errBox.style.display = "block";
    latestSnapshot = null;
    tableBody.innerHTML = "";
    document.getElementById("beamMetrics").innerHTML = "";
    document.getElementById("launchMetrics").innerHTML = "";
    document.getElementById("matchedSpineMetrics").innerHTML = "";
    const canvas = document.getElementById("plotCanvas");
    canvas.getContext("2d").clearRect(0, 0, canvas.width, canvas.height);
    return;
  }

  const { input, beam, modes, launch, matchedSpine, matchedNodeSpine, snapshot } = result;
  tableBody.innerHTML = modes.map(mode => `
    <tr>
      <td><strong>Mode ${mode.mode}</strong></td>
      <td>${mode.freqHz.toFixed(2)} Hz</td>
      <td>${mode.nodesLeft.map(node => node.toFixed(3) + "\"").join(", ")}</td>
      <td>${mode.nodesRight.map(node => node.toFixed(3) + "\"").join(", ")}</td>
    </tr>
  `).join("");

  document.getElementById("beamMetrics").innerHTML = `
    <div class="metric-box"><div class="metric-label">Derived Flexural Rigidity (EI)</div><div class="metric-val">${beam.EI_imp.toFixed(1)} lbf·in²</div></div>
    <div class="metric-box"><div class="metric-label">Total Mass</div><div class="metric-val">${beam.totalMass.toFixed(1)} gr</div></div>
    <div class="metric-box"><div class="metric-label">CG from Left End</div><div class="metric-val">${beam.xCG.toFixed(2)} in</div></div>
    <div class="metric-box"><div class="metric-label">CG from Right End</div><div class="metric-val">${beam.xCGRight.toFixed(2)} in</div></div>
  `;
  drawChart(input.L, input.d1, input.d2, input.M1, input.M2, beam.xCG, modes);

  document.getElementById("launchMetrics").innerHTML = `
    <div class="metric-box"><div class="metric-label">Exit Velocity v₀ (at x=0)</div><div class="metric-val">${launch.velocityFps.toFixed(1)} ft/s (${launch.velocityMs.toFixed(1)} m/s)</div></div>
    <div class="metric-box"><div class="metric-label">Primary Transit Time t (-L_d → 0)</div><div class="metric-val">${(launch.transitSeconds * 1000).toFixed(2)} ms (${launch.transitSeconds.toFixed(5)} s)</div></div>
    <div class="metric-box"><div class="metric-label">Primary Cycle Frequency (f = c/t)</div><div class="metric-val">${launch.frequencyHz.toFixed(2)} Hz</div></div>
    <div class="metric-box"><div class="metric-label">Plunger Transit Time tₙ</div><div class="metric-val">${launch.nodeTransitSeconds > 0 ? (launch.nodeTransitSeconds * 1000).toFixed(2) + " ms (" + launch.nodeTransitSeconds.toFixed(5) + " s)" : "Invalid (tₙ ≤ 0)"}</div></div>
    <div class="metric-box"><div class="metric-label">Plunger Cycle Frequency (fₙ = c/tₙ)</div><div class="metric-val">${launch.nodeTransitSeconds > 0 ? launch.nodeFrequencyHz.toFixed(2) + " Hz" : "—"}</div></div>
  `;
  document.getElementById("matchedSpineMetrics").innerHTML = `
    <div class="metric-box" style="background:#fff;"><div class="metric-label">Matched Spine for Primary t (f₁ = f = ${launch.frequencyHz.toFixed(1)} Hz)</div><div class="metric-val" style="color:var(--accent);">${Number.isFinite(matchedSpine) ? matchedSpine.toFixed(1) + " thou" : "—"}</div></div>
    <div class="metric-box" style="background:#fff;"><div class="metric-label">Matched Spine for Plunger tₙ (f₁ = fₙ = ${launch.nodeTransitSeconds > 0 ? launch.nodeFrequencyHz.toFixed(1) + " Hz" : "—"})</div><div class="metric-val" style="color:var(--accent);">${Number.isFinite(matchedNodeSpine) ? matchedNodeSpine.toFixed(1) + " thou" : "—"}</div></div>
  `;
  latestSnapshot = snapshot;
}

function drawChart(L, d1, d2, M1, M2, xCG, modesData) {
  const canvas = document.getElementById("plotCanvas");
  const ctx = canvas.getContext("2d");
  const W = canvas.width, H = canvas.height;
  ctx.clearRect(0, 0, W, H);

  const padL = 65, padR = 35, schemTop = 30, plotTop = 165, plotH = 230;
  const plotW = W - padL - padR;
  const xToPx = x => padL + (x / L) * plotW;

  ctx.font = "bold 13px sans-serif";
  ctx.fillStyle = "#0f172a";
  ctx.fillText(`Beam Geometry Schematic (L = ${L.toFixed(2)}")`, padL, 18);

  const beamY = schemTop + 42;
  ctx.fillStyle = "#93c5fd";
  ctx.strokeStyle = "#1e293b";
  ctx.lineWidth = 1.5;
  ctx.fillRect(padL, beamY - 7, plotW, 14);
  ctx.strokeRect(padL, beamY - 7, plotW, 14);

  const x1Px = xToPx(d1), x2Px = xToPx(L - d2);
  ctx.fillStyle = "#ef4444";
  ctx.beginPath(); ctx.arc(x1Px, beamY, 9, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
  ctx.fillStyle = "#991b1b"; ctx.font = "bold 11px sans-serif";
  ctx.fillText(`M₁=${M1}gr (d₁=${d1.toFixed(2)}")`, Math.max(8, x1Px - 20), beamY - 15);

  ctx.fillStyle = "#10b981";
  ctx.beginPath(); ctx.arc(x2Px, beamY, 11, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
  ctx.fillStyle = "#065f46";
  ctx.fillText(`M₂=${M2}gr (d₂=${d2.toFixed(2)}")`, Math.min(W - 140, x2Px - 55), beamY - 15);

  const cgPx = xToPx(xCG);
  ctx.fillStyle = "#f59e0b";
  ctx.beginPath();
  ctx.moveTo(cgPx, beamY + 9); ctx.lineTo(cgPx - 6, beamY + 20); ctx.lineTo(cgPx + 6, beamY + 20);
  ctx.closePath(); ctx.fill(); ctx.stroke();
  ctx.fillStyle = "#b45309";
  ctx.fillText(`CG (${xCG.toFixed(2)}")`, cgPx - 25, beamY + 33);

  ctx.fillStyle = "#0f172a"; ctx.font = "bold 13px sans-serif";
  ctx.fillText("Normalized Elastic Mode Shapes & Node Locations", padL, plotTop - 15);

  const zeroY = plotTop + plotH / 2;
  const yToPx = y => zeroY - y * (plotH * 0.44);

  ctx.strokeStyle = "#cbd5e1"; ctx.lineWidth = 1;
  ctx.strokeRect(padL, plotTop, plotW, plotH);
  ctx.setLineDash([4, 4]);
  ctx.beginPath(); ctx.moveTo(padL, zeroY); ctx.lineTo(padL + plotW, zeroY); ctx.stroke();
  ctx.setLineDash([]);

  ctx.fillStyle = "#475569"; ctx.font = "11px sans-serif";
  for (let i = 0; i <= 4; i++) {
    const xVal = (i / 4) * L;
    const px = xToPx(xVal);
    ctx.beginPath(); ctx.moveTo(px, plotTop + plotH); ctx.lineTo(px, plotTop + plotH + 5); ctx.stroke();
    ctx.fillText(`${xVal.toFixed(1)}"`, px - 14, plotTop + plotH + 18);
  }
  ctx.fillText("Position from Left End x (inches)", padL + plotW / 2 - 75, H - 6);

  const colors = ["#2563eb", "#d97706"];
  modesData.forEach((m, idx) => {
    const col = colors[idx % colors.length];
    ctx.strokeStyle = col; ctx.lineWidth = 2.4;
    ctx.beginPath();
    m.xs.forEach((x, j) => {
      const px = xToPx(x), py = yToPx(m.wNorm[j]);
      if (j === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    });
    ctx.stroke();

    m.nodesLeft.forEach(nx => {
      const npx = xToPx(nx);
      ctx.fillStyle = col; ctx.strokeStyle = "#0f172a"; ctx.lineWidth = 1.5;
      ctx.beginPath(); ctx.arc(npx, zeroY, 5.5, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
    });

    ctx.fillStyle = col; ctx.font = "bold 12px sans-serif";
    ctx.fillText(`■ Mode ${m.mode} (${m.freqHz.toFixed(1)} Hz)`, padL + 12 + idx * 170, plotTop + 18);
  });
}

function downloadCSV(rows, filename) {
  if (!rows || rows.length === 0) return;
  const headers = Object.keys(rows[0]);
  const csvLines = [
    headers.join(","),
    ...rows.map(row => headers.map(h => `"${String(row[h] ?? "").replace(/"/g, '""')}"`).join(","))
  ];
  const blob = new Blob([csvLines.join("\n")], { type: "text/csv;charset=utf-8;" });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(url);
}

function renderLogTable() {
  const tbody = document.getElementById("logTableBody");
  if (loggedRuns.length === 0) {
    tbody.innerHTML = `<tr><td colspan="14" style="color:var(--muted); text-align:center;">No runs logged yet. Tap "+ Log Current Run" to record a setup.</td></tr>`;
    return;
  }
  tbody.innerHTML = loggedRuns.map((r, i) => `
    <tr>
      <td><strong>#${i + 1}</strong></td>
      <td>${r.L_in}</td>
      <td>${r.rho_gr_in}</td>
      <td>${r.M1_gr} / ${r.M2_gr}</td>
      <td>${r.spine_thou}</td>
      <td>${r.total_mass_gr}</td>
      <td>${r.cg_left_in}</td>
      <td>${r.mode1_hz}</td>
      <td>${r.mode2_hz}</td>
      <td>${r.v0_fps}</td>
      <td>${r.tn_ms || "—"}</td>
      <td>${r.matched_spine_tn_thou || "—"}</td>
      <td><button type="button" class="danger" onclick="removeRun(${i})">✕</button></td>
    </tr>
  `).join("");
}
