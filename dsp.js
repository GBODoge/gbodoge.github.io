// dsp.js – Signalverarbeitung für die Puls-App (läuft im Browser und in Node)
// Prinzip (Photoplethysmographie): Mit jedem Herzschlag ist kurz mehr Blut im Finger,
// dadurch kommt etwas weniger Blitzlicht durch → die mittlere Helligkeit pulsiert mit.
(function (root) {
  'use strict';
  const FS = 30; // Ziel-Abtastrate nach dem Resampling (Hz)

  // Biquad-Koeffizienten (RBJ Audio-EQ-Cookbook)
  function biquad(type, fc, q) {
    const w0 = 2 * Math.PI * fc / FS, cs = Math.cos(w0), al = Math.sin(w0) / (2 * q);
    const b0 = type === 'lp' ? (1 - cs) / 2 : (1 + cs) / 2;
    const b1 = type === 'lp' ? 1 - cs : -(1 + cs);
    const a0 = 1 + al;
    return { b0: b0 / a0, b1: b1 / a0, b2: b0 / a0, a1: -2 * cs / a0, a2: (1 - al) / a0 };
  }
  // Durchlassbereich 0,65–4 Hz ≈ 39–240 Schläge/min
  const HP = biquad('hp', 0.65, Math.SQRT1_2);
  const LP = biquad('lp', 4.0, Math.SQRT1_2);

  function runBiquad(c, x) {
    const y = new Float64Array(x.length);
    let x1 = 0, x2 = 0, y1 = 0, y2 = 0;
    for (let i = 0; i < x.length; i++) {
      const v = c.b0 * x[i] + c.b1 * x1 + c.b2 * x2 - c.a1 * y1 - c.a2 * y2;
      x2 = x1; x1 = x[i]; y2 = y1; y1 = v; y[i] = v;
    }
    return y;
  }

  // Vorwärts + rückwärts filtern = keine Phasenverschiebung (Spitzen bleiben an Ort und Stelle)
  function bandpass(x) {
    const n = x.length, p = Math.min(FS, n - 1);
    const ext = new Float64Array(n + 2 * p);
    for (let i = 0; i < p; i++) ext[i] = 2 * x[0] - x[p - i];
    ext.set(x, p);
    for (let i = 0; i < p; i++) ext[p + n + i] = 2 * x[n - 1] - x[n - 2 - i];
    let y = ext;
    for (const c of [HP, LP]) {
      y = runBiquad(c, y).reverse();
      y = runBiquad(c, y).reverse();
    }
    return y.slice(p, p + n);
  }

  function detrend(x) {
    const n = x.length;
    let sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (let i = 0; i < n; i++) { sx += i; sy += x[i]; sxx += i * i; sxy += i * x[i]; }
    const den = n * sxx - sx * sx;
    const k = den ? (n * sxy - sx * sy) / den : 0, d = (sy - k * sx) / n;
    const y = new Float64Array(n);
    for (let i = 0; i < n; i++) y[i] = x[i] - (k * i + d);
    return y;
  }

  // Kamerabilder kommen unregelmäßig → linear auf festes 30-Hz-Raster interpolieren
  function resample(ts, vs, t0, t1) {
    const n = Math.floor((t1 - t0) * FS) + 1;
    const out = new Float64Array(n);
    let j = 0;
    for (let i = 0; i < n; i++) {
      const t = t0 + i / FS;
      while (j < ts.length - 2 && ts[j + 1] < t) j++;
      const ta = ts[j], tb = ts[j + 1];
      const f = tb > ta ? Math.min(1, Math.max(0, (t - ta) / (tb - ta))) : 0;
      out[i] = vs[j] + (vs[j + 1] - vs[j]) * f;
    }
    return out;
  }

  // Gefiltertes, invertiertes Signal (Herzschlag = Spitze nach oben)
  function filtered(ts, vs) {
    const t0 = ts[0], t1 = ts[ts.length - 1];
    const y = bandpass(detrend(resample(ts, vs, t0, t1)));
    for (let i = 0; i < y.length; i++) y[i] = -y[i];
    return { t0, y };
  }

  // lokales Maximum der Autokorrelation in der Nähe einer Ziel-Verzögerung
  function peakNear(r, L, lo, hi, w) {
    let best = -1, bv = -Infinity;
    const c = Math.round(L);
    for (let k = Math.max(lo, c - w); k <= Math.min(hi, c + w); k++) {
      if (r[k] >= r[k - 1] && r[k] >= r[k + 1] && r[k] > bv) { bv = r[k]; best = k; }
    }
    return best;
  }

  // Grundperiode per normierter Autokorrelation
  function autocorr(x, prevBpm) {
    const n = x.length;
    const lagMin = Math.floor(FS * 60 / 220);
    const lagMax = Math.min(Math.ceil(FS * 60 / 38), (n >> 1) - 1);
    if (lagMax <= lagMin + 2) return null;
    const r = new Float64Array(lagMax + 2);
    for (let L = lagMin - 1; L <= lagMax + 1; L++) {
      let s = 0, ea = 0, eb = 0;
      for (let i = 0; i + L < n; i++) { const a = x[i], b = x[i + L]; s += a * b; ea += a * a; eb += b * b; }
      r[L] = s / (Math.sqrt(ea * eb) || 1);
    }
    let gmax = -1;
    for (let L = lagMin; L <= lagMax; L++) if (r[L] > gmax) gmax = r[L];
    if (gmax <= 0) return null;
    // erstes lokales Maximum nahe am globalen nehmen → keine halbe Frequenz bei Vielfachen
    let best = -1;
    for (let L = lagMin; L <= lagMax; L++) {
      if (r[L] >= r[L - 1] && r[L] >= r[L + 1] && r[L] >= 0.85 * gmax) { best = L; break; }
    }
    if (best < 0) return null;
    // Ist die halbe Periode fast genauso stark? Dann war das ein Vielfaches → halbieren
    const h = best / 2 >= lagMin ? peakNear(r, best / 2, lagMin, lagMax, 2) : -1;
    if (h > 0 && r[h] >= 0.75 * r[best]) best = h;
    // Bei Mehrdeutigkeit beim zuletzt gemessenen Puls bleiben (verhindert Springen auf ½ oder ×2)
    if (prevBpm) {
      const lp = 60 * FS / prevBpm;
      if (Math.abs(best - lp) / lp > 0.25) {
        const c = peakNear(r, lp, lagMin, lagMax, Math.max(2, Math.round(0.1 * lp)));
        if (c > 0 && r[c] >= 0.8 * r[best]) best = c;
      }
    }
    const a = r[best - 1], b = r[best], c = r[best + 1], d = a - 2 * b + c;
    const lag = best + (d < 0 ? 0.5 * (a - c) / d : 0);
    return { bpm: 60 * FS / lag, q: b, period: lag / FS };
  }

  function refine(y, i) {
    if (i <= 0 || i >= y.length - 1) return i;
    const a = y[i - 1], b = y[i], c = y[i + 1], d = a - 2 * b + c;
    return d < 0 ? i + 0.5 * (a - c) / d : i;
  }

  function findPeaks(y, period) {
    const minDist = Math.max(Math.round(0.6 * period * FS), 5);
    const half = Math.max(Math.round(0.3 * period * FS), 2);
    let sd = 0;
    for (let i = 0; i < y.length; i++) sd += y[i] * y[i];
    sd = Math.sqrt(sd / y.length);
    const pk = [];
    for (let i = 1; i < y.length - 1; i++) {
      if (y[i] < 0.25 * sd || y[i] < y[i - 1] || y[i] <= y[i + 1]) continue;
      let isMax = true;
      const lo = Math.max(0, i - half), hi = Math.min(y.length - 1, i + half);
      for (let k = lo; k <= hi; k++) if (y[k] > y[i]) { isMax = false; break; }
      if (!isMax) continue;
      const last = pk[pk.length - 1];
      if (pk.length && i - last < minDist) { if (y[i] > y[last]) pk[pk.length - 1] = i; continue; }
      pk.push(i);
    }
    return pk;
  }

  function median(a) {
    const s = a.slice().sort((x, y) => x - y), m = s.length >> 1;
    return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
  }

  // ts in Sekunden (aufsteigend), rs/gs = mittlere Rot-/Grünwerte je Kamerabild
  function analyze(ts, rs, gs, prevBpm) {
    if (ts.length < 20) return null;
    const span = ts[ts.length - 1] - ts[0];
    if (span < 4) return null;
    const trim = Math.round(0.5 * FS);
    let best = null;
    for (const [ch, vs] of [['r', rs], ['g', gs]]) {
      const f = filtered(ts, vs);
      const ac = autocorr(f.y.subarray(trim, f.y.length - trim), prevBpm);
      if (ac && (!best || ac.q > best.q)) best = Object.assign(ac, { ch, y: f.y, t0: f.t0 });
    }
    if (!best) return null;
    const peaks = findPeaks(best.y, best.period).map(i => best.t0 + refine(best.y, i) / FS);
    let bpm = best.bpm;
    if (peaks.length >= 4) {
      const ibi = [];
      for (let i = 1; i < peaks.length; i++) ibi.push(peaks[i] - peaks[i - 1]);
      const b2 = 60 / median(ibi);
      if (Math.abs(b2 - bpm) / bpm < 0.12) bpm = (bpm + b2) / 2;
    }
    return { bpm, q: best.q, ch: best.ch, peaks, span };
  }

  const api = { FS, analyze, filtered };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.DSP = api;
})(typeof self !== 'undefined' ? self : this);
