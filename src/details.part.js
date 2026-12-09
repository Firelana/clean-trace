  /* ======================================================================
   * DETAIL LAYER
   * Small features (dots, thin lines, glints, holes, small marks) are found
   * with a colour morphological top-hat: anything narrower than the
   * structuring element differs from its opening/closing. Each feature gets
   * an unmixed true colour, sub-pixel coverage and its own clean vector form;
   * it is removed (inpainted) from the base image so the base segmentation
   * is not fragmented by it. Features that are attached to a larger shape of
   * the same colour (corner tips, channels, gaps) are NOT separated: they are
   * marked as protected so the base cleanup cannot erase them.
   * ==================================================================== */
  function minMaxFilter(src, w, h, r, isMax) {
    var tmp = new Float32Array(w * h), out = new Float32Array(w * h), x, y, k, v, m;
    for (y = 0; y < h; y++) for (x = 0; x < w; x++) {
      m = isMax ? -Infinity : Infinity;
      for (k = Math.max(0, x - r); k <= Math.min(w - 1, x + r); k++) { v = src[y * w + k]; if (isMax ? v > m : v < m) m = v; }
      tmp[y * w + x] = m;
    }
    for (x = 0; x < w; x++) for (y = 0; y < h; y++) {
      m = isMax ? -Infinity : Infinity;
      for (k = Math.max(0, y - r); k <= Math.min(h - 1, y + r); k++) { v = tmp[k * w + x]; if (isMax ? v > m : v < m) m = v; }
      out[y * w + x] = m;
    }
    return out;
  }
  function deltaE(r1, g1, b1, r2, g2, b2) {
    var a = [0, 0, 0], b = [0, 0, 0];
    rgb2lab(Math.round(r1), Math.round(g1), Math.round(b1), a); rgb2lab(Math.round(r2), Math.round(g2), Math.round(b2), b);
    return Math.sqrt(dist2(a, b[0], b[1], b[2]));
  }

  function detectDetails(rgba, opaque, w, h, opts) {
    var n = w * h, R = opts.detailRadius || 3, i, c, x, y, k;
    var ch = [new Float32Array(n), new Float32Array(n), new Float32Array(n)];
    for (i = 0; i < n; i++) for (c = 0; c < 3; c++) ch[c][i] = rgba[i * 4 + c];
    // per-channel opening (removes bright features) and closing (removes dark features)
    var bg = [new Float32Array(n), new Float32Array(n), new Float32Array(n)];
    for (c = 0; c < 3; c++) {
      var op = minMaxFilter(minMaxFilter(ch[c], w, h, R, false), w, h, R, true);
      var cl = minMaxFilter(minMaxFilter(ch[c], w, h, R, true), w, h, R, false);
      for (i = 0; i < n; i++) { var dO = ch[c][i] - op[i], dC = cl[i] - ch[c][i]; bg[c][i] = dO >= dC ? op[i] : cl[i]; }
    }
    // noise level from flat areas (median abs Laplacian on luminance)
    var lap = [];
    for (y = 1; y < h - 1; y += 2) for (x = 1; x < w - 1; x += 2) {
      i = y * w + x; var lum = function (j) { return 0.3 * rgba[j * 4] + 0.59 * rgba[j * 4 + 1] + 0.11 * rgba[j * 4 + 2]; };
      lap.push(Math.abs(4 * lum(i) - lum(i - 1) - lum(i + 1) - lum(i - w) - lum(i + w)));
    }
    lap.sort(function (a, b) { return a - b; });
    var noise = lap.length ? lap[Math.floor(lap.length * 0.5)] / 1.5 : 0;
    var Thi = opts.detailThreshold != null ? opts.detailThreshold : Math.max(9, 2.2 * noise), Tlo = Thi * 0.55;
    var TH = new Float32Array(n);
    for (i = 0; i < n; i++) {
      if (!opaque[i]) continue;
      var dr = ch[0][i] - bg[0][i], dg = ch[1][i] - bg[1][i], db = ch[2][i] - bg[2][i];
      if (dr * dr + dg * dg + db * db < 16) continue;
      TH[i] = deltaE(ch[0][i], ch[1][i], ch[2][i], bg[0][i], bg[1][i], bg[2][i]);
    }
    // quick palette of dominant flat colours (for snapping thin-feature colours)
    var hist = {}, pal = [];
    for (i = 0; i < n; i += 2) {
      if (!opaque[i] || TH[i] > 3) continue;
      var key = (rgba[i * 4] >> 3) + ',' + (rgba[i * 4 + 1] >> 3) + ',' + (rgba[i * 4 + 2] >> 3);
      var e = hist[key] || (hist[key] = [0, 0, 0, 0]); e[0] += rgba[i * 4]; e[1] += rgba[i * 4 + 1]; e[2] += rgba[i * 4 + 2]; e[3]++;
    }
    Object.keys(hist).forEach(function (kk) { var e = hist[kk]; if (e[3] >= Math.max(6, n * 0.00005)) pal.push([e[0] / e[3], e[1] / e[3], e[2] / e[3], e[3]]); });

    // hysteresis components (8-connected)
    var comp = new Int32Array(n).fill(-1), q = new Int32Array(n), comps = [];
    for (var s0 = 0; s0 < n; s0++) {
      if (comp[s0] >= 0 || TH[s0] < Thi) continue;
      var hd = 0, tl = 0, id = comps.length; q[tl++] = s0; comp[s0] = id;
      while (hd < tl) {
        var p = q[hd++]; x = p % w; y = (p - x) / w;
        for (var dy = -1; dy <= 1; dy++) for (var dx = -1; dx <= 1; dx++) {
          var xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= w || yy >= h) continue;
          var j = yy * w + xx; if (comp[j] < 0 && TH[j] >= Tlo) { comp[j] = id; q[tl++] = j; }
        }
      }
      comps.push(Array.prototype.slice.call(q, 0, tl));
    }
    // expand each component by 1px to include its faint anti-aliased rim
    var rim = new Int32Array(n).fill(-1);
    comps.forEach(function (px, id) {
      px.forEach(function (p) {
        var x = p % w, y = (p - x) / w;
        for (var dy = -1; dy <= 1; dy++) for (var dx = -1; dx <= 1; dx++) {
          var xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= w || yy >= h) continue;
          var j = yy * w + xx; if (comp[j] < 0 && rim[j] < 0 && TH[j] > 2 && opaque[j]) rim[j] = id;
        }
      });
    });
    var rimList = comps.map(function () { return []; });
    for (i = 0; i < n; i++) if (rim[i] >= 0) rimList[rim[i]].push(i);

    var details = [], protect = new Uint8Array(n), inpaint = [];
    comps.forEach(function (core, id) {
      var px = core.concat(rimList[id]);
      // dominant direction of the feature colour relative to its background
      var best = -1, bd = -1;
      core.forEach(function (p) { if (TH[p] > bd) { bd = TH[p]; best = p; } });
      var B0r = bg[0][best], B0g = bg[1][best], B0b = bg[2][best];
      var dmx = [ch[0][best] - B0r, ch[1][best] - B0g, ch[2][best] - B0b], dl = Math.hypot(dmx[0], dmx[1], dmx[2]) || 1;
      // interior pixels (full coverage) exist when the core is >=3px thick somewhere
      var inner = 0, sumI = [0, 0, 0];
      var inSet = {}; core.forEach(function (p) { inSet[p] = 1; });
      core.forEach(function (p) {
        var x = p % w;
        if (inSet[p - 1] && inSet[p + 1] && inSet[p - w] && inSet[p + w] && inSet[p - w - 1] && inSet[p - w + 1] && inSet[p + w - 1] && inSet[p + w + 1] &&
            x > 0 && x < w - 1 && TH[p] > 0.85 * bd) { inner++; sumI[0] += ch[0][p]; sumI[1] += ch[1][p]; sumI[2] += ch[2][p]; }
      });
      var col;
      if (inner >= 2) col = [sumI[0] / inner, sumI[1] / inner, sumI[2] / inner];
      else {
        // thin/tiny: true colour lies further along bg->pixel. Snap to a known colour on that ray,
        // otherwise extrapolate from the estimated peak coverage.
        var snap = null, st = Infinity;
        pal.forEach(function (pc) {
          var vx = pc[0] - B0r, vy = pc[1] - B0g, vz = pc[2] - B0b, t = (vx * dmx[0] + vy * dmx[1] + vz * dmx[2]) / (dl * dl);
          if (t < 0.98 || t > 4) return;
          var ex = vx - dmx[0] * t, ey = vy - dmx[1] * t, ez = vz - dmx[2] * t, err = Math.hypot(ex, ey, ez);
          if (err < 14 + 0.12 * Math.hypot(vx, vy, vz) && t < st) { st = t; snap = pc; }
        });
        if (snap) col = [snap[0], snap[1], snap[2]];
        else {
          var ink0 = 0; core.forEach(function (p) { var d = ((ch[0][p] - bg[0][p]) * dmx[0] + (ch[1][p] - bg[1][p]) * dmx[1] + (ch[2][p] - bg[2][p]) * dmx[2]) / (dl * dl); ink0 += clamp(d, 0, 1); });
          var peak = clamp(Math.sqrt(ink0 / Math.max(1, core.length)) * 1.1, 0.55, 1);
          col = [clamp(B0r + dmx[0] / peak, 0, 255), clamp(B0g + dmx[1] / peak, 0, 255), clamp(B0b + dmx[2] / peak, 0, 255)];
        }
      }
      // coverage per pixel
      var a = {}, ink = 0, amax = 0, cx = 0, cy = 0;
      px.forEach(function (p) {
        var vx = col[0] - bg[0][p], vy = col[1] - bg[1][p], vz = col[2] - bg[2][p], vv = vx * vx + vy * vy + vz * vz;
        if (vv < 1) { a[p] = 0; return; }
        var t = clamp(((ch[0][p] - bg[0][p]) * vx + (ch[1][p] - bg[1][p]) * vy + (ch[2][p] - bg[2][p]) * vz) / vv, 0, 1);
        a[p] = t; ink += t; if (t > amax) amax = t; cx += t * (p % w); cy += t * Math.floor(p / w);
      });
      var contrast = deltaE(col[0], col[1], col[2], B0r, B0g, B0b);
      if (ink < (opts.detailMinInk || 0.6) || contrast < Thi || amax < 0.25) return;
      // attached to a larger same-coloured shape? -> protect, do not separate
      var ringSeen = {}, ringN = 0, same = 0;
      px.forEach(function (p) {
        var x = p % w, y = (p - x) / w;
        for (var dy = -2; dy <= 2; dy++) for (var dx = -2; dx <= 2; dx++) {
          var xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= w || yy >= h) continue;
          var j = yy * w + xx; if (comp[j] === id || rim[j] === id || ringSeen[j]) continue; ringSeen[j] = 1;
          if (!opaque[j]) continue; ringN++;
          if (TH[j] < Tlo && deltaE(ch[0][j], ch[1][j], ch[2][j], col[0], col[1], col[2]) < 16) same++;
        }
      });
      if (same >= Math.max(3, ringN * 0.06)) { px.forEach(function (p) { protect[p] = 1; }); return; }
      details.push({ px: px, a: a, color: col, ink: ink, cx: cx / ink, cy: cy / ink, bg: [B0r, B0g, B0b], contrast: contrast });
      px.forEach(function (p) { inpaint.push(p); });
    });
    // inpaint: base sees the local background instead of the feature
    inpaint.forEach(function (p) { for (var c = 0; c < 3; c++) rgba[p * 4 + c] = bg[c][p]; });
    return { details: details, protect: protect, noise: noise, Thi: Thi };
  }

  // Vectorise detected details: exact ellipse for small compact blobs,
  // constant-width centreline stroke for thin features, coverage trace otherwise.
  function vectoriseDetails(det, w, h, S) {
    var out = [];
    det.forEach(function (d) {
      var x0 = w, y0 = h, x1 = -1, y1 = -1;
      d.px.forEach(function (p) { var x = p % w, y = (p - x) / w; if (x < x0) x0 = x; if (x > x1) x1 = x; if (y < y0) y0 = y; if (y > y1) y1 = y; });
      var color = hex(d.color[0], d.color[1], d.color[2]);
      // second moments of the coverage
      var mxx = 0, myy = 0, mxy = 0;
      d.px.forEach(function (p) { var t = d.a[p]; if (!t) return; var dx = p % w - d.cx, dy = Math.floor(p / w) - d.cy; mxx += t * dx * dx; myy += t * dy * dy; mxy += t * dx * dy; });
      mxx = mxx / d.ink + 1 / 12; myy = myy / d.ink + 1 / 12; mxy /= d.ink; // + pixel-box variance
      var tr = mxx + myy, det2 = Math.sqrt(Math.max(0, (mxx - myy) * (mxx - myy) / 4 + mxy * mxy));
      var l1 = tr / 2 + det2, l2 = Math.max(1e-6, tr / 2 - det2), ra = 2 * Math.sqrt(l1), rb = 2 * Math.sqrt(l2);
      var ellArea = Math.PI * ra * rb, phi = 0.5 * Math.atan2(2 * mxy, mxx - myy);
      var elong = ra / rb;
      // 1. compact blob that the moment ellipse explains -> exact ellipse
      if (elong < 2.2 && Math.abs(ellArea - d.ink) / d.ink < 0.35 && Math.max(ra, rb) < 5.5) {
        var sc = Math.sqrt(d.ink / ellArea); ra *= sc; rb *= sc; // preserve the measured ink exactly
        out.push({ kind: 'fill', color: color, d: ellipsePath(d.cx + 0.5, d.cy + 0.5, ra, rb, phi), anchors: 4, ink: d.ink });
        return;
      }
      // 2. thin feature -> stroke
      var bw = x1 - x0 + 3, bh = y1 - y0 + 3, m = new Uint8Array(bw * bh), len = 0;
      d.px.forEach(function (p) { if (d.a[p] >= 0.3) { var x = p % w, y = (p - x) / w; m[(y - y0 + 1) * bw + (x - x0 + 1)] = 1; } });
      var sk = thinZS(m, bw, bh), paths = traceSkeleton(sk, bw, bh);
      paths.forEach(function (pl) { len += pl.pts.length; });
      var width = d.ink / Math.max(1, len);
      if (len >= 6 && width <= 2.4 && len > 3 * width) {
        var ds = [], anchors = 0;
        paths.forEach(function (pl) {
          if (pl.pts.length < 3) return;
          // sub-pixel centre: coverage-weighted mean across the line at each skeleton point
          var P = pl.pts.map(function (pt) {
            var gx = pt[0] + x0 - 1, gy = pt[1] + y0 - 1, sx = 0, sy = 0, sw = 0;
            for (var ey = -2; ey <= 2; ey++) for (var ex = -2; ex <= 2; ex++) { var j = (gy + ey) * w + gx + ex, t = d.a[j]; if (t) { sx += t * (gx + ex); sy += t * (gy + ey); sw += t; } }
            return sw ? { x: sx / sw + 0.5, y: sy / sw + 0.5 } : { x: gx + 0.5, y: gy + 0.5 };
          });
          for (var pass = 0; pass < 2; pass++) P = P.map(function (pt, k) { var a = P[k - 1], b = P[k + 1]; if (pl.closed) { a = P[(k - 1 + P.length) % P.length]; b = P[(k + 1) % P.length]; } return a && b ? { x: (a.x + 2 * pt.x + b.x) / 4, y: (a.y + 2 * pt.y + b.y) / 4 } : pt; });
          var nP = P.length, fit = [];
          var t1 = unitV(P[Math.min(2, nP - 1)].x - P[0].x, P[Math.min(2, nP - 1)].y - P[0].y), t2 = unitV(P[Math.max(0, nP - 3)].x - P[nP - 1].x, P[Math.max(0, nP - 3)].y - P[nP - 1].y);
          if (pl.closed) { P = P.concat([P[0]]); nP++; t1 = unitV(P[1].x - P[nP - 2].x, P[1].y - P[nP - 2].y); t2 = { x: -t1.x, y: -t1.y }; }
          if (nP < 2) return;
          fitCubic(P, 0, nP - 1, t1, t2, 0.45, fit, 0);
          var s = 'M' + f(fit[0].p0.x) + ' ' + f(fit[0].p0.y);
          fit.forEach(function (sg) { s += 'C' + f(sg.c1.x) + ' ' + f(sg.c1.y) + ' ' + f(sg.c2.x) + ' ' + f(sg.c2.y) + ' ' + f(sg.p1.x) + ' ' + f(sg.p1.y); });
          if (pl.closed) s += 'Z';
          ds.push(s); anchors += fit.length + (pl.closed ? 0 : 1);
        });
        if (ds.length) { out.push({ kind: 'stroke', color: color, d: ds, width: Math.max(0.5, width), anchors: anchors, ink: d.ink }); return; }
      }
      // 3. general small shape: trace the coverage at the threshold that keeps the measured ink
      var PAD = 3, cw = x1 - x0 + 1 + 2 * PAD, chh = y1 - y0 + 1 + 2 * PAD, cov = new Float32Array(cw * chh);
      d.px.forEach(function (p) { var x = p % w, y = (p - x) / w; cov[(y - y0 + PAD) * cw + (x - x0 + PAD)] = d.a[p]; });
      var SS = Math.max(4, S), W2 = cw * SS, H2 = chh * SS, up = new Float32Array(W2 * H2);
      for (var Y = 0; Y < H2; Y++) {
        var fy = (Y + 0.5) / SS - 0.5, iy = Math.floor(fy), ty = fy - iy, ya = clamp(iy, 0, chh - 1), yb = clamp(iy + 1, 0, chh - 1);
        for (var X = 0; X < W2; X++) {
          var fx = (X + 0.5) / SS - 0.5, ix = Math.floor(fx), tx = fx - ix, xa = clamp(ix, 0, cw - 1), xb = clamp(ix + 1, 0, cw - 1);
          up[Y * W2 + X] = (cov[ya * cw + xa] * (1 - tx) + cov[ya * cw + xb] * tx) * (1 - ty) + (cov[yb * cw + xa] * (1 - tx) + cov[yb * cw + xb] * tx) * ty;
        }
      }
      var target = d.ink * SS * SS, lo = 0.05, hi = 0.95, th = 0.5;
      for (var it = 0; it < 18; it++) { th = (lo + hi) / 2; var cnt = 0; for (var q2 = 0; q2 < up.length; q2++) if (up[q2] >= th) cnt++; if (cnt > target) lo = th; else hi = th; }
      var bmp = new Uint8Array(W2 * H2); for (var q3 = 0; q3 < up.length; q3++) bmp[q3] = up[q3] >= th ? 1 : 0;
      var pl2 = Potrace.traceBitmap(bmp, W2, H2, { turdsize: 2, alphamax: 1.0, opttolerance: 0.25 * SS, optcurve: true, turnpolicy: 'minority' });
      var sh = buildShapes(pl2, SS, x0 - PAD, y0 - PAD);
      if (!sh.length) return;
      out.push({ kind: 'fill', color: color, d: sh.map(function (s) { return s.d; }).join(''), anchors: sh.reduce(function (s, v) { return s + v.anchors; }, 0), ink: d.ink });
    });
    // bigger features first, smaller on top (glint above pupil, etc.)
    out.sort(function (a, b) { return b.ink - a.ink; });
    return out;
  }
  function unitV(a, b) { var l = Math.hypot(a, b) || 1; return { x: a / l, y: b / l }; }
  function ellipsePath(cx, cy, a, b, phi) {
    var cs = Math.cos(phi), sn = Math.sin(phi), K = 0.5522847498;
    function W(u, v) { return f(cx + u * cs - v * sn) + ' ' + f(cy + u * sn + v * cs); }
    return 'M' + W(a, 0) + 'C' + W(a, b * K) + ' ' + W(a * K, b) + ' ' + W(0, b) + 'C' + W(-a * K, b) + ' ' + W(-a, b * K) + ' ' + W(-a, 0) +
      'C' + W(-a, -b * K) + ' ' + W(-a * K, -b) + ' ' + W(0, -b) + 'C' + W(a * K, -b) + ' ' + W(a, -b * K) + ' ' + W(a, 0) + 'Z';
  }

