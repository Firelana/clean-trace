/*
 * Clean Trace engine — raster (PNG/JPG) to SVG.
 *
 * Pipeline:
 *   1. Normalise   : working-size image, alpha, sRGB -> CIE Lab
 *   2. Denoise     : edge-preserving bilateral filter in Lab (clustering only)
 *   3. Edges       : Sobel gradient magnitude in Lab (dE per pixel)
 *   4. Colours     : k-means++ on *flat* pixels only (anti-aliased edge pixels are
 *                    excluded so they can never become their own colour), then
 *                    perceptual merge of near-duplicates -> automatic colour count
 *   5. Labelling   : nearest colour; edge pixels may only take a colour that exists
 *                    as a flat region nearby (kills halo/fringe colours)
 *   6. Gradients   : colour bands separated only by soft boundaries are merged into
 *                    one region and filled with a fitted SVG linearGradient
 *   7. Cleanup     : small/low-contrast fragments absorbed into their neighbour
 *   8. Background  : optional removal of the border-connected background
 *   9. Stacking    : layers ordered back-to-front; every layer also covers the area
 *                    of all layers above it -> no gaps or slivers can exist
 *  10. Coverage    : per-pixel anti-alias coverage (colour unmixing) gives each
 *                    layer edge with sub-pixel accuracy; upsampled x S, thresholded
 *  11. Potrace     : optimal polygon + Bezier fitting + curve optimisation
 *  12. SVG         : one <g> per colour, one <path> per shape (outer + its holes)
 */
(function (root) {
  'use strict';

  var Potrace = root.Potrace;
  if (!Potrace && typeof require === 'function') Potrace = require('./vendor/potrace_headless.js');

  /* ------------------------------------------------------------------ colour */
  var LIN = new Float32Array(256);
  for (var i0 = 0; i0 < 256; i0++) {
    var v0 = i0 / 255;
    LIN[i0] = v0 <= 0.04045 ? v0 / 12.92 : Math.pow((v0 + 0.055) / 1.055, 2.4);
  }
  function fLab(t) { return t > 0.008856 ? Math.cbrt(t) : 7.787 * t + 16 / 116; }
  function rgb2lab(r, g, b, out) {
    var lr = LIN[r], lg = LIN[g], lb = LIN[b];
    var x = (lr * 0.4124564 + lg * 0.3575761 + lb * 0.1804375) / 0.95047;
    var y = lr * 0.2126729 + lg * 0.7151522 + lb * 0.0721750;
    var z = (lr * 0.0193339 + lg * 0.1191920 + lb * 0.9503041) / 1.08883;
    var fx = fLab(x), fy = fLab(y), fz = fLab(z);
    out[0] = 116 * fy - 16; out[1] = 500 * (fx - fy); out[2] = 200 * (fy - fz);
    return out;
  }
  function hex(r, g, b) {
    return '#' + [r, g, b].map(function (v) {
      return Math.max(0, Math.min(255, Math.round(v))).toString(16).padStart(2, '0');
    }).join('');
  }
  function lerp(a, b, t) { return a + (b - a) * t; }
  function clamp(v, a, b) { return v < a ? a : v > b ? b : v; }

  // deterministic PRNG so the same image + settings always gives the same SVG
  function rng(seed) {
    var s = seed >>> 0 || 1;
    return function () { s ^= s << 13; s ^= s >>> 17; s ^= s << 5; return (s >>> 0) / 4294967296; };
  }

  /* --------------------------------------------------------------- resample */
  function resizeRGBA(src, sw, sh, dw, dh) {
    // area-average downscale (or bilinear upscale) with premultiplied alpha
    var dst = new Uint8ClampedArray(dw * dh * 4);
    var sx = sw / dw, sy = sh / dh;
    if (sx >= 1 && sy >= 1) {
      for (var y = 0; y < dh; y++) {
        var y0 = y * sy, y1 = y0 + sy;
        for (var x = 0; x < dw; x++) {
          var x0 = x * sx, x1 = x0 + sx;
          var r = 0, g = 0, b = 0, a = 0, wsum = 0;
          for (var yy = Math.floor(y0); yy < Math.ceil(y1); yy++) {
            var wy = Math.min(yy + 1, y1) - Math.max(yy, y0);
            for (var xx = Math.floor(x0); xx < Math.ceil(x1); xx++) {
              var wx = Math.min(xx + 1, x1) - Math.max(xx, x0);
              var w = wx * wy, p = (yy * sw + xx) * 4, al = src[p + 3] / 255;
              r += src[p] * al * w; g += src[p + 1] * al * w; b += src[p + 2] * al * w;
              a += al * w; wsum += w;
            }
          }
          var q = (y * dw + x) * 4;
          if (a > 1e-6) { dst[q] = r / a; dst[q + 1] = g / a; dst[q + 2] = b / a; }
          dst[q + 3] = 255 * a / wsum;
        }
      }
      return dst;
    }
    for (var y2 = 0; y2 < dh; y2++) {
      var fy = clamp((y2 + 0.5) * sy - 0.5, 0, sh - 1), iy = Math.min(sh - 2, Math.floor(fy)), ty = fy - iy;
      if (sh === 1) { iy = 0; ty = 0; }
      for (var x2 = 0; x2 < dw; x2++) {
        var fx = clamp((x2 + 0.5) * sx - 0.5, 0, sw - 1), ix = Math.min(sw - 2, Math.floor(fx)), tx = fx - ix;
        if (sw === 1) { ix = 0; tx = 0; }
        var q2 = (y2 * dw + x2) * 4;
        for (var c = 0; c < 4; c++) {
          var p00 = src[(iy * sw + ix) * 4 + c], p10 = src[(iy * sw + ix + 1) * 4 + c];
          var p01 = src[((iy + 1) * sw + ix) * 4 + c], p11 = src[((iy + 1) * sw + ix + 1) * 4 + c];
          dst[q2 + c] = (p00 * (1 - tx) + p10 * tx) * (1 - ty) + (p01 * (1 - tx) + p11 * tx) * ty;
        }
      }
    }
    return dst;
  }

  /* ------------------------------------------------------------- filtering */
  function bilateralLab(L, A, B, opaque, w, h, passes, sigmaR) {
    var n = w * h, inv2r = 1 / (2 * sigmaR * sigmaR);
    var offs = [], wts = [];
    for (var dy = -2; dy <= 2; dy++) for (var dx = -2; dx <= 2; dx++) {
      var d2 = dx * dx + dy * dy; if (d2 > 5) continue;
      offs.push([dx, dy]); wts.push(Math.exp(-d2 / (2 * 1.5 * 1.5)));
    }
    var cL = Float32Array.from(L), cA = Float32Array.from(A), cB = Float32Array.from(B);
    var nL = new Float32Array(n), nA = new Float32Array(n), nB = new Float32Array(n);
    for (var p = 0; p < passes; p++) {
      for (var y = 0; y < h; y++) for (var x = 0; x < w; x++) {
        var i = y * w + x;
        if (!opaque[i]) { nL[i] = cL[i]; nA[i] = cA[i]; nB[i] = cB[i]; continue; }
        var l0 = cL[i], a0 = cA[i], b0 = cB[i], sl = 0, sa = 0, sb = 0, sw = 0;
        for (var k = 0; k < offs.length; k++) {
          var xx = x + offs[k][0], yy = y + offs[k][1];
          if (xx < 0 || yy < 0 || xx >= w || yy >= h) continue;
          var j = yy * w + xx; if (!opaque[j]) continue;
          var dl = cL[j] - l0, da = cA[j] - a0, db = cB[j] - b0;
          var wt = wts[k] * Math.exp(-(dl * dl + da * da + db * db) * inv2r);
          sl += cL[j] * wt; sa += cA[j] * wt; sb += cB[j] * wt; sw += wt;
        }
        nL[i] = sl / sw; nA[i] = sa / sw; nB[i] = sb / sw;
      }
      var t;
      t = cL; cL = nL; nL = t; t = cA; cA = nA; nA = t; t = cB; cB = nB; nB = t;
    }
    return [cL, cA, cB];
  }

  function sobelLab(L, A, B, w, h) {
    var G = new Float32Array(w * h), chans = [L, A, B];
    for (var y = 0; y < h; y++) {
      var ym = y > 0 ? y - 1 : 0, yp = y < h - 1 ? y + 1 : h - 1;
      for (var x = 0; x < w; x++) {
        var xm = x > 0 ? x - 1 : 0, xp = x < w - 1 ? x + 1 : w - 1, s = 0;
        for (var c = 0; c < 3; c++) {
          var C = chans[c];
          var gx = (C[ym * w + xp] + 2 * C[y * w + xp] + C[yp * w + xp]) - (C[ym * w + xm] + 2 * C[y * w + xm] + C[yp * w + xm]);
          var gy = (C[yp * w + xm] + 2 * C[yp * w + x] + C[yp * w + xp]) - (C[ym * w + xm] + 2 * C[ym * w + x] + C[ym * w + xp]);
          s += gx * gx + gy * gy;
        }
        G[y * w + x] = Math.sqrt(s) / 8;
      }
    }
    return G;
  }

  /* -------------------------------------------------------------- clustering */
  function dist2(c, l, a, b) { var d0 = c[0] - l, d1 = c[1] - a, d2 = c[2] - b; return d0 * d0 + d1 * d1 + d2 * d2; }

  function kmeans(S, K, iters, rand) {
    var m = S.length / 3, centers = [];
    if (m === 0) return centers;
    var first = Math.floor(rand() * m);
    centers.push([S[first * 3], S[first * 3 + 1], S[first * 3 + 2]]);
    var dmin = new Float64Array(m).fill(Infinity);
    while (centers.length < K) {
      var last = centers[centers.length - 1], tot = 0;
      for (var i = 0; i < m; i++) {
        var d = dist2(last, S[i * 3], S[i * 3 + 1], S[i * 3 + 2]);
        if (d < dmin[i]) dmin[i] = d; tot += dmin[i];
      }
      if (tot <= 1e-9) break;
      var r = rand() * tot, acc = 0, pick = m - 1;
      for (var j = 0; j < m; j++) { acc += dmin[j]; if (acc >= r) { pick = j; break; } }
      centers.push([S[pick * 3], S[pick * 3 + 1], S[pick * 3 + 2]]);
    }
    var k = centers.length, assign = new Int32Array(m), counts = new Float64Array(k);
    for (var it = 0; it < iters; it++) {
      var sums = new Float64Array(k * 3); counts.fill(0);
      for (var i2 = 0; i2 < m; i2++) {
        var l = S[i2 * 3], a = S[i2 * 3 + 1], b = S[i2 * 3 + 2], best = 0, bd = Infinity;
        for (var c = 0; c < k; c++) { var dd = dist2(centers[c], l, a, b); if (dd < bd) { bd = dd; best = c; } }
        assign[i2] = best; counts[best]++; sums[best * 3] += l; sums[best * 3 + 1] += a; sums[best * 3 + 2] += b;
      }
      for (var c2 = 0; c2 < k; c2++) if (counts[c2] > 0) {
        centers[c2] = [sums[c2 * 3] / counts[c2], sums[c2 * 3 + 1] / counts[c2], sums[c2 * 3 + 2] / counts[c2]];
      }
    }
    return centers.map(function (c, idx) { return { lab: c, n: counts[idx] }; }).filter(function (c) { return c.n > 0; });
  }

  function mergeClusters(cl, thr) {
    // agglomerative: repeatedly merge the closest pair while closer than thr (dE76)
    cl = cl.slice();
    for (;;) {
      var bi = -1, bj = -1, bd = Infinity;
      for (var i = 0; i < cl.length; i++) for (var j = i + 1; j < cl.length; j++) {
        var d = Math.sqrt(dist2(cl[i].lab, cl[j].lab[0], cl[j].lab[1], cl[j].lab[2]));
        if (d < bd) { bd = d; bi = i; bj = j; }
      }
      if (bi < 0 || bd >= thr) break;
      var a = cl[bi], b = cl[bj], n = a.n + b.n;
      cl[bi] = { lab: [0, 1, 2].map(function (q) { return (a.lab[q] * a.n + b.lab[q] * b.n) / n; }), n: n };
      cl.splice(bj, 1);
    }
    return cl;
  }

  /* ---------------------------------------------------------- union / find */
  function UF(n) { this.p = new Int32Array(n); for (var i = 0; i < n; i++) this.p[i] = i; }
  UF.prototype.find = function (x) { var p = this.p; while (p[x] !== x) { p[x] = p[p[x]]; x = p[x]; } return x; };
  UF.prototype.union = function (a, b) { a = this.find(a); b = this.find(b); if (a !== b) this.p[b] = a; return a; };

  /* --------------------------------------------------- connected components */
  // Absorb components smaller than their area threshold into the neighbouring label
  // with which they share the longest boundary. Contrast-aware: distinct marks
  // (e.g. a tiny TM, a catchlight) survive at a much smaller size than noise.
  var PROTECT = null;
  function absorbSmall(lab, w, h, colorsLab, minLow, minHigh, rounds) {
    var n = w * h, comp = new Int32Array(n), queue = new Int32Array(n), changed = 0;
    for (var round = 0; round < rounds; round++) {
      comp.fill(-1);
      var nc = 0, any = false;
      for (var s = 0; s < n; s++) {
        if (comp[s] >= 0 || lab[s] < 0) continue;
        var L = lab[s], head = 0, tail = 0; queue[tail++] = s; comp[s] = nc;
        var nb = {}, area = 0;
        while (head < tail) {
          var i = queue[head++]; area++;
          var x = i % w, y = (i - x) / w;
          var ns = [x > 0 ? i - 1 : -1, x < w - 1 ? i + 1 : -1, y > 0 ? i - w : -1, y < h - 1 ? i + w : -1];
          for (var k = 0; k < 4; k++) {
            var j = ns[k]; if (j < 0) continue;
            if (lab[j] === L) { if (comp[j] < 0) { comp[j] = nc; queue[tail++] = j; } }
            else nb[lab[j]] = (nb[lab[j]] || 0) + 1;
          }
        }
        var prot = 0; if (PROTECT) for (var qp = 0; qp < tail; qp++) if (PROTECT[queue[qp]]) prot++;
        if (area < minLow * 4 && !(prot >= Math.max(1, area * 0.3))) {
          var best = -2, bc = 0;
          for (var key in nb) { if (nb[key] > bc && +key >= 0) { bc = nb[key]; best = +key; } }
          if (best === -2) for (var key2 in nb) { if (nb[key2] > bc) { bc = nb[key2]; best = +key2; } }
          if (best !== -2) {
            var contrast = best >= 0 ? Math.sqrt(dist2(colorsLab[L], colorsLab[best][0], colorsLab[best][1], colorsLab[best][2])) : 100;
            var keep = area < minLow ? (contrast > 30 && area >= minHigh) : contrast >= 9;
            if (!keep) {
              for (var q = 0; q < tail; q++) lab[queue[q]] = best;
              any = true; changed++;
            }
          }
        }
        nc++;
      }
      if (!any) break;
    }
    return changed;
  }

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
    // background = the WHOLE opened colour or the WHOLE closed colour (never a per-channel mix,
    // which would invent colours that exist nowhere in the image)
    var bg = [new Float32Array(n), new Float32Array(n), new Float32Array(n)], OP = [], CL = [];
    for (c = 0; c < 3; c++) {
      OP.push(minMaxFilter(minMaxFilter(ch[c], w, h, R, false), w, h, R, true));
      CL.push(minMaxFilter(minMaxFilter(ch[c], w, h, R, true), w, h, R, false));
    }
    for (i = 0; i < n; i++) {
      var eo = 0, ec = 0;
      for (c = 0; c < 3; c++) { var a1 = ch[c][i] - OP[c][i], a2 = CL[c][i] - ch[c][i]; eo += a1 * a1; ec += a2 * a2; }
      var useO = eo >= ec;
      for (c = 0; c < 3; c++) bg[c][i] = useO ? OP[c][i] : CL[c][i];
    }
    // noise level from flat areas (median abs Laplacian on luminance)
    var lap = [];
    for (y = 1; y < h - 1; y += 2) for (x = 1; x < w - 1; x += 2) {
      i = y * w + x; var lum = function (j) { return 0.3 * rgba[j * 4] + 0.59 * rgba[j * 4 + 1] + 0.11 * rgba[j * 4 + 2]; };
      lap.push(Math.abs(4 * lum(i) - lum(i - 1) - lum(i + 1) - lum(i - w) - lum(i + w)));
    }
    lap.sort(function (a, b) { return a - b; });
    var noise = lap.length ? lap[Math.floor(lap.length * 0.5)] / 1.5 : 0;
    var TH = new Float32Array(n);
    for (i = 0; i < n; i++) {
      if (!opaque[i]) continue;
      var dr = ch[0][i] - bg[0][i], dg = ch[1][i] - bg[1][i], db = ch[2][i] - bg[2][i];
      if (dr * dr + dg * dg + db * db < 16) continue;
      TH[i] = deltaE(ch[0][i], ch[1][i], ch[2][i], bg[0][i], bg[1][i], bg[2][i]);
    }
    // ringing level: compression noise lives next to strong edges, so measure the top-hat
    // response there (2-4px from a strong edge). Clean renders give ~0, JPEGs 5-20.
    var gmag = new Float32Array(n);
    for (y = 1; y < h - 1; y++) for (x = 1; x < w - 1; x++) {
      i = y * w + x; var gx = 0, gy = 0;
      for (c = 0; c < 3; c++) { gx += Math.abs(ch[c][i + 1] - ch[c][i - 1]); gy += Math.abs(ch[c][i + w] - ch[c][i - w]); }
      gmag[i] = gx + gy;
    }
    var strong = new Uint8Array(n); for (i = 0; i < n; i++) if (gmag[i] > 240) strong[i] = 1;
    var near4 = minMaxFilter(Float32Array.from(strong), w, h, 4, true), near1 = minMaxFilter(Float32Array.from(strong), w, h, 1, true), near2 = minMaxFilter(Float32Array.from(strong), w, h, 2, true);
    var ring = [];
    for (i = 0; i < n; i += 1) if (near4[i] && !near1[i] && opaque[i]) ring.push(TH[i]);
    ring.sort(function (a, b) { return a - b; });
    var ringing = ring.length > 50 ? ring[Math.floor(ring.length * 0.8)] : 0;
    var Thi = opts.detailThreshold != null ? opts.detailThreshold : Math.max(9, 2.2 * noise, 1.6 * ringing), Tlo = Thi * 0.55;
    // quick palette of dominant flat colours (for snapping thin-feature colours)
    var hist = {}, pal = [];
    for (i = 0; i < n; i += 2) {
      if (!opaque[i] || TH[i] > 3) continue;
      var key = (rgba[i * 4] >> 3) + ',' + (rgba[i * 4 + 1] >> 3) + ',' + (rgba[i * 4 + 2] >> 3);
      var e = hist[key] || (hist[key] = [0, 0, 0, 0]); e[0] += rgba[i * 4]; e[1] += rgba[i * 4 + 1]; e[2] += rgba[i * 4 + 2]; e[3]++;
    }
    Object.keys(hist).forEach(function (kk) { var e = hist[kk]; if (e[3] >= Math.max(6, n * 0.00005)) pal.push([e[0] / e[3], e[1] / e[3], e[2] / e[3], e[3]]); });

    // a feature is ONE colour: neighbours join only if their change vs. background points the same way
    function sameDir(i, j) {
      var a0 = ch[0][i] - bg[0][i], a1 = ch[1][i] - bg[1][i], a2 = ch[2][i] - bg[2][i];
      var b0 = ch[0][j] - bg[0][j], b1 = ch[1][j] - bg[1][j], b2 = ch[2][j] - bg[2][j];
      var la = Math.hypot(a0, a1, a2), lb = Math.hypot(b0, b1, b2); if (la < 1 || lb < 1) return true;
      // same feature at different coverage => the weaker change is a scaled copy of the stronger one
      var big = la >= lb ? [a0, a1, a2, la] : [b0, b1, b2, lb], sml = la >= lb ? [b0, b1, b2] : [a0, a1, a2];
      var t = (big[0] * sml[0] + big[1] * sml[1] + big[2] * sml[2]) / (big[3] * big[3]);
      if (t < 0.05) return false;
      var px = sml[0] - big[0] * t, py = sml[1] - big[1] * t, pz = sml[2] - big[2] * t;
      return Math.hypot(px, py, pz) < 10 + 0.1 * big[3];
    }
    // hysteresis components (8-connected)
    var comp = new Int32Array(n).fill(-1), q = new Int32Array(n), comps = [];
    for (var s0 = 0; s0 < n; s0++) {
      if (comp[s0] >= 0 || TH[s0] < Thi) continue;
      var hd = 0, tl = 0, id = comps.length; q[tl++] = s0; comp[s0] = id;
      while (hd < tl) {
        var p = q[hd++]; x = p % w; y = (p - x) / w;
        for (var dy = -1; dy <= 1; dy++) for (var dx = -1; dx <= 1; dx++) {
          var xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= w || yy >= h) continue;
          var j = yy * w + xx; if (comp[j] < 0 && TH[j] >= Tlo && sameDir(p, j)) { comp[j] = id; q[tl++] = j; }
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
          var j = yy * w + xx; if (comp[j] < 0 && rim[j] < 0 && TH[j] > 2 && opaque[j] && sameDir(p, j)) rim[j] = id;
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
          if (t < 0.98 || t > (core.length < 4 ? 1.8 : 3)) return;
          var ex = vx - dmx[0] * t, ey = vy - dmx[1] * t, ez = vz - dmx[2] * t, err = Math.hypot(ex, ey, ez);
          if (err < 10 + 0.06 * Math.hypot(vx, vy, vz) && t < st) { st = t; snap = pc; }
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
      // tiny pieces that are just steps of an anti-aliased edge (pixel = mix of two different
      // opposite neighbours) are not features
      if (ink < 4) {
        var edgeMix = 0;
        core.forEach(function (p) {
          var x = p % w, y = (p - x) / w, hit = false, dirs = [[1, 0], [0, 1], [1, 1], [1, -1]];
          for (var dI = 0; dI < 4 && !hit; dI++) for (var kk = 2; kk <= 3 && !hit; kk++) {
            var xa = x + dirs[dI][0] * kk, ya = y + dirs[dI][1] * kk, xb = x - dirs[dI][0] * kk, yb = y - dirs[dI][1] * kk;
            if (xa < 0 || ya < 0 || xa >= w || ya >= h || xb < 0 || yb < 0 || xb >= w || yb >= h) continue;
            var ja = ya * w + xa, jb = yb * w + xb, vx = ch[0][jb] - ch[0][ja], vy = ch[1][jb] - ch[1][ja], vz = ch[2][jb] - ch[2][ja], vv = vx * vx + vy * vy + vz * vz;
            if (vv < 1600) continue;
            var t = ((ch[0][p] - ch[0][ja]) * vx + (ch[1][p] - ch[1][ja]) * vy + (ch[2][p] - ch[2][ja]) * vz) / vv;
            if (t < 0.1 || t > 0.9) continue;
            var ex = ch[0][p] - ch[0][ja] - t * vx, ey = ch[1][p] - ch[1][ja] - t * vy, ez = ch[2][p] - ch[2][ja] - t * vz;
            if (Math.hypot(ex, ey, ez) < 14 + 0.08 * Math.sqrt(vv)) hit = true;
          }
          if (hit) edgeMix++;
        });
        if (edgeMix >= core.length * 0.6) return;
      }
      // compression overshoot: a sliver hugging a strong edge whose colour exaggerates its own side
      // (pointing AWAY from the colour on the other side of the edge) is ringing, not a feature
      var nearE = 0; core.forEach(function (p) { if (near2[p]) nearE++; });
      if (opts.debugDet && core.length > 10) console.error('cand', (core.reduce(function (a, p) { return a + p % w; }, 0) / core.length).toFixed(0), (core.reduce(function (a, p) { return a + Math.floor(p / w); }, 0) / core.length).toFixed(0), 'nearE', nearE, '/', core.length, 'col', col.map(Math.round), 'bg', [B0r, B0g, B0b].map(Math.round));
      if (nearE >= core.length * 0.6) {
        var oth = [0, 0, 0], on = 0, cx0 = 0, cy0 = 0; core.forEach(function (p) { cx0 += p % w; cy0 += Math.floor(p / w); }); cx0 /= core.length; cy0 /= core.length;
        var rad = 5 + Math.sqrt(core.length);
        for (var yo = Math.max(0, Math.floor(cy0 - rad)); yo <= Math.min(h - 1, Math.ceil(cy0 + rad)); yo++) for (var xo = Math.max(0, Math.floor(cx0 - rad)); xo <= Math.min(w - 1, Math.ceil(cx0 + rad)); xo++) {
          var jo = yo * w + xo; if (comp[jo] >= 0 || TH[jo] > Tlo) continue;
          var dd2 = (ch[0][jo] - B0r) * (ch[0][jo] - B0r) + (ch[1][jo] - B0g) * (ch[1][jo] - B0g) + (ch[2][jo] - B0b) * (ch[2][jo] - B0b);
          if (dd2 < 60 * 60) continue; oth[0] += ch[0][jo]; oth[1] += ch[1][jo]; oth[2] += ch[2][jo]; on++;
        }
        if (on >= 4) {
          var ox = oth[0] / on - B0r, oy = oth[1] / on - B0g, oz = oth[2] / on - B0b, fx = col[0] - B0r, fy = col[1] - B0g, fz = col[2] - B0b;
          var cosO = (ox * fx + oy * fy + oz * fz) / ((Math.hypot(ox, oy, oz) * Math.hypot(fx, fy, fz)) || 1);
          if (opts.debugDet) console.error('overshoot?', cx0.toFixed(0), cy0.toFixed(0), 'cos', cosO.toFixed(2), 'f', Math.hypot(fx, fy, fz).toFixed(0), 'o', Math.hypot(ox, oy, oz).toFixed(0), 'nearE', nearE, core.length);
          if (cosO < -0.2 && Math.hypot(fx, fy, fz) < 0.6 * Math.hypot(ox, oy, oz)) return;
        }
      }
      // JPEG keeps colour at half resolution: on a compressed image, a small colour-only structure
      // next to an edge (little brightness change) is chroma bleed, not a feature
      if (ringing > 2.5 && nearE >= core.length * 0.4) {
        var lf = [0, 0, 0], lb2 = [0, 0, 0]; rgb2lab(Math.round(col[0]), Math.round(col[1]), Math.round(col[2]), lf); rgb2lab(Math.round(B0r), Math.round(B0g), Math.round(B0b), lb2);
        var dLum = Math.abs(lf[0] - lb2[0]);
        if (dLum < 0.45 * contrast || (dLum < 18 && ink > 4 * Math.sqrt(core.length))) return;
      }
      // local variability: the feature must stand out from the colour noise of its own surroundings
      if (ink < 40) {
        var x0r = w, y0r = h, x1r = -1, y1r = -1;
        core.forEach(function (p) { var x = p % w, y = (p - x) / w; if (x < x0r) x0r = x; if (x > x1r) x1r = x; if (y < y0r) y0r = y; if (y > y1r) y1r = y; });
        var acc = [], lb = [0, 0, 0];
        for (var yv = Math.max(0, y0r - 5); yv <= Math.min(h - 1, y1r + 5); yv++) for (var xv = Math.max(0, x0r - 5); xv <= Math.min(w - 1, x1r + 5); xv++) {
          var dxr = Math.max(x0r - xv, xv - x1r, 0), dyr = Math.max(y0r - yv, yv - y1r, 0), dd = Math.max(dxr, dyr);
          if (dd < 2) continue;
          var jv = yv * w + xv; if (!opaque[jv] || comp[jv] >= 0 || gmag[jv] > 120) continue;
          rgb2lab(rgba[jv * 4], rgba[jv * 4 + 1], rgba[jv * 4 + 2], lb); acc.push([lb[0], lb[1], lb[2]]);
        }
        if (acc.length >= 8) {
          // surroundings may legitimately be two clean regions (e.g. a glint on a pupil edge):
          // measure noise as the spread around the nearer of two colour centres
          var c1 = acc[0], c2 = acc[0], dm = -1;
          acc.forEach(function (v) { var d = (v[0] - c1[0]) * (v[0] - c1[0]) + (v[1] - c1[1]) * (v[1] - c1[1]) + (v[2] - c1[2]) * (v[2] - c1[2]); if (d > dm) { dm = d; c2 = v; } });
          for (var it2 = 0; it2 < 5; it2++) {
            var s1 = [0, 0, 0, 0], s2 = [0, 0, 0, 0];
            acc.forEach(function (v) { var d1 = dist2(c1, v[0], v[1], v[2]), d2 = dist2(c2, v[0], v[1], v[2]), t = d1 <= d2 ? s1 : s2; t[0] += v[0]; t[1] += v[1]; t[2] += v[2]; t[3]++; });
            if (s1[3]) c1 = [s1[0] / s1[3], s1[1] / s1[3], s1[2] / s1[3]]; if (s2[3]) c2 = [s2[0] / s2[3], s2[1] / s2[3], s2[2] / s2[3]];
          }
          var n1 = 0; acc.forEach(function (v) { if (dist2(c1, v[0], v[1], v[2]) <= dist2(c2, v[0], v[1], v[2])) n1++; });
          var twoRegions = Math.sqrt(dist2(c1, c2[0], c2[1], c2[2])) > 30 && n1 >= acc.length * 0.2 && n1 <= acc.length * 0.8;
          var v2 = 0, mL = 0, mA = 0, mB = 0;
          acc.forEach(function (v) { mL += v[0]; mA += v[1]; mB += v[2]; }); mL /= acc.length; mA /= acc.length; mB /= acc.length;
          // noise is measured on the region the feature sits on (the one nearest its background colour)
          var bgLab = [0, 0, 0]; rgb2lab(Math.round(B0r), Math.round(B0g), Math.round(B0b), bgLab);
          var own = twoRegions ? (dist2(c1, bgLab[0], bgLab[1], bgLab[2]) <= dist2(c2, bgLab[0], bgLab[1], bgLab[2]) ? c1 : c2) : [mL, mA, mB], cntO = 0;
          acc.forEach(function (v) {
            if (twoRegions) { var o = dist2(c1, v[0], v[1], v[2]) <= dist2(c2, v[0], v[1], v[2]) ? c1 : c2; if (o !== own) return; }
            v2 += dist2(own, v[0], v[1], v[2]); cntO++;
          });
          var sigma = Math.sqrt(v2 / Math.max(1, cntO));
          if (contrast < 3.5 * sigma) return;
        }
      }
      // significance: compression ringing is faint AND tiny; real features are strong or larger
      if (ink * contrast < (opts.detailMinSignificance || 45) || (ink < 3 && contrast < 22)) return;
      // only features clearly smaller than the filter, and of one consistent colour, are separated;
      // bigger / multi-colour structures stay in the base (protected) where segmentation handles them
      var thinOK = true;
      if (ink > (2 * R + 1) * (2 * R + 1) * 1.1) {
        // long thin features (lines, rings) are fine; compact large blobs are not details
        var bw0 = 0, bh0 = 0, xs0 = Infinity, ys0 = Infinity, xe0 = -1, ye0 = -1;
        core.forEach(function (p) { var x = p % w, y = (p - x) / w; if (x < xs0) xs0 = x; if (x > xe0) xe0 = x; if (y < ys0) ys0 = y; if (y > ye0) ye0 = y; });
        bw0 = xe0 - xs0 + 1; bh0 = ye0 - ys0 + 1;
        var fill0 = ink / (bw0 * bh0);
        if (fill0 > 0.35) thinOK = false;
      }
      // thickness: twice the deepest point inside the (coverage >= 0.5) feature
      if (thinOK && ink > 6) {
        var tx0 = w, ty0 = h, tx1 = -1, ty1 = -1;
        px.forEach(function (p) { var x = p % w, y = (p - x) / w; if (x < tx0) tx0 = x; if (x > tx1) tx1 = x; if (y < ty0) ty0 = y; if (y > ty1) ty1 = y; });
        var tw = tx1 - tx0 + 3, thh = ty1 - ty0 + 3, dtm = new Float32Array(tw * thh);
        px.forEach(function (p) { if (a[p] >= 0.5) { var x = p % w, y = (p - x) / w; dtm[(y - ty0 + 1) * tw + (x - tx0 + 1)] = 1e3; } });
        chamfer(dtm, tw, thh);
        var dmax = 0; for (var q4 = 0; q4 < dtm.length; q4++) if (dtm[q4] > dmax) dmax = dtm[q4];
        if (2 * dmax > 2 * R) thinOK = false;
      }
      var bad = 0;
      core.forEach(function (p) { if (!sameDir(best, p)) bad++; });
      if (bad > core.length * 0.15) thinOK = false;
      if (!thinOK) return; // big enough for the base to keep on its own
      // attached to a larger same-coloured shape? -> protect, do not separate
      var ringSeen = {}, ringN = 0, same = 0, soft = 0;
      px.forEach(function (p) {
        var x = p % w, y = (p - x) / w;
        for (var dy = -2; dy <= 2; dy++) for (var dx = -2; dx <= 2; dx++) {
          var xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= w || yy >= h) continue;
          var j = yy * w + xx; if (comp[j] === id || rim[j] === id || ringSeen[j]) continue; ringSeen[j] = 1;
          if (!opaque[j]) continue; ringN++;
          if (TH[j] >= Tlo) continue;
          if (deltaE(ch[0][j], ch[1][j], ch[2][j], col[0], col[1], col[2]) < 16) { same++; continue; }
          // or the body behind a tip: same colour change, at least as strong
          var vx = col[0] - B0r, vy = col[1] - B0g, vz = col[2] - B0b, vv = vx * vx + vy * vy + vz * vz;
          if (vv > 100) {
            var tj = ((ch[0][j] - B0r) * vx + (ch[1][j] - B0g) * vy + (ch[2][j] - B0b) * vz) / vv;
            var pj = Math.hypot(ch[0][j] - B0r - tj * vx, ch[1][j] - B0g - tj * vy, ch[2][j] - B0b - tj * vz);
            if (tj >= 0.85 && pj < 14 + 0.1 * Math.sqrt(vv) * tj) same++;
            else if (tj >= 0.12 && pj < 10 + 0.1 * Math.sqrt(vv)) soft++;
          }
        }
      });
      // the peak of a soft gradient (shading, a fading lip line) has a halo of part-strength pixels
      // around it; a drawn feature drops straight back to its background. Leave gradients to the base.
      if (opts.debugDet) console.error('soft', Math.round(cx / ink), Math.round(cy / ink), soft, '/', ringN);
      if (soft > ringN * (opts.detailSoftMax || 0.15)) return;
      // one flat colour must explain the solid part of the feature; a shaded shape
      // (a lip going from red to dark) is not a single-colour detail
      var fitE = 0, fitN = 0;
      px.forEach(function (p) { var t = a[p]; if (t >= 0.75) { fitE += deltaE(ch[0][p], ch[1][p], ch[2][p], bg[0][p] + t * (col[0] - bg[0][p]), bg[1][p] + t * (col[1] - bg[1][p]), bg[2][p] + t * (col[2] - bg[2][p])); fitN++; } });
      if (opts.debugDet) console.error('fit', Math.round(cx / ink), Math.round(cy / ink), fitN, (fitE / Math.max(1, fitN)).toFixed(1), (fitE / Math.max(1, fitN) / contrast).toFixed(2));
      if (fitN >= 6 && fitE / fitN > (opts.detailFitMax || 11.5)) return;
      if (same >= Math.max(3, ringN * 0.06)) {
        // attached to a same-coloured shape: keep it in the base, and protect it only when it is
        // thin (a tip, gap or channel the base cleanup could otherwise erase)
        var thick0 = 0; core.forEach(function (p) { if (inSet[p - 1] && inSet[p + 1] && inSet[p - w] && inSet[p + w]) thick0++; });
        if (thick0 < core.length * 0.5) px.forEach(function (p) { if (a[p] > 0.3) protect[p] = 1; });
        return;
      }
      details.push({ px: px, a: a, color: col, ink: ink, cx: cx / ink, cy: cy / ink, bg: [B0r, B0g, B0b], contrast: contrast });
      px.forEach(function (p) { inpaint.push(p); });
    });
    // inpaint: base sees the local background instead of the feature. Fill from the outside in,
    // each pixel taking the per-channel median of its already-known neighbours, so a feature that
    // sits on an edge between two regions does not leave a bite in either of them.
    var unknown = new Uint8Array(n); inpaint.forEach(function (p) { unknown[p] = 1; });
    var todo = inpaint.slice(), guard = 0;
    while (todo.length && guard++ < 40) {
      var next = [], upd = [];
      todo.forEach(function (p) {
        var x = p % w, y = (p - x) / w, vals = [[], [], []];
        for (var dy = -1; dy <= 1; dy++) for (var dx = -1; dx <= 1; dx++) {
          if (!dx && !dy) continue; var xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= w || yy >= h) continue;
          var j = yy * w + xx; if (unknown[j]) continue;
          for (var c = 0; c < 3; c++) vals[c].push(rgba[j * 4 + c]);
        }
        if (vals[0].length < 2) { next.push(p); return; }
        upd.push([p, vals.map(function (v) { v.sort(function (a, b) { return a - b; }); return v[v.length >> 1]; })]);
      });
      if (!upd.length) break;
      upd.forEach(function (u) { for (var c = 0; c < 3; c++) rgba[u[0] * 4 + c] = u[1][c]; unknown[u[0]] = 0; });
      todo = next;
    }
    todo.forEach(function (p) { for (var c = 0; c < 3; c++) rgba[p * 4 + c] = bg[c][p]; });
    return { details: details, protect: protect, noise: noise, ringing: ringing, Thi: Thi };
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
      if (!(ra > 0.2 && rb > 0.2)) return;
      if (elong < 2.2 && Math.abs(ellArea - d.ink) / d.ink < 0.35 && Math.max(ra, rb) < 5.5) {
        var sc = Math.sqrt(d.ink / ellArea); ra *= sc; rb *= sc; // preserve the measured ink exactly
        out.push({ kind: 'fill', color: color, d: ellipsePath(d.cx + 0.5, d.cy + 0.5, ra, rb, phi), anchors: 4, ink: d.ink });
        return;
      }
      // 2. thin feature -> stroke
      var bw = x1 - x0 + 3, bh = y1 - y0 + 3, m = new Uint8Array(bw * bh), len = 0;
      d.px.forEach(function (p) { if (d.a[p] >= 0.3) { var x = p % w, y = (p - x) / w; m[(y - y0 + 1) * bw + (x - x0 + 1)] = 1; } });
      var sk = thinZS(m, bw, bh), paths = traceSkeleton(sk, bw, bh);
      // prune spurs: short open branches hanging off a junction are skeleton noise
      if (paths.length > 1) {
        var ends = {}; paths.forEach(function (pl) { if (pl.closed) return; var a0 = pl.pts[0], a1 = pl.pts[pl.pts.length - 1]; [a0, a1].forEach(function (pt) { var k = pt[0] + ',' + pt[1]; ends[k] = (ends[k] || 0) + 1; }); });
        var maxLen = 0; paths.forEach(function (pl) { maxLen = Math.max(maxLen, pl.pts.length); });
        paths = paths.filter(function (pl) {
          if (pl.closed || pl.pts.length >= Math.max(6, maxLen * 0.25)) return true;
          var k0 = pl.pts[0][0] + ',' + pl.pts[0][1], k1 = pl.pts[pl.pts.length - 1][0] + ',' + pl.pts[pl.pts.length - 1][1];
          return !(ends[k0] > 1 || ends[k1] > 1 || pl.pts.length < 4);
        });
      }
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
          var plen = 0; for (var kk = 1; kk < nP; kk++) plen += Math.hypot(P[kk].x - P[kk - 1].x, P[kk].y - P[kk - 1].y);
          if (nP < 2 || plen < 1.5) return;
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

  /* ----------------------------------------------------------- main entry */

  // ---------------------------------------------------------------------------
  // Learned profiles. Each entry is written by the dev-only tuner
  // (tests/learn/learn.js) from reviewed feedback: the image fingerprint it was
  // learned on, and the internal settings that fixed the marked problems
  // without making the benchmark worse. At trace time the nearest profile within
  // MATCH_R is applied; settings the caller passes explicitly always win.
  /*__LEARNED_BEGIN__*/
  var LEARNED = [];
  /*__LEARNED_END__*/
  var MATCH_R = 0.18;
  function fingerprint(rgba, w, h) {
    var step = Math.max(1, Math.round(Math.sqrt(w * h / 120000))), cnt = 0, edge = 0, flat = 0, soft = 0, sat = 0, transp = 0, bins = {};
    for (var y = 0; y < h - step; y += step) for (var x = 0; x < w - step; x += step) {
      var i = (y * w + x) * 4, j = i + step * 4, k = i + step * w * 4; cnt++;
      if (rgba[i + 3] < 128) { transp++; continue; }
      var r = rgba[i], g = rgba[i + 1], b = rgba[i + 2];
      var d = Math.max(Math.abs(r - rgba[j]) + Math.abs(g - rgba[j + 1]) + Math.abs(b - rgba[j + 2]), Math.abs(r - rgba[k]) + Math.abs(g - rgba[k + 1]) + Math.abs(b - rgba[k + 2]));
      if (d > 60) edge++; else if (d < 4) flat++; else if (d < 24) soft++;
      var mx = Math.max(r, g, b), mn = Math.min(r, g, b); sat += mx ? (mx - mn) / mx : 0;
      bins[(r >> 4) << 8 | (g >> 4) << 4 | (b >> 4)] = 1;
    }
    var op = Math.max(1, cnt - transp);
    return [edge / op * 4, flat / op, soft / op, Math.log(1 + Object.keys(bins).length) / Math.log(4097), sat / op, transp / Math.max(1, cnt)].map(function (v) { return Math.round(Math.min(1, v) * 1000) / 1000; });
  }
  function matchProfile(fp) {
    var best = null, bd = Infinity;
    LEARNED.forEach(function (pr) { var d = 0; for (var i = 0; i < fp.length; i++) d += (fp[i] - pr.fp[i]) * (fp[i] - pr.fp[i]); d = Math.sqrt(d / fp.length); if (d < bd) { bd = d; best = pr; } });
    return best && bd <= MATCH_R ? { profile: best, dist: bd } : null;
  }

  function trace(img, opts) {
    var t0 = Date.now();
    opts = opts || {};
    var detail = opts.detail == null ? 0.5 : clamp(opts.detail, 0, 1);
    var smooth = opts.smoothness == null ? 0.5 : clamp(opts.smoothness, 0, 1);
    var userColors = opts.colors && opts.colors !== 'auto' ? Math.round(opts.colors) : 0;
    var removeBg = !!opts.removeBackground;
    var useGrad = opts.gradients !== false;
    var mode = opts.mode || 'auto';
    var progress = opts.onProgress || function () {};

    /* 1. working size */
    var ow = img.width, oh = img.height, maxDim = opts.maxWorkingSize || 1400;
    var scale = Math.min(1, maxDim / Math.max(ow, oh));
    var w = Math.max(1, Math.round(ow * scale)), h = Math.max(1, Math.round(oh * scale));
    var rgba = scale < 1 ? resizeRGBA(img.data, ow, oh, w, h) : new Uint8ClampedArray(img.data);
    var n = w * h;
    progress('Analysing image', 0.05);
    var FP = fingerprint(rgba, w, h), PM = opts.learned === false ? null : matchProfile(FP);
    if (PM) opts = Object.assign({}, PM.profile.params, opts);
    // detail layer: find + separate small features before anything else touches them
    var DET = { details: [], protect: new Uint8Array(n) };
    if (opts.details !== false) {
      var op0 = new Uint8Array(n); for (var i0 = 0; i0 < n; i0++) op0[i0] = rgba[i0 * 4 + 3] >= 128 ? 1 : 0;
      DET = detectDetails(rgba, op0, w, h, opts);
    }
    var PROT = DET.protect; PROTECT = PROT;

    var L0 = new Float32Array(n), A0 = new Float32Array(n), B0 = new Float32Array(n);
    var opaque = new Uint8Array(n), alpha = new Float32Array(n), lab = [0, 0, 0];
    var nTransparent = 0;
    for (var i = 0; i < n; i++) {
      var p = i * 4;
      alpha[i] = rgba[p + 3] / 255;
      opaque[i] = rgba[p + 3] >= 128 ? 1 : 0;
      if (!opaque[i]) nTransparent++;
      rgb2lab(rgba[p], rgba[p + 1], rgba[p + 2], lab);
      L0[i] = lab[0]; A0[i] = lab[1]; B0[i] = lab[2];
    }

    /* 2-3. denoise + edges */
    var sm = bilateralLab(L0, A0, B0, opaque, w, h, 2, 7);
    var L = sm[0], A = sm[1], B = sm[2];
    var G = sobelLab(L, A, B, w, h);
    var FLAT = 2.5;
    progress('Finding colours', 0.15);

    /* 4. colour clustering on flat pixels */
    var flatIdx = [];
    for (var i1 = 0; i1 < n; i1++) if (opaque[i1] && G[i1] < FLAT) flatIdx.push(i1);
    if (flatIdx.length < 200) { flatIdx = []; for (var i2 = 0; i2 < n; i2++) if (opaque[i2]) flatIdx.push(i2); }
    var stride = Math.max(1, Math.floor(flatIdx.length / 60000));
    var m = Math.ceil(flatIdx.length / stride), Smp = new Float32Array(m * 3), si = 0;
    for (var k1 = 0; k1 < flatIdx.length; k1 += stride) {
      var q = flatIdx[k1]; Smp[si * 3] = L[q]; Smp[si * 3 + 1] = A[q]; Smp[si * 3 + 2] = B[q]; si++;
    }
    Smp = Smp.subarray(0, si * 3);
    var rand = rng(12345);
    var clusters;
    var mergeThr = lerp(15, 6, detail);
    if (mode === 'bw') {
      clusters = kmeans(Smp, 2, 20, rand);
    } else if (userColors) {
      clusters = mergeClusters(kmeans(Smp, userColors, 20, rand), 2.5);
    } else {
      clusters = mergeClusters(kmeans(Smp, 24, 16, rand), mergeThr);
      // prune statistically negligible, non-distinct colours
      var total = clusters.reduce(function (s, c) { return s + c.n; }, 0);
      clusters = clusters.filter(function (c, idx) {
        if (c.n >= total * 0.0004 || clusters.length <= 2) return true;
        var nearest = Infinity;
        clusters.forEach(function (o, j) { if (j !== idx) nearest = Math.min(nearest, Math.sqrt(dist2(o.lab, c.lab[0], c.lab[1], c.lab[2]))); });
        return nearest > 25;
      });
    }
    if (!clusters.length) clusters = [{ lab: [50, 0, 0], n: 1 }];
    // Thin-feature colours: hairlines / small marks have no flat pixels, so their
    // colour is invisible to the clustering above. Recover colours that are far
    // from every centre and are not an anti-alias mix of two centres.
    if (mode !== 'bw' && !userColors) {
      for (var rec = 0; rec < 4; rec++) {
        var outl = [], cc = clusters.map(function (c) { return c.lab; }), ccRGB = cc.map(function (c) { return labToRgb(c); });
        for (var io = 0; io < n; io++) {
          if (!opaque[io] || G[io] < FLAT) continue;
          var l = L[io], a = A[io], b = B[io], dm = Infinity, ex = false;
          for (var co = 0; co < cc.length; co++) { var dd = dist2(cc[co], l, a, b); if (dd < dm) dm = dd; }
          if (dm < 28 * 28) continue;
          for (var c1 = 0; c1 < cc.length && !ex; c1++) for (var c2 = c1 + 1; c2 < cc.length; c2++) {
            var vx = cc[c2][0] - cc[c1][0], vy = cc[c2][1] - cc[c1][1], vz = cc[c2][2] - cc[c1][2], vv = vx * vx + vy * vy + vz * vz; if (vv < 1) continue;
            var t = clamp(((l - cc[c1][0]) * vx + (a - cc[c1][1]) * vy + (b - cc[c1][2]) * vz) / vv, 0, 1);
            var ex0 = l - cc[c1][0] - t * vx, ey0 = a - cc[c1][1] - t * vy, ez0 = b - cc[c1][2] - t * vz;
            if (ex0 * ex0 + ey0 * ey0 + ez0 * ez0 < 144) { ex = true; break; }
          }
          if (!ex) {
            // positive evidence required: a RIDGE (line/dot) has the same colour on
            // both opposite sides, and that colour differs from the pixel. An
            // anti-aliased edge has two different sides and is never a ridge.
            var xo = io % w, yo = (io - xo) / w, pr = rgba[io * 4], pg = rgba[io * 4 + 1], pb = rgba[io * 4 + 2], ridge = false;
            var dirs = [[1, 0], [0, 1], [1, 1], [1, -1]];
            for (var di = 0; di < 4 && !ridge; di++) for (var dd2 = 3; dd2 <= 7 && !ridge; dd2 += 2) {
              var xa = xo + dirs[di][0] * dd2, ya = yo + dirs[di][1] * dd2, xb = xo - dirs[di][0] * dd2, yb = yo - dirs[di][1] * dd2;
              if (xa < 0 || ya < 0 || xa >= w || ya >= h || xb < 0 || yb < 0 || xb >= w || yb >= h) continue;
              var ja = (ya * w + xa) * 4, jb = (yb * w + xb) * 4;
              var sab = Math.hypot(rgba[ja] - rgba[jb], rgba[ja + 1] - rgba[jb + 1], rgba[ja + 2] - rgba[jb + 2]);
              var spa = Math.hypot(rgba[ja] - pr, rgba[ja + 1] - pg, rgba[ja + 2] - pb), spb = Math.hypot(rgba[jb] - pr, rgba[jb + 1] - pg, rgba[jb + 2] - pb);
              if (sab < 24 && spa > 60 && spb > 60) {
                // ...and it must not simply be a blend of that side colour with a known colour
                var blend = false, sr = (rgba[ja] + rgba[jb]) / 2, sg = (rgba[ja + 1] + rgba[jb + 1]) / 2, sb2 = (rgba[ja + 2] + rgba[jb + 2]) / 2;
                for (var cb2 = 0; cb2 < ccRGB.length && !blend; cb2++) {
                  var qx = ccRGB[cb2][0] - sr, qy = ccRGB[cb2][1] - sg, qz = ccRGB[cb2][2] - sb2, qq2 = qx * qx + qy * qy + qz * qz; if (qq2 < 900) continue;
                  var tq = clamp(((pr - sr) * qx + (pg - sg) * qy + (pb - sb2) * qz) / qq2, 0, 1);
                  var rx = pr - sr - tq * qx, ry = pg - sg - tq * qy, rz = pb - sb2 - tq * qz, lq = 16 + 0.12 * Math.sqrt(qq2);
                  if (rx * rx + ry * ry + rz * rz < lq * lq) blend = true;
                }
                if (!blend) ridge = true;
              }
            }
            ex = !ridge;
          }
          if (!ex) outl.push(io);
        }
        if (outl.length < 10) break;
        // the most extreme outlier colour = mean of the 25% farthest from all centres
        var scored = outl.map(function (i) { var d = Infinity; cc.forEach(function (c) { d = Math.min(d, dist2(c, L[i], A[i], B[i])); }); return [d, i]; }).sort(function (x, y) { return y[0] - x[0]; });
        var seed = scored[0][1], sl = L[seed], sa = A[seed], sb = B[seed], acc = [0, 0, 0], cnt = 0;
        scored.forEach(function (q) { var i = q[1]; if (dist2([sl, sa, sb], L[i], A[i], B[i]) < 15 * 15) { acc[0] += L[i]; acc[1] += A[i]; acc[2] += B[i]; cnt++; } });
        if (cnt < 6) break;
        if (opts.debug) console.error('recovered', outl.length, cnt, acc.map(function (v) { return Math.round(v / cnt); }), 'at', seed % w, Math.floor(seed / w));
        clusters.push({ lab: [acc[0] / cnt, acc[1] / cnt, acc[2] / cnt], n: cnt });
      }
    }
    var K = clusters.length, centers = clusters.map(function (c) { return c.lab; });
    progress('Segmenting regions', 0.3);

    /* 5. labelling */
    var cl = new Int16Array(n).fill(-1);
    for (var i3 = 0; i3 < n; i3++) {
      if (!opaque[i3]) continue;
      var best = 0, bd = Infinity;
      for (var c3 = 0; c3 < K; c3++) { var d3 = dist2(centers[c3], L[i3], A[i3], B[i3]); if (d3 < bd) { bd = d3; best = c3; } }
      cl[i3] = best;
    }
    // edge pixels may only take a colour that exists as a flat region nearby
    var cl2 = Int16Array.from(cl), R = 3, cand = new Int16Array(64);
    for (var y4 = 0; y4 < h; y4++) for (var x4 = 0; x4 < w; x4++) {
      var i4 = y4 * w + x4;
      if (!opaque[i4] || G[i4] < FLAT || PROT[i4]) continue;
      var nc = 0, hasOwn = false;
      for (var dy = -R; dy <= R; dy++) {
        var yy = y4 + dy; if (yy < 0 || yy >= h) continue;
        for (var dx = -R; dx <= R; dx++) {
          var xx = x4 + dx; if (xx < 0 || xx >= w) continue;
          var j4 = yy * w + xx;
          if (!opaque[j4] || G[j4] >= FLAT) continue;
          var lb = cl[j4], seen = false;
          for (var z = 0; z < nc; z++) if (cand[z] === lb) { seen = true; break; }
          if (!seen && nc < 64) cand[nc++] = lb;
          if (lb === cl[i4]) hasOwn = true;
        }
      }
      if (nc === 0 || hasOwn) continue;
      // only reassign when the pixel is explained as an anti-alias MIX of two nearby
      // flat colours (fringe/halo); thin genuine strokes keep their own colour
      var b4 = -1, bd4 = Infinity, explained = false;
      for (var z2 = 0; z2 < nc; z2++) {
        var cz = centers[cand[z2]], dz = dist2(cz, L[i4], A[i4], B[i4]);
        if (dz < bd4) { bd4 = dz; b4 = cand[z2]; }
        if (dz < 64) explained = true;
        for (var z3 = z2 + 1; z3 < nc && !explained; z3++) {
          var c2z = centers[cand[z3]], vx4 = c2z[0] - cz[0], vy4 = c2z[1] - cz[1], vz4 = c2z[2] - cz[2], vv = vx4 * vx4 + vy4 * vy4 + vz4 * vz4;
          if (vv < 1) continue;
          var tz = clamp(((L[i4] - cz[0]) * vx4 + (A[i4] - cz[1]) * vy4 + (B[i4] - cz[2]) * vz4) / vv, 0, 1);
          var ex4 = L[i4] - cz[0] - tz * vx4, ey4 = A[i4] - cz[1] - tz * vy4, ez4 = B[i4] - cz[2] - tz * vz4;
          if (ex4 * ex4 + ey4 * ey4 + ez4 * ez4 < 100) explained = true;
        }
      }
      if (explained) cl2[i4] = b4;
    }
    cl = cl2;

    // cluster-level small-fragment cleanup
    var minLow = Math.max(3, Math.round(n * lerp(0.00025, 0.00001, detail)));
    var minHigh = Math.max(2, Math.round(minLow / 5));
    absorbSmall(cl, w, h, centers, minLow, minHigh, 3);

    /* 6. gradient regions: neighbouring colour segments whose shared boundary is
          soft (no real edge) are merged when ONE gradient explains them both */
    var FR = new Uint8ClampedArray(n * 3);
    for (var f0 = 0; f0 < n; f0++) { var c0f = labToRgb([L[f0], A[f0], B[f0]]); FR[f0 * 3] = c0f[0]; FR[f0 * 3 + 1] = c0f[1]; FR[f0 * 3 + 2] = c0f[2]; }
    var gl = new Int32Array(n).fill(-1), nG = K, groupClusters = [];
    for (var c7 = 0; c7 < K; c7++) groupClusters.push([c7]);
    for (var i8 = 0; i8 < n; i8++) gl[i8] = cl[i8];
    var fitTol = lerp(9, 4.5, detail), softShade = opts.softShading !== false, ribbonMax = opts.ribbonMax != null ? opts.ribbonMax : 2.0;
    if (useGrad && mode !== 'bw') {
      // segments = connected components of the colour labels
      var seg, segCl, segArea, sq = new Int32Array(n);
      var computeSegs = function () {
        seg = new Int32Array(n).fill(-1); segCl = []; segArea = [];
        for (var s6 = 0; s6 < n; s6++) {
          if (seg[s6] >= 0 || cl[s6] < 0) continue;
          var sid = segCl.length, hd6 = 0, tl6 = 0, c6 = cl[s6]; sq[tl6++] = s6; seg[s6] = sid;
          while (hd6 < tl6) {
            var p6 = sq[hd6++], x6 = p6 % w, y6 = (p6 - x6) / w;
            if (x6 > 0 && seg[p6 - 1] < 0 && cl[p6 - 1] === c6) { seg[p6 - 1] = sid; sq[tl6++] = p6 - 1; }
            if (x6 < w - 1 && seg[p6 + 1] < 0 && cl[p6 + 1] === c6) { seg[p6 + 1] = sid; sq[tl6++] = p6 + 1; }
            if (y6 > 0 && seg[p6 - w] < 0 && cl[p6 - w] === c6) { seg[p6 - w] = sid; sq[tl6++] = p6 - w; }
            if (y6 < h - 1 && seg[p6 + w] < 0 && cl[p6 + w] === c6) { seg[p6 + w] = sid; sq[tl6++] = p6 + w; }
          }
          segCl.push(c6); segArea.push(tl6);
        }
      };
      computeSegs();
      // Ribbon removal: a thin segment squeezed between two other segments whose
      // colour is a blend of theirs is anti-aliasing, not a shape.
      (function () {
        var nS0 = segCl.length, dt = new Float32Array(n), thick = new Float32Array(nS0), i, x, y;
        for (y = 0; y < h; y++) for (x = 0; x < w; x++) {
          i = y * w + x; var sg = seg[i];
          dt[i] = (x === 0 || y === 0 || x === w - 1 || y === h - 1) ? 1e3 : ((seg[i - 1] !== sg || seg[i + 1] !== sg || seg[i - w] !== sg || seg[i + w] !== sg) ? 0 : 1e3);
        }
        chamfer(dt, w, h);
        for (i = 0; i < n; i++) if (seg[i] >= 0 && dt[i] < 999 && dt[i] > thick[seg[i]]) thick[seg[i]] = dt[i];
        for (i = 0; i < n; i++) if (seg[i] >= 0 && dt[i] >= 999) thick[seg[i]] = 99;
        // slightly wider bands count as ribbons too when they contain no flat pixel at all (pure ramp)
        var hasFlat = new Uint8Array(nS0);
        for (i = 0; i < n; i++) if (seg[i] >= 0 && G[i] < FLAT) hasFlat[seg[i]] = 1;
        for (i = 0; i < nS0; i++) if (thick[i] > ribbonMax && thick[i] <= ribbonMax + 1.3 && !hasFlat[i]) thick[i] = ribbonMax;
        var nbr = []; for (i = 0; i < nS0; i++) nbr.push(new Map());
        var add = function (a, b) { if (a < 0 || b < 0 || a === b) return; nbr[a].set(b, (nbr[a].get(b) || 0) + 1); nbr[b].set(a, (nbr[b].get(a) || 0) + 1); };
        for (y = 0; y < h; y++) for (x = 0; x < w; x++) { i = y * w + x; if (x < w - 1) add(seg[i], seg[i + 1]); if (y < h - 1) add(seg[i], seg[i + w]); }
        var crgb = centers.map(function (c) { return labToRgb(c); }), target = new Array(nS0);
        var smean = new Float64Array(nS0 * 4);
        for (i = 0; i < n; i++) { var sm = seg[i]; if (sm < 0 || thick[sm] > ribbonMax) continue; smean[sm * 4] += rgba[i * 4]; smean[sm * 4 + 1] += rgba[i * 4 + 1]; smean[sm * 4 + 2] += rgba[i * 4 + 2]; smean[sm * 4 + 3]++; }
        var segProt = new Int32Array(nS0); for (i = 0; i < n; i++) if (seg[i] >= 0 && PROT[i]) segProt[seg[i]]++;
        for (var sI = 0; sI < nS0; sI++) {
          if (thick[sI] > ribbonMax || segProt[sI] >= 2) continue;
          var mine = [smean[sI * 4] / smean[sI * 4 + 3], smean[sI * 4 + 1] / smean[sI * 4 + 3], smean[sI * 4 + 2] / smean[sI * 4 + 3]], ns = [], per = 0;
          nbr[sI].forEach(function (cnt, o) { per += cnt; if (thick[o] > ribbonMax) ns.push([o, cnt]); });
          var found = null;
          for (var a = 0; a < ns.length && !found; a++) for (var b = a + 1; b < ns.length; b++) {
            if (ns[a][1] < per * 0.2 || ns[b][1] < per * 0.2) continue;
            var ca = crgb[segCl[ns[a][0]]], cb = crgb[segCl[ns[b][0]]];
            var vx = cb[0] - ca[0], vy = cb[1] - ca[1], vz = cb[2] - ca[2], vv = vx * vx + vy * vy + vz * vz; if (vv < 900) continue;
            var t = ((mine[0] - ca[0]) * vx + (mine[1] - ca[1]) * vy + (mine[2] - ca[2]) * vz) / vv; if (t < 0.02 || t > 0.98) continue;
            var ex = mine[0] - ca[0] - t * vx, ey = mine[1] - ca[1] - t * vy, ez = mine[2] - ca[2] - t * vz, lim = 16 + 0.12 * Math.sqrt(vv);
            if (ex * ex + ey * ey + ez * ez < lim * lim) { found = [segCl[ns[a][0]], segCl[ns[b][0]]]; break; }
          }
          target[sI] = found;
        }
        var any = false;
        for (i = 0; i < n; i++) {
          var tg = seg[i] >= 0 ? target[seg[i]] : null; if (!tg) continue;
          var ca2 = crgb[tg[0]], cb2 = crgb[tg[1]], r = rgba[i * 4], g = rgba[i * 4 + 1], bq = rgba[i * 4 + 2];
          var da = (r - ca2[0]) * (r - ca2[0]) + (g - ca2[1]) * (g - ca2[1]) + (bq - ca2[2]) * (bq - ca2[2]), db = (r - cb2[0]) * (r - cb2[0]) + (g - cb2[1]) * (g - cb2[1]) + (bq - cb2[2]) * (bq - cb2[2]);
          cl[i] = da <= db ? tg[0] : tg[1]; gl[i] = cl[i]; any = true;
        }
        if (any) computeSegs();
      })();
      var nS = segCl.length;
      // uniform-density samples per segment (prefer non-edge pixels)
      var sStride = Math.max(1, Math.round(Math.sqrt(n / 90000))), samp = [];
      for (var q6 = 0; q6 < nS; q6++) samp.push([]);
      for (var ys6 = 0; ys6 < h; ys6 += sStride) for (var xs6 = (ys6 / sStride % 2) ? (sStride >> 1) : 0; xs6 < w; xs6 += sStride) {
        var is6 = ys6 * w + xs6; if (seg[is6] >= 0 && G[is6] < FLAT * 1.6) samp[seg[is6]].push(is6);
      }
      // region adjacency with boundary softness
      var adj = []; for (var q7 = 0; q7 < nS; q7++) adj.push(new Map());
      var addB = function (i, j) {
        var a = seg[i], b = seg[j]; if (a < 0 || b < 0 || a === b) return;
        var dl = L[i] - L[j], da = A[i] - A[j], db = B[i] - B[j], soft = (dl * dl + da * da + db * db) < 4 ? 1 : 0;
        var e = adj[a].get(b); if (!e) { e = { c: 0, s: 0 }; adj[a].set(b, e); adj[b].set(a, e); }
        e.c++; e.s += soft;
      };
      for (var y7 = 0; y7 < h; y7++) for (var x7 = 0; x7 < w; x7++) { var i7 = y7 * w + x7; if (x7 < w - 1) addB(i7, i7 + 1); if (y7 < h - 1) addB(i7, i7 + w); }
      var par = new Int32Array(nS); for (var q8 = 0; q8 < nS; q8++) par[q8] = q8;
      var findR = function (x) { while (par[x] !== x) { par[x] = par[par[x]]; x = par[x]; } return x; };
      var regFit = new Array(nS), failed = new Set(), mergedAny = false;
      var fitOf = function (list) {
        var m = list.length, st = Math.max(1, Math.floor(m / 1400)), xs = [], ys = [], rs = [], gs = [], bs = [];
        for (var k = 0; k < m; k += st) { var i = list[k], x = i % w; xs.push(x + 0.5); ys.push((i - x) / w + 0.5); rs.push(FR[i * 3]); gs.push(FR[i * 3 + 1]); bs.push(FR[i * 3 + 2]); }
        return fitSamples(xs, ys, rs, gs, bs, true);
      };
      for (var guard6 = 0; guard6 < 4000; guard6++) {
        var best = null, bestScore = 0;
        for (var a8 = 0; a8 < nS; a8++) {
          if (par[a8] !== a8) continue;
          adj[a8].forEach(function (e, b8) {
            if (b8 <= a8 || par[b8] !== b8) return;
            if (e.s < 8 || e.s < 0.3 * e.c) return;
            var key = a8 * nS + b8; if (failed.has(key)) return;
            var sc = e.s / e.c + Math.min(0.2, e.s / 2000); if (sc > bestScore) { bestScore = sc; best = [a8, b8]; }
          });
        }
        if (!best) break;
        var ra = best[0], rb = best[1], both = samp[ra].concat(samp[rb]);
        var ok6 = false, fm = null;
        if (both.length < 12) ok6 = Math.sqrt(dist2(centers[segCl[ra]], centers[segCl[rb]][0], centers[segCl[rb]][1], centers[segCl[rb]][2])) < 12;
        else {
          // accept when one gradient explains both; a boundary that is soft nearly everywhere
          // (no edge in the image) is merged anyway - the leftover shading is rebuilt later
          fm = fitOf(both); var e6 = adj[ra].get(rb), sf6 = e6 ? e6.s / e6.c : 0;
          ok6 = fm.rms <= fitTol || (sf6 >= 0.65 && softShade && fm.rms <= fitTol * 3.5);
          if (opts.debug) console.error('merge?', ra, rb, 'soft', sf6.toFixed(2), 'n', e6 && e6.c, 'rms', fm.rms.toFixed(1), fm.type, ok6);
        }
        if (!ok6) { failed.add(ra * nS + rb); continue; }
        // merge rb into ra
        par[rb] = ra; samp[ra] = both; samp[rb] = null; regFit[ra] = fm; mergedAny = true;
        adj[rb].forEach(function (e, o) {
          if (o === ra) return;
          adj[o].delete(rb);
          var ex = adj[ra].get(o);
          if (ex) { ex.c += e.c; ex.s += e.s; } else { adj[ra].set(o, e); adj[o].set(ra, e); }
          failed.delete(Math.min(ra, o) * nS + Math.max(ra, o));
        });
        adj[ra].delete(rb); adj[rb] = new Map();
      }
      if (opts.debug) for (var da = 0; da < nS; da++) { if (par[da] !== da) continue; adj[da].forEach(function (e, db) { if (db > da && par[db] === db && e.c > 30) console.error('adj', da, db, 'c', e.c, 's', e.s, 'areas', segArea[da], segArea[db], 'cl', segCl[da], segCl[db], centers[segCl[da]].map(Math.round), centers[segCl[db]].map(Math.round)); }); }
      if (mergedAny) {
        // merged regions become their own (spatial) groups; untouched segments stay with their colour
        var sizeR = new Int32Array(nS), gOfR = new Int32Array(nS).fill(-1);
        for (var q9 = 0; q9 < nS; q9++) sizeR[findR(q9)]++;
        for (var i9 = 0; i9 < n; i9++) {
          if (seg[i9] < 0) continue;
          var r9 = findR(seg[i9]);
          if (sizeR[r9] < 2) continue;
          if (gOfR[r9] < 0) { gOfR[r9] = nG++; groupClusters.push([segCl[r9]]); }
          gl[i9] = gOfR[r9];
        }
      }
    }
    // group mean Lab (for contrast decisions)
    var gLab = [], gAcc = new Float64Array(nG * 4);
    for (var i10 = 0; i10 < n; i10++) { var g10a = gl[i10]; if (g10a < 0) continue; gAcc[g10a * 4] += L[i10]; gAcc[g10a * 4 + 1] += A[i10]; gAcc[g10a * 4 + 2] += B[i10]; gAcc[g10a * 4 + 3]++; }
    for (var g9 = 0; g9 < nG; g9++) { var cN9 = gAcc[g9 * 4 + 3]; gLab.push(cN9 ? [gAcc[g9 * 4] / cN9, gAcc[g9 * 4 + 1] / cN9, gAcc[g9 * 4 + 2] / cN9] : centers[Math.min(g9, K - 1)].slice()); }
    absorbSmall(gl, w, h, gLab, minLow, minHigh, 3);
    progress('Building layers', 0.45);

    /* 7. model-based refinement: (a) boundaries between regions move to where each
          region's own colour model explains the pixel best; (b) coherent areas a
          region's model cannot explain (shadows, highlights, blush) are carved out
          as their own low-contrast shapes instead of being discarded */
    var overlays = [];
    if (useGrad && mode !== 'bw' && opts.refine !== false) {
      var models = [], gArea7 = new Float64Array(nG), groupArea = gArea7;
      var recount = function () { gArea7 = new Float64Array(nG); groupArea = gArea7; for (var i = 0; i < n; i++) if (gl[i] >= 0) gArea7[gl[i]]++; };
      var refit = function () { recount(); models = []; for (var g = 0; g < nG; g++) models.push(gArea7[g] ? fitFill(g) : null); };
      var predict = function (g, i, out) {
        var m = models[g], x = i % w + 0.5, y = Math.floor(i / w) + 0.5, t;
        if (!m) { out[0] = out[1] = out[2] = 1e4; return; }
        if (m.type === 'flat') { if (!m.rgb) m.rgb = [parseInt(m.color.substr(1, 2), 16), parseInt(m.color.substr(3, 2), 16), parseInt(m.color.substr(5, 2), 16)]; out[0] = m.rgb[0]; out[1] = m.rgb[1]; out[2] = m.rgb[2]; return; }
        if (!m.cst) m.cst = m.stops.map(function (s) { return { o: s.offset, c: [parseInt(s.color.substr(1, 2), 16), parseInt(s.color.substr(3, 2), 16), parseInt(s.color.substr(5, 2), 16)] }; });
        if (m.type === 'linear') { var dx = m.x2 - m.x1, dy = m.y2 - m.y1; t = ((x - m.x1) * dx + (y - m.y1) * dy) / (dx * dx + dy * dy); }
        else t = Math.hypot(x - m.cx, y - m.cy) / m.r;
        var c = evalStops(m.cst, clamp(t, 0, 1)); out[0] = c[0]; out[1] = c[1]; out[2] = c[2];
      };
      refit();
      // (a) boundary competition
      var pc = [0, 0, 0], nb7 = [0, 0, 0, 0];
      for (var it7 = 0; it7 < 12; it7++) {
        var moved = 0, next = Int32Array.from(gl);
        for (var y7b = 0; y7b < h; y7b++) for (var x7b = 0; x7b < w; x7b++) {
          var i7b = y7b * w + x7b, own7 = gl[i7b]; if (own7 < 0) continue;
          nb7[0] = x7b > 0 ? gl[i7b - 1] : own7; nb7[1] = x7b < w - 1 ? gl[i7b + 1] : own7; nb7[2] = y7b > 0 ? gl[i7b - w] : own7; nb7[3] = y7b < h - 1 ? gl[i7b + w] : own7;
          if (nb7[0] === own7 && nb7[1] === own7 && nb7[2] === own7 && nb7[3] === own7) continue;
          var r7 = FR[i7b * 3], g7 = FR[i7b * 3 + 1], b7b = FR[i7b * 3 + 2];
          predict(own7, i7b, pc);
          var bestD = (r7 - pc[0]) * (r7 - pc[0]) + (g7 - pc[1]) * (g7 - pc[1]) + (b7b - pc[2]) * (b7b - pc[2]), bestG = own7;
          bestD = bestD * 0.8 - 12; // hysteresis: only move when clearly better
          for (var k7 = 0; k7 < 4; k7++) {
            var o7 = nb7[k7]; if (o7 === own7 || o7 < 0) continue;
            predict(o7, i7b, pc);
            var d7 = (r7 - pc[0]) * (r7 - pc[0]) + (g7 - pc[1]) * (g7 - pc[1]) + (b7b - pc[2]) * (b7b - pc[2]);
            if (d7 < bestD) { bestD = d7; bestG = o7; }
          }
          if (bestG !== own7) { next[i7b] = bestG; moved++; }
        }
        gl = next;
        if (moved < n * 0.00002) break;
        if (it7 === 3 || it7 === 7) refit();
      }
      absorbSmall(gl, w, h, gLab, minLow, minHigh, 2);
      refit();
      // (a2) small pieces that a neighbouring region's model already explains are
      //      noise (JPEG ringing, leftover gradient bands), not shapes
      (function () {
        for (var rnd = 0; rnd < 2; rnd++) {
        var cmp = new Int32Array(n).fill(-1), q = new Int32Array(n), maxA = n * 0.004, lim = fitTol * 1.3, changed = false;
        for (var s0 = 0; s0 < n; s0++) {
          if (cmp[s0] >= 0 || gl[s0] < 0) continue;
          var g0 = gl[s0], hd = 0, tl = 0, nbs = {}; q[tl++] = s0; cmp[s0] = s0;
          while (hd < tl) {
            var p = q[hd++], x = p % w, y = (p - x) / w;
            var nn = [x > 0 ? p - 1 : -1, x < w - 1 ? p + 1 : -1, y > 0 ? p - w : -1, y < h - 1 ? p + w : -1];
            for (var z = 0; z < 4; z++) { var j = nn[z]; if (j < 0) continue; if (gl[j] === g0) { if (cmp[j] < 0) { cmp[j] = s0; q[tl++] = j; } } else if (gl[j] >= 0) nbs[gl[j]] = (nbs[gl[j]] || 0) + 1; }
          }
          if (tl > maxA) continue;
          var protN = 0; for (var kq = 0; kq < tl; kq++) if (PROT[q[kq]]) protN++;
          if (protN >= Math.max(1, tl * 0.3)) continue;
          var bestG = -1, bestE = Infinity;
          for (var key in nbs) {
            if (nbs[key] < 4) continue;
            var og = +key, sse = 0, cnt = 0, st = Math.max(1, Math.floor(tl / 300));
            for (var k = 0; k < tl; k += st) { var i = q[k]; predict(og, i, pc); var e0 = FR[i * 3] - pc[0], e1 = FR[i * 3 + 1] - pc[1], e2 = FR[i * 3 + 2] - pc[2]; sse += e0 * e0 + e1 * e1 + e2 * e2; cnt++; }
            var rm = Math.sqrt(sse / cnt); if (rm < bestE) { bestE = rm; bestG = og; }
          }
          if (opts.debug && tl < maxA && tl > 15) console.error('piece', s0 % w, Math.floor(s0 / w), 'area', tl, 'g', g0, 'best', bestG, bestE.toFixed(1), 'lim', lim.toFixed(1));
          if (bestG >= 0 && bestE <= lim * (tl < n * 0.0006 ? 1.7 : 1)) { for (var k2 = 0; k2 < tl; k2++) gl[q[k2]] = bestG; changed = true; }
        }
        if (changed) refit(); else break;
        }
      })();
      // (b) soft shading: what a region's gradient cannot explain (blush, soft
      //     shadows, glows) has no edge in the image, so it is rebuilt as soft-edged
      //     overlay shapes on top of the region. Each overlay is kept only if a
      //     simulated render shows it reduces the error.
      // phase 0: crisp low-contrast shapes become regions; phase 1: soft shading overlays
      for (var phase = 0; phase < 2; phase++) {
      if (softShade || phase === 0) {
        var pred = new Float32Array(n * 3);
        for (var ip = 0; ip < n; ip++) { if (gl[ip] < 0) continue; predict(gl[ip], ip, pc); pred[ip * 3] = pc[0]; pred[ip * 3 + 1] = pc[1]; pred[ip * 3 + 2] = pc[2]; }
        var nearB = new Uint8Array(n);
        for (var yb7 = 0; yb7 < h; yb7++) for (var xb7 = 0; xb7 < w; xb7++) { var ib7 = yb7 * w + xb7; if ((xb7 < w - 1 && gl[ib7] !== gl[ib7 + 1]) || (yb7 < h - 1 && gl[ib7] !== gl[ib7 + w])) nearB[ib7] = 1; }
        nearB = maxFilter(nearB, w, h, 2);
        var carveT = opts.carveT != null ? opts.carveT : lerp(11, 5, detail), minCarve = Math.max(40, n * 0.0005);
        if (phase === 0) carveT = Math.max(carveT * 0.8, 5);
        for (var round7 = 0; round7 < 4 && overlays.length < 60; round7++) {
          var rch = [new Float32Array(n), new Float32Array(n), new Float32Array(n)], wgt = new Float32Array(n);
          for (var i7c = 0; i7c < n; i7c++) {
            if (gl[i7c] < 0 || nearB[i7c] || G[i7c] >= FLAT * 2.4) continue;
            wgt[i7c] = 1;
            for (var c7c = 0; c7c < 3; c7c++) rch[c7c][i7c] = FR[i7c * 3 + c7c] - pred[i7c * 3 + c7c];
          }
          // normalised blur (ignores excluded pixels instead of treating them as zero)
          var wb = blurField(wgt, w, h, 2.5);
          for (var c7d = 0; c7d < 3; c7d++) { rch[c7d] = blurField(rch[c7d], w, h, 2.5); for (var i7e = 0; i7e < n; i7e++) rch[c7d][i7e] = wb[i7e] > 0.3 ? rch[c7d][i7e] / wb[i7e] : 0; }
          var mag = new Float32Array(n);
          for (var i7f = 0; i7f < n; i7f++) mag[i7f] = Math.sqrt(rch[0][i7f] * rch[0][i7f] + rch[1][i7f] * rch[1][i7f] + rch[2][i7f] * rch[2][i7f]);
          var cm = new Int32Array(n).fill(-1), cq7 = new Int32Array(n), added = 0, crispAdded = 0;
          for (var s7 = 0; s7 < n; s7++) {
            if (cm[s7] >= 0 || gl[s7] < 0 || mag[s7] < carveT) continue;
            var gs7 = gl[s7], hd7 = 0, tl7 = 0; cq7[tl7++] = s7; cm[s7] = s7;
            var sdx = rch[0][s7], sdy = rch[1][s7], sdz = rch[2][s7];
            while (hd7 < tl7) {
              var p7 = cq7[hd7++], px7 = p7 % w, py7 = (p7 - px7) / w;
              var nn7 = [px7 > 0 ? p7 - 1 : -1, px7 < w - 1 ? p7 + 1 : -1, py7 > 0 ? p7 - w : -1, py7 < h - 1 ? p7 + w : -1];
              for (var z7 = 0; z7 < 4; z7++) { var j7 = nn7[z7]; if (j7 >= 0 && cm[j7] < 0 && gl[j7] === gs7 && mag[j7] >= carveT && rch[0][j7] * sdx + rch[1][j7] * sdy + rch[2][j7] * sdz > 0) { cm[j7] = s7; cq7[tl7++] = j7; } }
            }
            if (tl7 < minCarve) continue;
            // a blob bounded mostly by real edges is a crisp shape, not soft shading
            var per7 = 0, hard7 = 0;
            for (var kp7 = 0; kp7 < tl7; kp7++) {
              var pp7 = cq7[kp7], xp7 = pp7 % w, yp7 = (pp7 - xp7) / w;
              var nb = [xp7 > 0 ? pp7 - 1 : -1, xp7 < w - 1 ? pp7 + 1 : -1, yp7 > 0 ? pp7 - w : -1, yp7 < h - 1 ? pp7 + w : -1];
              for (var zb = 0; zb < 4; zb++) { var jb7 = nb[zb]; if (jb7 >= 0 && cm[jb7] !== s7) { per7++; if (!wgt[jb7]) hard7++; } }
            }
            if (hard7 > per7 * 0.5) continue;
            // crisp or soft? measure the edge width on the UNBLURRED residual
            var raw7 = new Float32Array(tl7), pk7 = 0;
            for (var kr = 0; kr < tl7; kr++) { var pr7 = cq7[kr], e0r = FR[pr7 * 3] - pred[pr7 * 3], e1r = FR[pr7 * 3 + 1] - pred[pr7 * 3 + 1], e2r = FR[pr7 * 3 + 2] - pred[pr7 * 3 + 2]; raw7[kr] = Math.sqrt(e0r * e0r + e1r * e1r + e2r * e2r); }
            var srt7 = Array.from(raw7).sort(function (a, b) { return a - b; }); pk7 = srt7[Math.floor(srt7.length * 0.9)];
            var band7 = 0, half7 = 0, inHalf = {};
            for (var kb = 0; kb < tl7; kb++) { if (raw7[kb] >= 0.2 * pk7 && raw7[kb] < 0.8 * pk7) band7++; if (raw7[kb] >= 0.5 * pk7) { half7++; inHalf[cq7[kb]] = 1; } }
            var perim7 = 0;
            for (var kc = 0; kc < tl7; kc++) { var pc8 = cq7[kc]; if (!inHalf[pc8]) continue; if (!inHalf[pc8 - 1] || !inHalf[pc8 + 1] || !inHalf[pc8 - w] || !inHalf[pc8 + w]) perim7++; }
            var edgeW = band7 / Math.max(1, perim7);
            var crisp7 = edgeW < 2.2;
            if (phase === 0 && !crisp7) continue;
            if (phase === 1 && crisp7) continue;
            if (crisp7 && half7 >= minCarve * 0.5) {
              // crisp shape: becomes a real region with hard edges
              var ngc = nG++; groupClusters.push(groupClusters[gs7] ? groupClusters[gs7].slice() : [0]); gLab.push(gLab[gs7].slice());
              for (var kh in inHalf) gl[+kh] = ngc;
              for (var kh2 in inHalf) { var ph = +kh2; for (var c11 = 0; c11 < 3; c11++) pred[ph * 3 + c11] = FR[ph * 3 + c11]; }
              crispAdded++; added++;
              continue;
            }
            // peak level, half-peak shape, colour at the peak
            var mags = []; for (var k7 = 0; k7 < tl7; k7++) mags.push(mag[cq7[k7]]);
            mags.sort(function (a, b) { return a - b; });
            var peak = mags[Math.floor(mags.length * 0.92)], half = Math.max(carveT, 0.55 * peak);
            var bx0 = w, by0 = h, bx1 = -1, by1 = -1, cnt7 = 0, colr = [0, 0, 0], cn = 0;
            for (var k8 = 0; k8 < tl7; k8++) {
              var p8 = cq7[k8]; if (mag[p8] < half) continue;
              var x8 = p8 % w, y8 = (p8 - x8) / w; cnt7++;
              if (x8 < bx0) bx0 = x8; if (x8 > bx1) bx1 = x8; if (y8 < by0) by0 = y8; if (y8 > by1) by1 = y8;
              if (mag[p8] >= 0.85 * peak) { colr[0] += pred[p8 * 3] + rch[0][p8]; colr[1] += pred[p8 * 3 + 1] + rch[1][p8]; colr[2] += pred[p8 * 3 + 2] + rch[2][p8]; cn++; }
            }
            if (cnt7 < minCarve * 0.5 || !cn) continue;
            colr = colr.map(function (v) { return clamp(v / cn, 0, 255); });
            var rLow = Math.sqrt(tl7 / Math.PI), rHalf = Math.sqrt(cnt7 / Math.PI);
            var sig = clamp((rLow - rHalf) * 0.9 + 1.2, 1.5, Math.max(2, rHalf * 0.7));
            var mg = Math.ceil(sig * 3) + 2, wx0 = Math.max(0, bx0 - mg), wy0 = Math.max(0, by0 - mg), wx1 = Math.min(w - 1, bx1 + mg), wy1 = Math.min(h - 1, by1 + mg), ww = wx1 - wx0 + 1, wh = wy1 - wy0 + 1;
            var ind = new Float32Array(ww * wh), msk = new Uint8Array(ww * wh);
            for (var k9 = 0; k9 < tl7; k9++) { var p9 = cq7[k9]; if (mag[p9] < half) continue; var x9b = p9 % w - wx0, y9b = Math.floor(p9 / w) - wy0; ind[y9b * ww + x9b] = 1; msk[y9b * ww + x9b] = 1; }
            var al = blurField(ind, ww, wh, sig), before = 0, after = 0;
            for (var yy7 = 0; yy7 < wh; yy7++) for (var xx7 = 0; xx7 < ww; xx7++) {
              var gi = (yy7 + wy0) * w + xx7 + wx0, a7 = al[yy7 * ww + xx7];
              if (gl[gi] !== gs7 || !wgt[gi]) continue;
              for (var c9 = 0; c9 < 3; c9++) { var pv = pred[gi * 3 + c9], tv = FR[gi * 3 + c9], nv = pv + a7 * (colr[c9] - pv); before += (tv - pv) * (tv - pv); after += (tv - nv) * (tv - nv); }
            }
            if (after > before * 0.8) continue;
            for (var yy8 = 0; yy8 < wh; yy8++) for (var xx8 = 0; xx8 < ww; xx8++) {
              var gi2 = (yy8 + wy0) * w + xx8 + wx0, a8 = al[yy8 * ww + xx8]; if (gl[gi2] !== gs7) continue;
              for (var c10 = 0; c10 < 3; c10++) pred[gi2 * 3 + c10] += a8 * (colr[c10] - pred[gi2 * 3 + c10]);
            }
            overlays.push({ group: gs7, x0: wx0, y0: wy0, w: ww, h: wh, mask: msk, color: hex(colr[0], colr[1], colr[2]), sigma: sig, area: cnt7 });
            added++;
          }
          if (!added) break;
          if (phase === 0) { refit(); for (var ip2 = 0; ip2 < n; ip2++) { if (gl[ip2] < 0) continue; predict(gl[ip2], ip2, pc); pred[ip2 * 3] = pc[0]; pred[ip2 * 3 + 1] = pc[1]; pred[ip2 * 3 + 2] = pc[2]; } }
        }
      }
      if (phase === 0) refit();
      }
      // refresh group mean colours
      gAcc = new Float64Array(nG * 4);
      for (var i7d = 0; i7d < n; i7d++) { var g7d = gl[i7d]; if (g7d < 0) continue; gAcc[g7d * 4] += L[i7d]; gAcc[g7d * 4 + 1] += A[i7d]; gAcc[g7d * 4 + 2] += B[i7d]; gAcc[g7d * 4 + 3]++; }
      for (var g7e = 0; g7e < nG; g7e++) { var cN7 = gAcc[g7e * 4 + 3]; if (cN7) gLab[g7e] = [gAcc[g7e * 4] / cN7, gAcc[g7e * 4 + 1] / cN7, gAcc[g7e * 4 + 2] / cN7]; }
      absorbSmall(gl, w, h, gLab, minLow, minHigh, 2);
    }

    /* 8. background */
    var border = new Float64Array(nG), borderTotal = 0, borderTransp = 0;
    for (var x9 = 0; x9 < w; x9++) { [x9, (h - 1) * w + x9].forEach(cb); }
    for (var y9 = 1; y9 < h - 1; y9++) { [y9 * w, y9 * w + w - 1].forEach(cb); }
    function cb(idx) { borderTotal++; if (gl[idx] < 0) borderTransp++; else border[gl[idx]]++; }
    var bgGroup = -1;
    for (var g10 = 0; g10 < nG; g10++) if (border[g10] > borderTotal * 0.4 && (bgGroup < 0 || border[g10] > border[bgGroup])) bgGroup = g10;
    var removed = new Uint8Array(nG + 1);
    var groupArea = new Float64Array(nG + 1);
    if (removeBg && bgGroup >= 0) {
      // flood the border-connected background only; same-coloured interior areas
      // (e.g. the whites of eyes) become their own group and are kept
      var inner = nG++; gLab.push(gLab[bgGroup].slice()); groupClusters.push(groupClusters[bgGroup].slice());
      removed = new Uint8Array(nG); groupArea = new Float64Array(nG);
      var vis = new Uint8Array(n), qq = new Int32Array(n), hd = 0, tl = 0;
      for (var b10 = 0; b10 < n; b10++) {
        var bx = b10 % w, by = (b10 - bx) / w;
        if ((bx === 0 || by === 0 || bx === w - 1 || by === h - 1) && gl[b10] === bgGroup) { vis[b10] = 1; qq[tl++] = b10; }
      }
      while (hd < tl) {
        var ii = qq[hd++], ix = ii % w, iy = (ii - ix) / w;
        var nn = [ix > 0 ? ii - 1 : -1, ix < w - 1 ? ii + 1 : -1, iy > 0 ? ii - w : -1, iy < h - 1 ? ii + w : -1];
        for (var t9 = 0; t9 < 4; t9++) { var jj = nn[t9]; if (jj >= 0 && !vis[jj] && gl[jj] === bgGroup) { vis[jj] = 1; qq[tl++] = jj; } }
      }
      // Background-coloured holes: a letter counter (hole inside a thin ring, e.g.
      // 'a', 'o') is background and is removed; a hole inside a big shape (the
      // whites of eyes) is artwork and is kept.
      var cid = new Int32Array(n).fill(-1), carea = [], cq = new Int32Array(n);
      for (var c0 = 0; c0 < n; c0++) {
        if (cid[c0] >= 0 || gl[c0] < 0 || (gl[c0] === bgGroup && vis[c0])) continue;
        var id = carea.length, h0 = 0, tq = 0, gg0 = gl[c0]; cq[tq++] = c0; cid[c0] = id;
        while (h0 < tq) {
          var pp = cq[h0++], px = pp % w, py = (pp - px) / w;
          var nb4 = [px > 0 ? pp - 1 : -1, px < w - 1 ? pp + 1 : -1, py > 0 ? pp - w : -1, py < h - 1 ? pp + w : -1];
          for (var z4 = 0; z4 < 4; z4++) { var qn = nb4[z4]; if (qn >= 0 && cid[qn] < 0 && gl[qn] === gg0 && !(gg0 === bgGroup && vis[qn])) { cid[qn] = id; cq[tq++] = qn; } }
        }
        carea.push(tq);
      }
      var holes = {};
      for (var b11 = 0; b11 < n; b11++) if (gl[b11] === bgGroup && !vis[b11]) (holes[cid[b11]] || (holes[cid[b11]] = [])).push(b11);
      Object.keys(holes).forEach(function (hk) {
        var hid = +hk, nbs = {}, members = holes[hk];
        members.forEach(function (b12) {
          var bx2 = b12 % w, by2 = (b12 - bx2) / w;
          [bx2 > 0 ? b12 - 1 : -1, bx2 < w - 1 ? b12 + 1 : -1, by2 > 0 ? b12 - w : -1, by2 < h - 1 ? b12 + w : -1].forEach(function (q4) { if (q4 >= 0 && cid[q4] !== hid && cid[q4] >= 0) nbs[cid[q4]] = 1; });
        });
        var keys = Object.keys(nbs), isCounter = keys.length === 1 && carea[+keys[0]] < 8 * members.length;
        members.forEach(function (m4) { if (isCounter) vis[m4] = 1; else gl[m4] = inner; });
      });
      removed[bgGroup] = 1;
    }
    /* 8b. centerline strokes: thin lines of even width become stroked paths
           (constant width + one smooth curve) instead of wobbly outlined fills */
    var strokes = [];
    if (opts.strokes !== false) (function () {
      var dt = new Float32Array(n), i, x, y;
      for (y = 0; y < h; y++) for (x = 0; x < w; x++) {
        i = y * w + x; var g = gl[i];
        var edge = (x > 0 && gl[i - 1] !== g) || (x < w - 1 && gl[i + 1] !== g) || (y > 0 && gl[i - w] !== g) || (y < h - 1 && gl[i + w] !== g);
        dt[i] = edge ? 0 : 1e3;
      }
      chamfer(dt, w, h);
      var THIN = 2.05; // max centre distance => lines up to ~5px wide
      // thick part of every region = its core grown back by a few px inside the same region
      var depth = new Uint8Array(n).fill(255), bq = new Int32Array(n), bh0 = 0, bt0 = 0;
      for (i = 0; i < n; i++) if (dt[i] > THIN) { depth[i] = 0; bq[bt0++] = i; }
      while (bh0 < bt0) {
        var bp = bq[bh0++], bd = depth[bp]; if (bd >= 4) continue;
        x = bp % w; y = (bp - x) / w;
        var cand = [x > 0 ? bp - 1 : -1, x < w - 1 ? bp + 1 : -1, y > 0 ? bp - w : -1, y < h - 1 ? bp + w : -1];
        for (var cz = 0; cz < 4; cz++) { var cj = cand[cz]; if (cj >= 0 && depth[cj] === 255 && gl[cj] === gl[bp]) { depth[cj] = bd + 1; bq[bt0++] = cj; } }
      }
      var thin = new Uint8Array(n);
      for (i = 0; i < n; i++) if (gl[i] >= 0 && depth[i] === 255) thin[i] = 1;
      // connected thin pieces (8-connected, same group)
      var lab = new Int32Array(n).fill(-1), q = new Int32Array(n), taken = new Uint8Array(n);
      for (var s0 = 0; s0 < n; s0++) {
        if (!thin[s0] || lab[s0] >= 0) continue;
        var g0 = gl[s0], hd = 0, tl = 0, x0 = w, y0 = h, x1 = -1, y1 = -1; q[tl++] = s0; lab[s0] = s0;
        while (hd < tl) {
          var p = q[hd++]; x = p % w; y = (p - x) / w;
          if (x < x0) x0 = x; if (x > x1) x1 = x; if (y < y0) y0 = y; if (y > y1) y1 = y;
          for (var dy = -1; dy <= 1; dy++) for (var dx = -1; dx <= 1; dx++) {
            var xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= w || yy >= h) continue;
            var j = yy * w + xx; if (thin[j] && lab[j] < 0 && gl[j] === g0) { lab[j] = s0; q[tl++] = j; }
          }
        }
        if (tl < 12) continue;
        // only free-standing lines: a thin tail of a thicker shape stays part of that shape
        var attached = 0;
        for (var ka = 0; ka < tl && attached < 3; ka++) {
          var pa = q[ka], xa2 = pa % w, ya2 = (pa - xa2) / w;
          if ((xa2 > 0 && !thin[pa - 1] && gl[pa - 1] === g0) || (xa2 < w - 1 && !thin[pa + 1] && gl[pa + 1] === g0) || (ya2 > 0 && !thin[pa - w] && gl[pa - w] === g0) || (ya2 < h - 1 && !thin[pa + w] && gl[pa + w] === g0)) attached++;
        }
        var isAttached = attached >= 3;
        var bw = x1 - x0 + 3, bh = y1 - y0 + 3, m = new Uint8Array(bw * bh), k;
        for (k = 0; k < tl; k++) { var pp = q[k]; m[(Math.floor(pp / w) - y0 + 1) * bw + (pp % w - x0 + 1)] = 1; }
        var sk = thinZS(m, bw, bh), paths = traceSkeleton(sk, bw, bh);
        var piece = q.slice(0, tl), made = [];
        paths.forEach(function (pl) {
          if (pl.pts.length < 6) return;
          // sub-pixel centre + width statistics
          var P = [], ws = [], col = [0, 0, 0], cn = 0, bgc = [0, 0, 0], bn = 0;
          pl.pts.forEach(function (pt) {
            var gx = pt[0] + x0 - 1, gy = pt[1] + y0 - 1, sx = 0, sy = 0, sw = 0;
            for (var ey = -3; ey <= 3; ey++) for (var ex = -3; ex <= 3; ex++) {
              var ux = gx + ex, uy = gy + ey; if (ux < 0 || uy < 0 || ux >= w || uy >= h) continue;
              var ui = uy * w + ux;
              if (lab[ui] === s0) { sx += ux; sy += uy; sw++; }
              else if (Math.max(Math.abs(ex), Math.abs(ey)) === 3 && gl[ui] !== g0 && gl[ui] >= 0) { bgc[0] += FR[ui * 3]; bgc[1] += FR[ui * 3 + 1]; bgc[2] += FR[ui * 3 + 2]; bn++; }
            }
            if (!sw) return;
            P.push({ x: sx / sw + 0.5, y: sy / sw + 0.5 });
            var ci = gy * w + gx; ws.push(dt[ci]);
            col[0] += rgba[ci * 4]; col[1] += rgba[ci * 4 + 1]; col[2] += rgba[ci * 4 + 2]; cn++;
          });
          if (P.length < 6 || !bn) return;
          var mean = 0, sd = 0; ws.forEach(function (v) { mean += v; }); mean /= ws.length; ws.forEach(function (v) { sd += (v - mean) * (v - mean); }); sd = Math.sqrt(sd / ws.length);
          if (sd > (isAttached ? 0.5 : 0.55)) return; // not an even-width line (tapered / calligraphic): keep as a filled shape
          for (var pass = 0; pass < 3; pass++) {
            var Q = P.map(function (pt, idx) {
              var a = P[idx - 1], b = P[idx + 1];
              if (pl.closed) { a = P[(idx - 1 + P.length) % P.length]; b = P[(idx + 1) % P.length]; }
              if (!a || !b) return pt;
              return { x: (a.x + 2 * pt.x + b.x) / 4, y: (a.y + 2 * pt.y + b.y) / 4 };
            });
            P = Q;
          }
          var len = 0; for (k = 1; k < P.length; k++) len += Math.hypot(P[k].x - P[k - 1].x, P[k].y - P[k - 1].y);
          made.push({ P: P, closed: pl.closed, len: len, col: col.map(function (v) { return v / cn; }), bg: bgc.map(function (v) { return v / bn; }) });
        });
        var totLen = 0; made.forEach(function (mk) { totLen += mk.len; });
        if (!made.length || totLen < (isAttached ? 45 : 14)) continue;
        // line colour: the most saturated pixels along the centre; width from summed coverage
        var bg = [0, 0, 0], cc = [0, 0, 0]; made.forEach(function (mk) { for (var c = 0; c < 3; c++) { bg[c] += mk.bg[c] * mk.len / totLen; cc[c] += mk.col[c] * mk.len / totLen; } });
        var vx = cc[0] - bg[0], vy = cc[1] - bg[1], vz = cc[2] - bg[2], vv = vx * vx + vy * vy + vz * vz;
        if (vv < 400) continue;
        // extrapolate to the true ink colour using the strongest centre pixels
        var tmax = [];
        made.forEach(function (mk) { mk.P.forEach(function (pt) { var ci = Math.floor(pt.y) * w + Math.floor(pt.x); tmax.push(((rgba[ci * 4] - bg[0]) * vx + (rgba[ci * 4 + 1] - bg[1]) * vy + (rgba[ci * 4 + 2] - bg[2]) * vz) / vv); }); });
        tmax.sort(function (a, b) { return a - b; });
        var tq = clamp(tmax[Math.floor(tmax.length * 0.95)], 1, 2);
        var ink = [clamp(bg[0] + vx * tq, 0, 255), clamp(bg[1] + vy * tq, 0, 255), clamp(bg[2] + vz * tq, 0, 255)];
        var ix = ink[0] - bg[0], iy = ink[1] - bg[1], iz = ink[2] - bg[2], ii = ix * ix + iy * iy + iz * iz, cov = 0, seen = new Set();
        piece.forEach(function (pp) {
          var px = pp % w, py = (pp - px) / w;
          for (var ey = -2; ey <= 2; ey++) for (var ex = -2; ex <= 2; ex++) {
            var ux = px + ex, uy = py + ey; if (ux < 0 || uy < 0 || ux >= w || uy >= h) continue;
            var ui = uy * w + ux; if (seen.has(ui)) continue; seen.add(ui);
            if (lab[ui] !== s0 && thin[ui]) continue; // another line's pixels
            var tc = clamp(((rgba[ui * 4] - bg[0]) * ix + (rgba[ui * 4 + 1] - bg[1]) * iy + (rgba[ui * 4 + 2] - bg[2]) * iz) / ii, 0, 1);
            if (tc > 0.15) cov += tc; // ignore faint ringing around the line
          }
        });
        var width = clamp(cov / totLen, 0.6, 2 * THIN + 2.5);
        if (width > 3.4) continue; // wider lines have visible end shapes: keep them as filled shapes
        var ds = [], anchors = 0;
        made.forEach(function (mk) {
          var P = mk.P, nP = P.length, fit = [];
          var t1 = unit(P[Math.min(2, nP - 1)].x - P[0].x, P[Math.min(2, nP - 1)].y - P[0].y), t2 = unit(P[Math.max(0, nP - 3)].x - P[nP - 1].x, P[Math.max(0, nP - 3)].y - P[nP - 1].y);
          if (mk.closed) { P = P.concat([P[0]]); nP++; t1 = unit(P[1].x - P[nP - 2].x, P[1].y - P[nP - 2].y); t2 = { x: -t1.x, y: -t1.y }; }
          fitCubic(P, 0, nP - 1, t1, t2, 0.55, fit, 0);
          var d = 'M' + f(fit[0].p0.x) + ' ' + f(fit[0].p0.y);
          fit.forEach(function (sg) { d += 'C' + f(sg.c1.x) + ' ' + f(sg.c1.y) + ' ' + f(sg.c2.x) + ' ' + f(sg.c2.y) + ' ' + f(sg.p1.x) + ' ' + f(sg.p1.y); });
          if (mk.closed) d += 'Z';
          ds.push(d); anchors += fit.length + (mk.closed ? 0 : 1);
        });
        strokes.push({ d: ds, color: hex(ink[0], ink[1], ink[2]), width: width, anchors: anchors });
        for (k = 0; k < tl; k++) taken[q[k]] = 1;
      }
      if (!strokes.length) return;
      // give the pixels under the removed lines back to the surrounding regions
      var fq = [], it;
      for (i = 0; i < n; i++) if (taken[i]) {
        x = i % w; y = (i - x) / w;
        if ((x > 0 && !taken[i - 1]) || (x < w - 1 && !taken[i + 1]) || (y > 0 && !taken[i - w]) || (y < h - 1 && !taken[i + w])) fq.push(i);
      }
      for (it = 0; it < 12 && fq.length; it++) {
        var nxt = [], assign = [];
        fq.forEach(function (pi) {
          if (!taken[pi]) return;
          var px = pi % w, py = (pi - px) / w, best = -2, bd = Infinity;
          [[px - 1, py], [px + 1, py], [px, py - 1], [px, py + 1]].forEach(function (c) {
            if (c[0] < 0 || c[1] < 0 || c[0] >= w || c[1] >= h) return;
            var ci = c[1] * w + c[0]; if (taken[ci]) return;
            var d = Math.abs(FR[ci * 3] - FR[pi * 3]) + Math.abs(FR[ci * 3 + 1] - FR[pi * 3 + 1]) + Math.abs(FR[ci * 3 + 2] - FR[pi * 3 + 2]);
            if (d < bd) { bd = d; best = ci; }
          });
          if (best !== -2) assign.push([pi, best]);
        });
        assign.forEach(function (a) {
          gl[a[0]] = gl[a[1]]; cl[a[0]] = cl[a[1]]; taken[a[0]] = 0;
          // also inherit the neighbour's colour so later colour estimates stay clean
          for (var c = 0; c < 3; c++) { FR[a[0] * 3 + c] = FR[a[1] * 3 + c]; rgba[a[0] * 4 + c] = rgba[a[1] * 4 + c]; }
          var px = a[0] % w, py = (a[0] - px) / w;
          if (px > 0 && taken[a[0] - 1]) nxt.push(a[0] - 1); if (px < w - 1 && taken[a[0] + 1]) nxt.push(a[0] + 1); if (py > 0 && taken[a[0] - w]) nxt.push(a[0] - w); if (py < h - 1 && taken[a[0] + w]) nxt.push(a[0] + w);
        });
        fq = nxt;
      }
      function unit(a, b) { var l = Math.hypot(a, b) || 1; return { x: a / l, y: b / l }; }
    })();
    for (var i12 = 0; i12 < n; i12++) if (gl[i12] >= 0) groupArea[gl[i12]]++;

    /* colour model per group: flat colour or fitted linear gradient (sRGB) */
    var fills = [];
    for (var g = 0; g < nG; g++) fills.push(fitFill(g));
    function fitFill(g) {
      var xs = [], ys = [], rs = [], gs = [], bs = [];
      var st = Math.max(1, Math.floor(groupArea[g] / 30000)), cntr = 0, tries = 0;
      for (var pass = 0; pass < 2 && xs.length < 10; pass++) {
        xs = []; ys = []; rs = []; gs = []; bs = []; cntr = 0;
        for (var i = 0; i < n; i++) {
          if (gl[i] !== g || (pass === 0 && G[i] >= FLAT * 1.6)) continue;
          if ((cntr++ % st) !== 0) continue;
          var x = i % w;
          xs.push(x + 0.5); ys.push((i - x) / w + 0.5); rs.push(FR[i * 3]); gs.push(FR[i * 3 + 1]); bs.push(FR[i * 3 + 2]);
        }
        st = 1;
      }
      if (!xs.length) return { type: 'flat', color: '#808080', rms: 0 };
      return fitSamples(xs, ys, rs, gs, bs, useGrad && mode !== 'bw' && xs.length >= 200);
    }
    // Best of: flat colour / multi-stop linear gradient / radial gradient.
    function fitSamples(xs, ys, rs, gs, bs, allowGrad) {
      var N = xs.length, ch = [rs, gs, bs], mx = 0, my = 0, mc = [0, 0, 0], k, c;
      for (k = 0; k < N; k++) { mx += xs[k]; my += ys[k]; mc[0] += rs[k]; mc[1] += gs[k]; mc[2] += bs[k]; }
      mx /= N; my /= N; mc = mc.map(function (v) { return v / N; });
      var sse0 = 0, C = [0, 0, 0, 0, 0, 0];
      for (k = 0; k < N; k++) {
        var d0 = rs[k] - mc[0], d1 = gs[k] - mc[1], d2 = bs[k] - mc[2];
        sse0 += d0 * d0 + d1 * d1 + d2 * d2; C[0] += d0 * d0; C[1] += d0 * d1; C[2] += d0 * d2; C[3] += d1 * d1; C[4] += d1 * d2; C[5] += d2 * d2;
      }
      var flat = { type: 'flat', color: hex(mc[0], mc[1], mc[2]), rms: Math.sqrt(sse0 / N) };
      if (!allowGrad || N < 30 || flat.rms < 2.2) return flat;
      // principal colour axis (power iteration)
      var e = [1, 1, 1];
      for (var it = 0; it < 12; it++) {
        var n0 = C[0] * e[0] + C[1] * e[1] + C[2] * e[2], n1 = C[1] * e[0] + C[3] * e[1] + C[4] * e[2], n2 = C[2] * e[0] + C[4] * e[1] + C[5] * e[2], nl = Math.hypot(n0, n1, n2) || 1;
        e = [n0 / nl, n1 / nl, n2 / nl];
      }
      var sv = new Float64Array(N);
      for (k = 0; k < N; k++) sv[k] = (rs[k] - mc[0]) * e[0] + (gs[k] - mc[1]) * e[1] + (bs[k] - mc[2]) * e[2];
      // least squares: s ~ a + b x + c y (+ d (x^2 + y^2)), coordinates centred & scaled
      var sc = 0; for (k = 0; k < N; k++) sc = Math.max(sc, Math.abs(xs[k] - mx), Math.abs(ys[k] - my)); sc = sc || 1;
      var M = [], R = [], q, r2;
      for (q = 0; q < 4; q++) { M.push([0, 0, 0, 0]); R.push(0); }
      for (k = 0; k < N; k++) {
        var X = (xs[k] - mx) / sc, Y = (ys[k] - my) / sc, f = [1, X, Y, X * X + Y * Y];
        for (q = 0; q < 4; q++) { R[q] += f[q] * sv[k]; for (r2 = 0; r2 < 4; r2++) M[q][r2] += f[q] * f[r2]; }
      }
      var lin = solve(M, R, 3), quad = solve(M, R, 4), cands = [];
      if (lin) {
        var gl2 = Math.hypot(lin[1], lin[2]);
        if (gl2 > 1e-9) {
          var ux = lin[1] / gl2, uy = lin[2] / gl2, tv = new Float64Array(N);
          for (k = 0; k < N; k++) tv[k] = (xs[k] - mx) * ux + (ys[k] - my) * uy;
          var prof = profile(tv, false);
          if (prof) cands.push({ type: 'linear', color: flat.color, rms: prof.rms, x1: mx + ux * prof.lo, y1: my + uy * prof.lo, x2: mx + ux * prof.hi, y2: my + uy * prof.hi, stops: prof.stops, spread: prof.spread });
        }
      }
      if (quad && Math.abs(quad[3]) > 1e-9) {
        var cx = mx - sc * quad[1] / (2 * quad[3]), cy = my - sc * quad[2] / (2 * quad[3]);
        if (Math.hypot(cx - mx, cy - my) < sc * 3) {
          var rv = new Float64Array(N);
          for (k = 0; k < N; k++) rv[k] = Math.hypot(xs[k] - cx, ys[k] - cy);
          var pr = profile(rv, true);
          if (pr) cands.push({ type: 'radial', color: flat.color, rms: pr.rms, cx: cx, cy: cy, r: pr.hi, stops: pr.stops, spread: pr.spread });
        }
      }
      var bestC = null;
      cands.forEach(function (cd) { if (cd.spread < 5) return; if (!bestC || cd.rms < bestC.rms * (cd.type === 'radial' ? 0.8 : 1.0)) bestC = cd; });
      if (!bestC || bestC.rms > flat.rms * 0.75) return flat;
      return bestC;

      function profile(tv, radial) {
        var sorted = Array.from(tv).sort(function (a, b) { return a - b; });
        var lo = radial ? 0 : sorted[Math.floor(N * 0.005)], hi = sorted[Math.min(N - 1, Math.floor(N * 0.995))];
        if (hi - lo < 6) return null;
        var NB = 12, bins = [], bi;
        for (bi = 0; bi < NB; bi++) bins.push([0, 0, 0, 0]);
        for (var k = 0; k < N; k++) {
          var t = (tv[k] - lo) / (hi - lo); if (t < 0 || t > 1) continue;
          bi = Math.min(NB - 1, Math.floor(t * NB));
          bins[bi][0] += rs[k]; bins[bi][1] += gs[k]; bins[bi][2] += bs[k]; bins[bi][3]++;
        }
        var stops = [];
        bins.forEach(function (bb, idx) { if (bb[3] >= 3) stops.push({ o: (idx + 0.5) / NB, c: [bb[0] / bb[3], bb[1] / bb[3], bb[2] / bb[3]] }); });
        if (stops.length < 2) return null;
        // extrapolate the end stops to offsets 0 and 1 so the ramp doesn't flatten at the ends
        var s0 = stops[0], s1 = stops[1], sN = stops[stops.length - 1], sM = stops[stops.length - 2];
        var ext0 = { o: 0, c: s0.c.map(function (v, q) { return clamp(v - (s1.c[q] - v) * (s0.o / (s1.o - s0.o)) * 0.9, 0, 255); }) };
        var ext1 = { o: 1, c: sN.c.map(function (v, q) { return clamp(v + (v - sM.c[q]) * ((1 - sN.o) / (sN.o - sM.o)) * 0.9, 0, 255); }) };
        stops = [ext0].concat(stops, [ext1]);
        // drop stops that are linear interpolations of their neighbours
        var keep = [stops[0]];
        for (var s = 1; s < stops.length - 1; s++) {
          var prev = keep[keep.length - 1], next = stops[s + 1], fq = (stops[s].o - prev.o) / (next.o - prev.o), err = 0;
          for (var c6 = 0; c6 < 3; c6++) err = Math.max(err, Math.abs(prev.c[c6] + (next.c[c6] - prev.c[c6]) * fq - stops[s].c[c6]));
          if (err > 2) keep.push(stops[s]);
        }
        keep.push(stops[stops.length - 1]);
        var sse = 0;
        for (var k5 = 0; k5 < N; k5++) {
          var col = evalStops(keep, clamp((tv[k5] - lo) / (hi - lo), 0, 1));
          for (var c5 = 0; c5 < 3; c5++) { var er = ch[c5][k5] - col[c5]; sse += er * er; }
        }
        var a0 = [0, 0, 0], a1 = [0, 0, 0], f0 = keep[0].c, f1 = keep[keep.length - 1].c;
        rgb2lab(Math.round(f0[0]), Math.round(f0[1]), Math.round(f0[2]), a0); rgb2lab(Math.round(f1[0]), Math.round(f1[1]), Math.round(f1[2]), a1);
        var spread = 0;
        for (var s2 = 1; s2 < keep.length; s2++) { var b0 = [0, 0, 0], b1 = [0, 0, 0], p0 = keep[s2 - 1].c, p1 = keep[s2].c; rgb2lab(Math.round(p0[0]), Math.round(p0[1]), Math.round(p0[2]), b0); rgb2lab(Math.round(p1[0]), Math.round(p1[1]), Math.round(p1[2]), b1); spread += Math.sqrt(dist2(b0, b1[0], b1[1], b1[2])); }
        return { lo: lo, hi: hi, rms: Math.sqrt(sse / N), spread: spread, stops: keep.map(function (st) { return { offset: st.o, color: hex(st.c[0], st.c[1], st.c[2]) }; }) };
      }
    }
    function solve(M, R, m) {
      var a = [], i, j, k;
      for (i = 0; i < m; i++) { a.push(M[i].slice(0, m).concat([R[i]])); }
      for (i = 0; i < m; i++) {
        var pv = i; for (j = i + 1; j < m; j++) if (Math.abs(a[j][i]) > Math.abs(a[pv][i])) pv = j;
        if (Math.abs(a[pv][i]) < 1e-12) return null;
        var tmp = a[i]; a[i] = a[pv]; a[pv] = tmp;
        for (j = i + 1; j < m; j++) { var f = a[j][i] / a[i][i]; for (k = i; k <= m; k++) a[j][k] -= f * a[i][k]; }
      }
      var x = new Array(m);
      for (i = m - 1; i >= 0; i--) { var sum = a[i][m]; for (j = i + 1; j < m; j++) sum -= a[i][j] * x[j]; x[i] = sum / a[i][i]; }
      return x;
    }
    function evalStops(st, t) {
      if (t <= st[0].o) return st[0].c;
      for (var i = 1; i < st.length; i++) if (t <= st[i].o) {
        var f = (t - st[i - 1].o) / (st[i].o - st[i - 1].o);
        return [0, 1, 2].map(function (c) { return st[i - 1].c[c] + (st[i].c[c] - st[i - 1].c[c]) * f; });
      }
      return st[st.length - 1].c;
    }

    /* 9. stacking order: background first, then by area (large under small) */
    var order = [];
    for (var g11 = 0; g11 < nG; g11++) if (!removed[g11] && groupArea[g11] > 0) order.push(g11);
    order.sort(function (a, b) {
      if (a === bgGroup) return -1; if (b === bgGroup) return 1;
      return groupArea[b] - groupArea[a];
    });
    var rank = new Int32Array(nG).fill(-1);
    order.forEach(function (g, r) { rank[g] = r; });

    /* 10. per-pixel anti-alias unmixing: pixel = t * colour(A) + (1-t) * colour(B) */
    var centerRGB = centers.map(function (c) { return labToRgb(c); });
    var mA = new Int32Array(n), mB = new Int32Array(n), mT = new Float32Array(n);
    for (var y13 = 0; y13 < h; y13++) for (var x13 = 0; x13 < w; x13++) {
      var i13 = y13 * w + x13, own = gl[i13];
      mA[i13] = own; mB[i13] = own; mT[i13] = 1;
      var bestRes = Infinity, bestB = own, bestT = 1, p13 = i13 * 4;
      var pr = rgba[p13], pg = rgba[p13 + 1], pb = rgba[p13 + 2];
      var ownRGB = own >= 0 ? localColor(i13) : null;
      for (var dy13 = -1; dy13 <= 1; dy13++) {
        var yy13 = y13 + dy13; if (yy13 < 0 || yy13 >= h) continue;
        for (var dx13 = -1; dx13 <= 1; dx13++) {
          var xx13 = x13 + dx13; if (xx13 < 0 || xx13 >= w) continue;
          var j13 = yy13 * w + xx13, other = gl[j13];
          if (other === own) continue;
          if (own < 0) {
            // transparent pixel next to an opaque one: keep its alpha as partial coverage
            if (bestB === own || alpha[i13] > bestT) { bestB = other; bestT = alpha[i13]; }
            continue;
          }
          if (other < 0) {
            if (bestRes > 0) { bestRes = 0; bestB = -1; bestT = alpha[i13]; }
            continue;
          }
          var oRGB = localColor(j13);
          var vx = ownRGB[0] - oRGB[0], vy = ownRGB[1] - oRGB[1], vz = ownRGB[2] - oRGB[2], vl = vx * vx + vy * vy + vz * vz;
          var t13, res;
          if (vl < 30 * 30) { t13 = 1; res = 1e6; }
          else {
            t13 = ((pr - oRGB[0]) * vx + (pg - oRGB[1]) * vy + (pb - oRGB[2]) * vz) / vl;
            t13 = clamp(t13, 0, 1);
            var ex = pr - (oRGB[0] + t13 * vx), ey = pg - (oRGB[1] + t13 * vy), ez = pb - (oRGB[2] + t13 * vz);
            res = ex * ex + ey * ey + ez * ez;
          }
          if (res < bestRes) { bestRes = res; bestB = other; bestT = t13; }
        }
      }
      if (own < 0) { if (bestB !== own) { mA[i13] = bestB; mB[i13] = -1; mT[i13] = bestT; } else { mT[i13] = 0; } }
      else if (bestB !== own) { mB[i13] = bestB; mT[i13] = bestT; }
    }
    function localColor(i) {
      var g = gl[i], x = i % w, y = (i - x) / w, r = 0, gg = 0, b = 0, c = 0;
      for (var dy = -3; dy <= 3; dy++) { var yy = y + dy; if (yy < 0 || yy >= h) continue;
        for (var dx = -3; dx <= 3; dx++) { var xx = x + dx; if (xx < 0 || xx >= w) continue;
          var j = yy * w + xx; if (gl[j] !== g || G[j] >= FLAT) continue;
          r += rgba[j * 4]; gg += rgba[j * 4 + 1]; b += rgba[j * 4 + 2]; c++; } }
      return c >= 3 ? [r / c, gg / c, b / c] : centerRGB[cl[i] >= 0 ? cl[i] : 0];
    }
    function labToRgb(c) {
      var fy = (c[0] + 16) / 116, fx = fy + c[1] / 500, fz = fy - c[2] / 200;
      function inv(t) { return t * t * t > 0.008856 ? t * t * t : (t - 16 / 116) / 7.787; }
      var X = inv(fx) * 0.95047, Y = inv(fy), Z = inv(fz) * 1.08883;
      var r = 3.2404542 * X - 1.5371385 * Y - 0.4985314 * Z, g = -0.9692660 * X + 1.8760108 * Y + 0.0415560 * Z, b = 0.0556434 * X - 0.2040259 * Y + 1.0572252 * Z;
      function gam(v) { v = clamp(v, 0, 1); return 255 * (v <= 0.0031308 ? 12.92 * v : 1.055 * Math.pow(v, 1 / 2.4) - 0.055); }
      return [gam(r), gam(g), gam(b)];
    }

    // per-group bounding boxes (layers are processed inside their own window)
    var bb = []; for (var gb = 0; gb < nG; gb++) bb.push([w, h, -1, -1]);
    for (var yb = 0; yb < h; yb++) for (var xb = 0; xb < w; xb++) {
      var ib = yb * w + xb;
      [mA[ib], mB[ib], gl[ib]].forEach(function (g) { if (g >= 0) { var q = bb[g]; if (xb < q[0]) q[0] = xb; if (yb < q[1]) q[1] = yb; if (xb > q[2]) q[2] = xb; if (yb > q[3]) q[3] = yb; } });
    }
    // Which upper-layer pixels a layer extends beneath (window x0,y0,cw,ch):
    //  - a smooth ~2px seam lip wherever an upper layer touches it (no gaps)
    //  - upper-layer areas completely enclosed by it (keeps shapes simple)
    function windowCoverage(r, x0, y0, cw, ch, full) {
      var m = cw * ch, own = new Uint8Array(m), ownCov = new Float32Array(m), ext = new Float32Array(m), cov = new Float32Array(m), x, y, i, j;
      for (y = 0; y < ch; y++) for (x = 0; x < cw; x++) {
        i = (y + y0) * w + x + x0; j = y * cw + x;
        var g = gl[i]; if (g >= 0 && rank[g] === r) own[j] = 1;
        var a = mA[i], b = mB[i], t = mT[i], v = 0;
        if (a >= 0 && rank[a] === r) v += t;
        if (b >= 0 && b !== a && rank[b] === r) v += 1 - t;
        ownCov[j] = v;
      }
      if (r === 0) ext.fill(1);
      else {
        var lip = blurField(ownCov, cw, ch, 1.3);
        for (j = 0; j < m; j++) ext[j] = clamp(lip[j] * 5, 0, 1);
        var comp = new Uint8Array(m), q = new Int32Array(m);
        for (var s0 = 0; s0 < m; s0++) {
          if (own[s0] || comp[s0]) continue;
          var hd = 0, tl = 0, allUpper = true; q[tl++] = s0; comp[s0] = 1;
          while (hd < tl) {
            var p = q[hd++]; x = p % cw; y = (p - x) / cw;
            var gg = gl[(y + y0) * w + x + x0];
            if (gg < 0 || rank[gg] < r) allUpper = false;
            if (!full && (x === 0 || y === 0 || x === cw - 1 || y === ch - 1)) allUpper = false;
            if (x > 0 && !own[p - 1] && !comp[p - 1]) { comp[p - 1] = 1; q[tl++] = p - 1; }
            if (x < cw - 1 && !own[p + 1] && !comp[p + 1]) { comp[p + 1] = 1; q[tl++] = p + 1; }
            if (y > 0 && !own[p - cw] && !comp[p - cw]) { comp[p - cw] = 1; q[tl++] = p - cw; }
            if (y < ch - 1 && !own[p + cw] && !comp[p + cw]) { comp[p + cw] = 1; q[tl++] = p + cw; }
          }
          if (allUpper) for (var k = 0; k < tl; k++) ext[q[k]] = 1;
        }
      }
      for (y = 0; y < ch; y++) for (x = 0; x < cw; x++) {
        i = (y + y0) * w + x + x0; j = y * cw + x;
        var a2 = mA[i], b2 = mB[i], t2 = mT[i], v2 = 0, e2 = ext[j];
        if (a2 >= 0) { if (rank[a2] === r) v2 += t2; else if (rank[a2] > r) v2 += t2 * e2; }
        if (b2 >= 0 && a2 !== b2) { if (rank[b2] === r) v2 += 1 - t2; else if (rank[b2] > r) v2 += (1 - t2) * e2; }
        cov[j] = v2;
      }
      return cov;
    }

    /* 11. trace each stacked layer */
    var S = clamp(Math.round(1600 / Math.max(w, h)), 2, 4);
    var alphamax = lerp(0.75, 1.2, smooth);
    var optTol = lerp(0.2, 0.6, smooth) * S;
    var turd = Math.max(1, Math.round(minHigh * S * S * 0.8));
    var layers = [], totalAnchors = 0, totalPaths = 0;
    FIT_TOL = opts.fitTol != null ? opts.fitTol : lerp(0.2, 0.7, smooth);
    var covSigma = opts.covSigma != null ? opts.covSigma : lerp(0.25, 0.9, smooth);
    for (var r14 = 0; r14 < order.length; r14++) {
      progress('Tracing layer ' + (r14 + 1) + ' / ' + order.length, 0.5 + 0.45 * r14 / order.length);
      var g14 = order[r14], q14 = bb[g14];
      if (q14[2] < 0) continue;
      var MARG = 10, full = r14 === 0;
      var x0 = full ? 0 : Math.max(0, q14[0] - MARG), y0 = full ? 0 : Math.max(0, q14[1] - MARG);
      var x1 = full ? w - 1 : Math.min(w - 1, q14[2] + MARG), y1 = full ? h - 1 : Math.min(h - 1, q14[3] + MARG);
      var cw = x1 - x0 + 1, chh = y1 - y0 + 1;
      if (x0 === 0 && y0 === 0 && cw === w && chh === h) full = true;
      var cov = windowCoverage(r14, x0, y0, cw, chh, full);
      if (covSigma > 0) cov = adaptiveBlur(cov, cw, chh, covSigma);
      var W2 = cw * S, H2 = chh * S, bmp = new Uint8Array(W2 * H2), anyInk = false;
      for (var Y = 0; Y < H2; Y++) {
        var fy = (Y + 0.5) / S - 0.5, iy = Math.floor(fy), ty = fy - iy;
        var iy0 = clamp(iy, 0, chh - 1), iy1 = clamp(iy + 1, 0, chh - 1);
        for (var X = 0; X < W2; X++) {
          var fx = (X + 0.5) / S - 0.5, ix = Math.floor(fx), tx = fx - ix;
          var ix0 = clamp(ix, 0, cw - 1), ix1 = clamp(ix + 1, 0, cw - 1);
          var v = (cov[iy0 * cw + ix0] * (1 - tx) + cov[iy0 * cw + ix1] * tx) * (1 - ty) + (cov[iy1 * cw + ix0] * (1 - tx) + cov[iy1 * cw + ix1] * tx) * ty;
          if (v >= 0.5) { bmp[Y * W2 + X] = 1; anyInk = true; }
        }
      }
      if (!anyInk) continue;
      var plist = Potrace.traceBitmap(bmp, W2, H2, { turdsize: turd, alphamax: alphamax, opttolerance: optTol, optcurve: true, turnpolicy: 'minority' });
      var shapes = buildShapes(plist, S, x0, y0);
      if (!shapes.length) continue;
      shapes.forEach(function (s) { totalAnchors += s.anchors; });
      totalPaths += shapes.length;
      layers.push({ group: g14, fill: fills[g14], shapes: shapes, area: groupArea[g14] });
      // soft-shading overlays that belong to this region
      var parentIdx = layers.length - 1;
      overlays.forEach(function (ov) {
        if (ov.group !== g14) return;
        var S2 = S, OW = ov.w * S2, OH = ov.h * S2, f0 = new Float32Array(ov.w * ov.h), ob = new Uint8Array(OW * OH), ink = false;
        for (var q = 0; q < f0.length; q++) f0[q] = ov.mask[q];
        f0 = blurField(f0, ov.w, ov.h, 1.6);
        for (var Y2 = 0; Y2 < OH; Y2++) {
          var fy2 = (Y2 + 0.5) / S2 - 0.5, iy2 = Math.floor(fy2), ty2 = fy2 - iy2, ya = clamp(iy2, 0, ov.h - 1), yb = clamp(iy2 + 1, 0, ov.h - 1);
          for (var X2 = 0; X2 < OW; X2++) {
            var fx2 = (X2 + 0.5) / S2 - 0.5, ix2 = Math.floor(fx2), tx2 = fx2 - ix2, xa = clamp(ix2, 0, ov.w - 1), xb = clamp(ix2 + 1, 0, ov.w - 1);
            var vv = (f0[ya * ov.w + xa] * (1 - tx2) + f0[ya * ov.w + xb] * tx2) * (1 - ty2) + (f0[yb * ov.w + xa] * (1 - tx2) + f0[yb * ov.w + xb] * tx2) * ty2;
            if (vv >= 0.5) { ob[Y2 * OW + X2] = 1; ink = true; }
          }
        }
        if (!ink) return;
        var saveTol = FIT_TOL; FIT_TOL = Math.max(FIT_TOL, 0.9); // soft shapes: fewer anchors matter more than 0.3px accuracy
        var pl = Potrace.traceBitmap(ob, OW, OH, { turdsize: 20 * S2 * S2, alphamax: 1.3, opttolerance: 1.0 * S2, optcurve: true, turnpolicy: 'minority' });
        var sh = buildShapes(pl, S2, ov.x0, ov.y0);
        FIT_TOL = saveTol;
        if (!sh.length) return;
        sh.forEach(function (s) { totalAnchors += s.anchors; });
        totalPaths += sh.length;
        layers.push({ group: g14, fill: { type: 'flat', color: ov.color }, shapes: sh, area: ov.area, blur: ov.sigma, clipTo: parentIdx });
      });
    }

    /* 12. SVG */
    progress('Writing SVG', 0.97);
    strokes.forEach(function (st) { totalAnchors += st.anchors; totalPaths += st.d.length; });
    var detailShapes = vectoriseDetails(DET.details, w, h, S);
    detailShapes.forEach(function (ds) { totalAnchors += ds.anchors; totalPaths += 1; });
    var svg = buildSVG(layers, w, h, ow, oh, strokes, detailShapes);
    var nGrad = layers.filter(function (l) { return !!l.fill.stops; }).length;
    var type = classify();
    function classify() {
      var chroma = gLab.map(function (c) { return Math.hypot(c[1], c[2]); });
      var visible = layers.length;
      if (nTransparent > n * 0.05) return 'Transparent graphic';
      if (nG <= 2 && chroma.every(function (c) { return c < 12; })) return 'Black & white graphic';
      if (nGrad > 0) return 'Artwork with gradients';
      if (visible <= 4) return 'Logo / icon';
      if (visible <= 10) return 'Flat illustration';
      return 'Detailed illustration';
    }
    return {
      svg: svg,
      stats: {
        type: type, colors: layers.length, gradients: nGrad, paths: totalPaths, anchors: totalAnchors,
        bytes: svg.length, details: detailShapes ? detailShapes.length : 0, fingerprint: FP, profile: PM ? { id: PM.profile.id, dist: Math.round(PM.dist * 1000) / 1000 } : null, width: ow, height: oh, workW: w, workH: h, supersample: S, ms: Date.now() - t0,
        palette: layers.map(function (l) { return l.fill.stops ? l.fill.stops.map(function (s) { return s.color; }) : [l.fill.color]; })
      }
    };
  }

  // Blur strength adapts to local feature thickness: thick shapes get full
  // smoothing (clean curves), hairlines/small glyphs are left nearly sharp so
  // they never erode.
  function adaptiveBlur(src, w, h, sigma) {
    var n = w * h, big = blurField(src, w, h, sigma), small = blurField(src, w, h, 0.25);
    var INF = 1e9, dt = new Float32Array(n), dto = new Float32Array(n);
    for (var i = 0; i < n; i++) { dt[i] = src[i] >= 0.5 ? INF : 0; dto[i] = src[i] >= 0.5 ? 0 : INF; }
    chamfer(dt, w, h); chamfer(dto, w, h);
    var mi = maxFilter(dt, w, h, 4), mo = maxFilter(dto, w, h, 4), thick = new Float32Array(n);
    for (var t = 0; t < n; t++) thick[t] = Math.min(mi[t], mo[t]); // half-width of the thinner side (ink or gap)
    var out = new Float32Array(n);
    for (var k = 0; k < n; k++) { var wgt = clamp((thick[k] - 1.5) / 2, 0, 1); out[k] = small[k] + (big[k] - small[k]) * wgt; }
    return out;
  }
  function maxFilter(src, w, h, r) {
    var tmp = new Float32Array(w * h), out = new Float32Array(w * h);
    for (var y = 0; y < h; y++) for (var x = 0; x < w; x++) { var m = 0; for (var k = Math.max(0, x - r); k <= Math.min(w - 1, x + r); k++) { var v = src[y * w + k]; if (v > m) m = v; } tmp[y * w + x] = m; }
    for (var x2 = 0; x2 < w; x2++) for (var y2 = 0; y2 < h; y2++) { var m2 = 0; for (var k2 = Math.max(0, y2 - r); k2 <= Math.min(h - 1, y2 + r); k2++) { var v2 = tmp[k2 * w + x2]; if (v2 > m2) m2 = v2; } out[y2 * w + x2] = m2; }
    return out;
  }
  function chamfer(d, w, h) {
    for (var y = 0; y < h; y++) for (var x = 0; x < w; x++) { var i = y * w + x, v = d[i]; if (!v) continue;
      if (x > 0) v = Math.min(v, d[i - 1] + 1); if (y > 0) v = Math.min(v, d[i - w] + 1);
      if (x > 0 && y > 0) v = Math.min(v, d[i - w - 1] + 1.414); if (x < w - 1 && y > 0) v = Math.min(v, d[i - w + 1] + 1.414); d[i] = v; }
    for (var y2 = h - 1; y2 >= 0; y2--) for (var x2 = w - 1; x2 >= 0; x2--) { var i2 = y2 * w + x2, v2 = d[i2]; if (!v2) continue;
      if (x2 < w - 1) v2 = Math.min(v2, d[i2 + 1] + 1); if (y2 < h - 1) v2 = Math.min(v2, d[i2 + w] + 1);
      if (x2 < w - 1 && y2 < h - 1) v2 = Math.min(v2, d[i2 + w + 1] + 1.414); if (x2 > 0 && y2 < h - 1) v2 = Math.min(v2, d[i2 + w - 1] + 1.414); d[i2] = v2; }
  }
  // Zhang-Suen thinning -> 1px skeleton
  function thinZS(m, w, h) {
    var sk = Uint8Array.from(m), changed = true, del = [], x, y, i;
    while (changed) {
      changed = false;
      for (var step = 0; step < 2; step++) {
        del.length = 0;
        for (y = 1; y < h - 1; y++) for (x = 1; x < w - 1; x++) {
          i = y * w + x; if (!sk[i]) continue;
          var p2 = sk[i - w], p3 = sk[i - w + 1], p4 = sk[i + 1], p5 = sk[i + w + 1], p6 = sk[i + w], p7 = sk[i + w - 1], p8 = sk[i - 1], p9 = sk[i - w - 1];
          var B = p2 + p3 + p4 + p5 + p6 + p7 + p8 + p9; if (B < 2 || B > 6) continue;
          var A = (!p2 && p3) + (!p3 && p4) + (!p4 && p5) + (!p5 && p6) + (!p6 && p7) + (!p7 && p8) + (!p8 && p9) + (!p9 && p2); if (A !== 1) continue;
          if (step === 0 ? (p2 * p4 * p6 || p4 * p6 * p8) : (p2 * p4 * p8 || p2 * p6 * p8)) continue;
          del.push(i);
        }
        if (del.length) changed = true;
        for (var k = 0; k < del.length; k++) sk[del[k]] = 0;
      }
    }
    return sk;
  }
  // skeleton -> ordered point lists (open paths between ends/junctions, plus closed loops)
  function traceSkeleton(sk, w, h) {
    var N8 = [[1, 0], [1, 1], [0, 1], [-1, 1], [-1, 0], [-1, -1], [0, -1], [1, -1]], deg = new Uint8Array(w * h), i, x, y, k;
    function at(x, y) { return x >= 0 && y >= 0 && x < w && y < h && sk[y * w + x] ? 1 : 0; }
    // 4-neighbours first; a diagonal neighbour only counts when it is not already
    // reachable through a 4-neighbour (otherwise every stair-step looks like a junction)
    function nbrs(i) {
      var x = i % w, y = (i - x) / w, o = [];
      for (var k = 0; k < 8; k += 2) if (at(x + N8[k][0], y + N8[k][1])) o.push((y + N8[k][1]) * w + x + N8[k][0]);
      for (k = 1; k < 8; k += 2) { var dx = N8[k][0], dy = N8[k][1]; if (at(x + dx, y + dy) && !at(x + dx, y) && !at(x, y + dy)) o.push((y + dy) * w + x + dx); }
      return o;
    }
    for (i = 0; i < w * h; i++) if (sk[i]) deg[i] = nbrs(i).length;
    var used = new Uint8Array(w * h), out = [];
    function walk(start, next) {
      var pts = [[start % w, Math.floor(start / w)]], prev = start, cur = next;
      for (var guard = 0; guard < w * h; guard++) {
        pts.push([cur % w, Math.floor(cur / w)]); used[cur] = 1;
        if (deg[cur] !== 2) break;
        var nb = nbrs(cur), nx = -1;
        for (var k = 0; k < nb.length; k++) if (nb[k] !== prev && !used[nb[k]]) { nx = nb[k]; break; }
        if (nx < 0) { for (k = 0; k < nb.length; k++) if (nb[k] !== prev && deg[nb[k]] !== 2) { pts.push([nb[k] % w, Math.floor(nb[k] / w)]); break; } break; }
        prev = cur; cur = nx;
      }
      return pts;
    }
    for (i = 0; i < w * h; i++) {
      if (!sk[i] || deg[i] === 2 || deg[i] === 0) continue;
      used[i] = 1;
      nbrs(i).forEach(function (nb) { if (used[nb] && deg[nb] === 2) return; if (deg[nb] !== 2 && nb < i) return; out.push({ pts: walk(i, nb), closed: false }); });
    }
    for (i = 0; i < w * h; i++) {
      if (!sk[i] || used[i] || deg[i] !== 2) continue;
      used[i] = 1; var nb0 = nbrs(i); if (!nb0.length) continue;
      var loop = walk(i, nb0[0]);
      out.push({ pts: loop, closed: loop.length > 8 });
    }
    return out;
  }
  function blurField(src, w, h, sigma) {
    var r = Math.ceil(sigma * 2.5), k = [], ks = 0;
    for (var i = -r; i <= r; i++) { var v = Math.exp(-i * i / (2 * sigma * sigma)); k.push(v); ks += v; }
    k = k.map(function (v) { return v / ks; });
    var tmp = new Float32Array(w * h), dst = new Float32Array(w * h);
    for (var y = 0; y < h; y++) for (var x = 0; x < w; x++) {
      var a = 0; for (var j = -r; j <= r; j++) a += src[y * w + clamp(x + j, 0, w - 1)] * k[j + r]; tmp[y * w + x] = a;
    }
    for (var y2 = 0; y2 < h; y2++) for (var x2 = 0; x2 < w; x2++) {
      var b = 0; for (var j2 = -r; j2 <= r; j2++) b += tmp[clamp(y2 + j2, 0, h - 1) * w + x2] * k[j2 + r]; dst[y2 * w + x2] = b;
    }
    return dst;
  }

  /* ---------------------------------------------- potrace -> shapes (+holes) */
  function buildShapes(plist, S, ox, oy) {
    var outers = [], holes = [];
    plist.forEach(function (p) {
      var raw = potraceToSegments(p.curve, 1 / S, ox || 0, oy || 0);
      var segs = cleanSegments(raw);
      var rec = { d: segsToD(segs), anchors: segs.length, pt: p.pt, area: Math.abs(p.area), minX: p.minX, minY: p.minY, maxX: p.maxX, maxY: p.maxY, holes: [] };
      (p.sign === '+' ? outers : holes).push(rec);
    });
    outers.sort(function (a, b) { return a.area - b.area; });
    holes.forEach(function (hl) {
      var px = hl.pt[0].x + 0.5, py = hl.pt[0].y + 0.5;
      for (var i = 0; i < outers.length; i++) {
        var o = outers[i];
        if (hl.minX < o.minX || hl.maxX > o.maxX || hl.minY < o.minY || hl.maxY > o.maxY) continue;
        if (o.area < hl.area) continue;
        if (pip(px, py, o.pt)) { o.holes.push(hl); return; }
      }
      if (outers.length) outers[outers.length - 1].holes.push(hl);
    });
    return outers.map(function (o) {
      return { d: o.d + o.holes.map(function (hh) { return hh.d; }).join(''), anchors: o.anchors + o.holes.reduce(function (s, hh) { return s + hh.anchors; }, 0), area: o.area / (S * S) };
    }).sort(function (a, b) { return b.area - a.area; });
  }

  function potraceToSegments(c, k, ox, oy) {
    var n = c.n, segs = [], P = function (q) { return { x: q.x * k + ox, y: q.y * k + oy }; };
    var cur = P(c.c[(n - 1) * 3 + 2]);
    for (var i = 0; i < n; i++) {
      var b = P(c.c[i * 3 + 1]), e = P(c.c[i * 3 + 2]);
      if (c.tag[i] === 'CURVE') { segs.push({ t: 'C', p0: cur, c1: P(c.c[i * 3]), c2: b, p1: e }); }
      else { segs.push({ t: 'L', p0: cur, p1: b }); segs.push({ t: 'L', p0: b, p1: e }); }
      cur = e;
    }
    return segs;
  }
  function segLen(s) { return Math.hypot(s.p1.x - s.p0.x, s.p1.y - s.p0.y); }
  function distToLine(p, a, b) {
    var dx = b.x - a.x, dy = b.y - a.y, l = Math.hypot(dx, dy);
    if (l < 1e-9) return Math.hypot(p.x - a.x, p.y - a.y);
    return Math.abs((p.x - a.x) * dy - (p.y - a.y) * dx) / l;
  }
  function dirOut(s) { var a = s.t === 'C' ? s.c1 : s.p1; var dx = a.x - s.p0.x, dy = a.y - s.p0.y; if (Math.hypot(dx, dy) < 1e-6 && s.t === 'C') { dx = s.c2.x - s.p0.x; dy = s.c2.y - s.p0.y; } var l = Math.hypot(dx, dy) || 1; return { x: dx / l, y: dy / l }; }
  function dirIn(s) { var a = s.t === 'C' ? s.c2 : s.p0; var dx = s.p1.x - a.x, dy = s.p1.y - a.y; if (Math.hypot(dx, dy) < 1e-6 && s.t === 'C') { dx = s.p1.x - s.c1.x; dy = s.p1.y - s.c1.y; } var l = Math.hypot(dx, dy) || 1; return { x: dx / l, y: dy / l }; }

  function chordDir(s) { var dx = s.p1.x - s.p0.x, dy = s.p1.y - s.p0.y, l = Math.hypot(dx, dy) || 1; return { x: dx / l, y: dy / l }; }
  function straightBody(s) {
    if (s.t === 'L') return true;
    if (segLen(s) < 3) return false;
    var a = bez(s, 0.18), b = bez(s, 0.82);
    for (var k = 1; k <= 7; k++) if (distToLine(bez(s, 0.18 + 0.64 * k / 8), a, b) > Math.max(0.35, 0.02 * segLen(s))) return false;
    return true;
  }
  function hasCornerEnd(segs, i) {
    var n = segs.length, s = segs[i], c = chordDir(s);
    var a = dirIn(segs[(i - 1 + n) % n]), b = dirOut(segs[(i + 1) % n]);
    if ((a.x * c.x + a.y * c.y) < 0.82 || (b.x * c.x + b.y * c.y) < 0.82) return true; // tangent corner > ~35deg
    if (s.t !== 'C') return false;
    // 'bent end' signature: straight body whose end handle swings > 20deg off the chord
    // (anti-alias rounding of a corner), while the neighbour's chord turns sharply
    var o = dirOut(s), e = dirIn(s), pa = chordDir(segs[(i - 1 + n) % n]), pb = chordDir(segs[(i + 1) % n]);
    var P = segs[(i - 1 + n) % n], N = segs[(i + 1) % n];
    return ((o.x * c.x + o.y * c.y) < 0.94 && (pa.x * c.x + pa.y * c.y) < 0.82 && straightBody(P)) ||
           ((e.x * c.x + e.y * c.y) < 0.94 && (pb.x * c.x + pb.y * c.y) < 0.82 && straightBody(N));
  }
  // Post-process Potrace output: straighten flat curves, remove collinear
  // mid-edge anchors, and restore crisp corners that anti-aliasing chamfered.
  var REF = null;
  // Least-squares line through the ORIGINAL outline along the middle of a
  // straight segment (ignores the rounded ends) -> unbiased edge direction.
  function refLine(sg) {
    var L = segLen(sg);
    if (!REF || L < 4) return { a: sg.p0, b: sg.p1 };
    var set = new Set(), n = Math.ceil(L);
    for (var k = 0; k <= n; k++) { var t = 0.2 + 0.6 * k / n; REF.collect({ x: sg.p0.x + (sg.p1.x - sg.p0.x) * t, y: sg.p0.y + (sg.p1.y - sg.p0.y) * t }, 0.9, set); }
    var pts = Array.from(set); if (pts.length < 4) return { a: sg.p0, b: sg.p1 };
    var mx = 0, my = 0; pts.forEach(function (p) { mx += p.x; my += p.y; }); mx /= pts.length; my /= pts.length;
    var sxx = 0, syy = 0, sxy = 0; pts.forEach(function (p) { var dx = p.x - mx, dy = p.y - my; sxx += dx * dx; syy += dy * dy; sxy += dx * dy; });
    var th = 0.5 * Math.atan2(2 * sxy, sxx - syy), ux = Math.cos(th), uy = Math.sin(th);
    if (ux * (sg.p1.x - sg.p0.x) + uy * (sg.p1.y - sg.p0.y) < 0) { ux = -ux; uy = -uy; }
    // residual check: if the outline is not straight there, keep the chord
    var res = 0; pts.forEach(function (p) { res = Math.max(res, Math.abs((p.x - mx) * uy - (p.y - my) * ux)); });
    if (res > 0.6) return { a: sg.p0, b: sg.p1 };
    var ta = (sg.p0.x - mx) * ux + (sg.p0.y - my) * uy, tb = (sg.p1.x - mx) * ux + (sg.p1.y - my) * uy;
    return { a: { x: mx + ux * ta, y: my + uy * ta }, b: { x: mx + ux * tb, y: my + uy * tb } };
  }
  // Exact ellipse/circle detection — ported from the original tool's
  // tryFitExactEllipseLoop (moment-based fit + radial check): a closed outline
  // that is an ellipse within 0.6px becomes 4 mathematically exact arcs.
  function fitEllipse(pts0, raw) {
    // uniform arc-length resampling (moment fits need evenly spaced samples)
    var pts = [], acc = 0, step = 0.5;
    for (var i0 = 0; i0 < pts0.length; i0++) {
      var A0 = pts0[i0], B0 = pts0[(i0 + 1) % pts0.length], L0 = Math.hypot(B0.x - A0.x, B0.y - A0.y);
      while (acc <= L0 && L0 > 0) { var f0 = acc / L0; pts.push({ x: A0.x + (B0.x - A0.x) * f0, y: A0.y + (B0.y - A0.y) * f0 }); acc += step; }
      acc -= L0;
    }
    var n = pts.length; if (n < 40) return null;
    var cx = 0, cy = 0; pts.forEach(function (p) { cx += p.x; cy += p.y; }); cx /= n; cy /= n;
    var m20 = 0, m02 = 0, m11 = 0;
    pts.forEach(function (p) { var dx = p.x - cx, dy = p.y - cy; m20 += dx * dx; m02 += dy * dy; m11 += dx * dy; });
    m20 /= n; m02 /= n; m11 /= n;
    var phi = 0.5 * Math.atan2(2 * m11, m20 - m02);
    if (Math.abs(m20 - m02) / Math.max(1e-9, m20 + m02) < 0.02) phi = 0;
    var cs = Math.cos(phi), sn = Math.sin(phi), su = 0, sv = 0;
    pts.forEach(function (p) { var dx = p.x - cx, dy = p.y - cy, u = dx * cs + dy * sn, v = -dx * sn + dy * cs; su += u * u; sv += v * v; });
    var a = Math.sqrt(2 * su / n), b = Math.sqrt(2 * sv / n);
    if (a < 2 || b < 2) return null;
    var corr = 0; pts.forEach(function (p) { var dx = p.x - cx, dy = p.y - cy, u = dx * cs + dy * sn, v = -dx * sn + dy * cs; corr += Math.hypot(u / a, v / b); });
    corr /= n; a *= corr; b *= corr;
    if (Math.abs(a - b) / Math.max(a, b) < 0.012) a = b = (a + b) / 2;
    var maxE = 0, sq = 0, mr = (a + b) / 2;
    pts.forEach(function (p) { var dx = p.x - cx, dy = p.y - cy, u = dx * cs + dy * sn, v = -dx * sn + dy * cs, e = Math.abs(Math.hypot(u / a, v / b) - 1) * mr; sq += e * e; if (e > maxE) maxE = e; });
    if (maxE > 0.6 || Math.sqrt(sq / n) > 0.25 || raw.length <= 4 && mr < 8) return null;
    var area = 0; raw.forEach(function (q) { area += q.p0.x * q.p1.y - q.p1.x * q.p0.y; });
    var sg = area >= 0 ? 1 : -1, K = 0.5522847498;
    function W(u, v) { return { x: cx + u * cs - v * sn, y: cy + u * sn + v * cs }; }
    var P = [W(0, -b), W(sg * a, 0), W(0, b), W(-sg * a, 0)];
    return [
      { t: 'C', p0: P[0], c1: W(sg * a * K, -b), c2: W(sg * a, -b * K), p1: P[1] },
      { t: 'C', p0: P[1], c1: W(sg * a, b * K), c2: W(sg * a * K, b), p1: P[2] },
      { t: 'C', p0: P[2], c1: W(-sg * a * K, b), c2: W(-sg * a, b * K), p1: P[3] },
      { t: 'C', p0: P[3], c1: W(-sg * a, -b * K), c2: W(-sg * a * K, -b), p1: P[0] }
    ];
  }
  function cloneSegs(a) { return a.map(function (q) { var o = { t: q.t, p0: { x: q.p0.x, y: q.p0.y }, p1: { x: q.p1.x, y: q.p1.y } }; if (q.t === 'C') { o.c1 = { x: q.c1.x, y: q.c1.y }; o.c2 = { x: q.c2.x, y: q.c2.y }; } return o; }); }
  function relink(a) { for (var i = 0; i < a.length; i++) a[(i + 1) % a.length].p0 = a[i].p1; return a; }
  function samplePath(segs) { var pts = []; segs.forEach(function (q) { var n = Math.max(2, Math.ceil(segLen(q) * 2 + (q.t === 'C' ? Math.hypot(q.c1.x - q.p0.x, q.c1.y - q.p0.y) + Math.hypot(q.p1.x - q.c2.x, q.p1.y - q.c2.y) : 0))); for (var k = 0; k < n; k++) { var t = k / n; pts.push(q.t === 'C' ? bez(q, t) : { x: q.p0.x + (q.p1.x - q.p0.x) * t, y: q.p0.y + (q.p1.y - q.p0.y) * t }); } }); return pts; }
  function Grid(pts) { this.m = {}; var self = this; pts.forEach(function (p) { var k = Math.floor(p.x) + ',' + Math.floor(p.y); (self.m[k] || (self.m[k] = [])).push(p); }); }
  Grid.prototype.collect = function (p, R, out) {
    var cx = Math.floor(p.x), cy = Math.floor(p.y), r = Math.ceil(R);
    for (var dy = -r; dy <= r; dy++) for (var dx = -r; dx <= r; dx++) { var a = this.m[(cx + dx) + ',' + (cy + dy)]; if (!a) continue; for (var i = 0; i < a.length; i++) if (Math.hypot(a[i].x - p.x, a[i].y - p.y) <= R) out.add(a[i]); }
  };
  Grid.prototype.near = function (p, R) {
    var best = Infinity, cx = Math.floor(p.x), cy = Math.floor(p.y), r = Math.ceil(R);
    for (var dy = -r; dy <= r; dy++) for (var dx = -r; dx <= r; dx++) { var a = this.m[(cx + dx) + ',' + (cy + dy)]; if (!a) continue; for (var i = 0; i < a.length; i++) { var d = Math.hypot(a[i].x - p.x, a[i].y - p.y); if (d < best) best = d; } }
    return best;
  };
  function cornerVerts(cand) {
    var v = [];
    for (var i = 0; i < cand.length; i++) { var a = dirIn(cand[(i - 1 + cand.length) % cand.length]), b = dirOut(cand[i]); if (a.x * b.x + a.y * b.y < 0.87) v.push(cand[i].p0); }
    return v;
  }
  function deviates(cand, refPts, refGrid, lim) {
    if (cand.length < 2) return true;
    var cp = samplePath(cand), cg = new Grid(cp), cv = cornerVerts(cand);
    for (var i = 0; i < cp.length; i++) {
      var d = refGrid.near(cp[i], 3);
      if (d <= lim) continue;
      // near a sharpened corner apex the rounded original may lie further away
      var nearApex = cv.some(function (v) { return Math.hypot(v.x - cp[i].x, v.y - cp[i].y) < 3; });
      if (!nearApex || d > 2.6) return true;
    }
    for (var j = 0; j < refPts.length; j++) if (cg.near(refPts[j], lim + 0.6) > lim) return true;
    return false;
  }
  // Each clean-up stage is accepted only if the outline stays within a small
  // distance of the original Potrace outline (no stage can ever damage a shape).
  function cleanSegments(raw) {
    var refPts = samplePath(raw), refGrid = new Grid(refPts), cur = raw;
    REF = refGrid;
    function stage(fn, lim) {
      var cand = fn(relink(cloneSegs(cur)));
      if (cand && !deviates(cand, refPts, refGrid, lim)) cur = relink(cand);
    }
    stage(function (segs) {
      var flags = segs.map(function (s, i) { return s.t === 'C' && hasCornerEnd(segs, i); });
      segs.forEach(function (s, i) {
        var stol = flags[i] ? Math.max(0.3, 0.012 * segLen(s)) : 0.06;
        if (s.t === 'C' && segLen(s) > 0.5 && distToLine(s.c1, s.p0, s.p1) < stol && distToLine(s.c2, s.p0, s.p1) < stol) { s.t = 'L'; delete s.c1; delete s.c2; }
      });
      var changed = true, guard = 0;
      while (changed && segs.length > 3 && guard++ < 20) {
        changed = false;
        for (var i = 0; i < segs.length && segs.length > 3; i++) {
          var a = segs[i], b = segs[(i + 1) % segs.length];
          if (a.t === 'L' && b.t === 'L' && distToLine(a.p1, a.p0, b.p1) < Math.max(0.22, 0.012 * (segLen(a) + segLen(b)))) {
            var da = dirIn(a), db = dirOut(b);
            if (da.x * db.x + da.y * db.y > 0.9) { a.p1 = b.p1; segs.splice((i + 1) % segs.length, 1); i--; changed = true; }
          }
        }
        if (collapseChamfers(segs)) changed = true;
      }
      return segs;
    }, 1.0);
    stage(function (segs) { segs = snapCorners(segs); if (collapseChamfers(segs)) segs = snapCorners(segs, true); return segs; }, 1.0);
    stage(function (segs) { return simplifyRuns(segs, FIT_TOL); }, FIT_TOL + 0.35);
    stage(mergeStraightRuns, 1.0);
    stage(function () { return fitEllipse(refPts, raw); }, 0.7);
    return cur;
  }

  // A short bevel/round between two straight-ish edges is anti-alias or blur
  // rounding of a sharp corner: extend the neighbours to their intersection.
  function collapseChamfers(segs) {
    var changed = false, guard = 0;
    function isLong(q) { return q.t === 'L' && segLen(q) >= 4; }
    function sample(q, t) { return q.t === 'C' ? bez(q, t) : { x: q.p0.x + (q.p1.x - q.p0.x) * t, y: q.p0.y + (q.p1.y - q.p0.y) * t }; }
    function distSeg(p, a, b) {
      var dx = b.x - a.x, dy = b.y - a.y, l2 = dx * dx + dy * dy;
      var t = l2 > 0 ? clamp(((p.x - a.x) * dx + (p.y - a.y) * dy) / l2, 0, 1) : 0;
      return Math.hypot(p.x - a.x - dx * t, p.y - a.y - dy * t);
    }
    var again = true;
    while (again && guard++ < 50 && segs.length > 3) {
      again = false;
      for (var i = 0; i < segs.length; i++) {
        var A = segs[i]; if (!isLong(A)) continue;
        var run = [], tot = 0, k = (i + 1) % segs.length;
        while (k !== i && !isLong(segs[k]) && run.length < 6) { run.push(k); tot += segLen(segs[k]); k = (k + 1) % segs.length; }
        if (!run.length || k === i || !isLong(segs[k]) || tot > 16) continue;
        var Bq = segs[k], la = refLine(A), lb = refLine(Bq);
        var d1 = dirIn({ t: 'L', p0: la.a, p1: la.b }), d2 = dirOut({ t: 'L', p0: lb.a, p1: lb.b });
        if (d1.x * d2.x + d1.y * d2.y > 0.87) continue; // < 30deg: not a corner
        var det = d1.x * d2.y - d1.y * d2.x; if (Math.abs(det) < 0.1) continue;
        var t = ((lb.a.x - la.b.x) * d2.y - (lb.a.y - la.b.y) * d2.x) / det;
        var X = { x: la.b.x + d1.x * t, y: la.b.y + d1.y * t };
        var u = ((X.x - lb.a.x) * d2.x + (X.y - lb.a.y) * d2.y);
        if (t < -0.3 || u > 0.3 || t > tot + 1 || -u > tot + 1) continue;
        var midR = sample(segs[run[Math.floor(run.length / 2)]], 0.5);
        if (Math.hypot(X.x - midR.x, X.y - midR.y) > Math.min(3, tot * 0.6 + 0.6)) continue;
        var ok = true;
        for (var r = 0; r < run.length && ok; r++) for (var st = 0; st <= 4; st++) {
          var p = sample(segs[run[r]], st / 4);
          if (Math.min(distSeg(p, A.p0, X), distSeg(p, X, Bq.p1)) > 0.9) { ok = false; break; }
        }
        if (!ok) continue;
        A.p1 = X; Bq.p0 = X;
        run.sort(function (x, y) { return y - x; }).forEach(function (idx) { segs.splice(idx, 1); });
        changed = again = true;
        break;
      }
    }
    // drop degenerate micro-segments (< 0.35px)
    for (var j = 0; j < segs.length && segs.length > 3; j++) {
      var q = segs[j];
      if (segLen(q) >= 0.35 || (q.t === 'C' && Math.hypot(q.c1.x - q.p0.x, q.c1.y - q.p0.y) > 0.5)) continue;
      var nn = segs[(j + 1) % segs.length];
      if (nn.t === 'C') nn.c1 = { x: nn.c1.x + q.p0.x - nn.p0.x, y: nn.c1.y + q.p0.y - nn.p0.y };
      nn.p0 = q.p0; segs.splice(j, 1); j--; changed = true;
    }
    return changed;
  }

  // Consecutive straight pieces that together form one straight edge -> one line.
  function mergeStraightRuns(segs) {
    var n = segs.length; if (n < 4) return segs;
    var isS = segs.map(function (q) { return q.t === 'L' || straightBody(q); });
    var out = [], i = 0, start = 0;
    // start at a non-straight segment (or a corner) so runs don't wrap awkwardly
    for (var k = 0; k < n; k++) if (!isS[k]) { start = (k + 1) % n; break; }
    while (i < n) {
      var a = (start + i) % n;
      if (!isS[a]) { out.push(segs[a]); i++; continue; }
      var j = i, pts = [], bestJ = i;
      sampleSeg(segs[a], pts, false);
      while (j + 1 < n && isS[(start + j + 1) % n]) {
        var nx = segs[(start + j + 1) % n], np = pts.slice();
        sampleSeg(nx, np, true);
        var P0 = segs[a].p0, P1 = nx.p1, chord = Math.hypot(P1.x - P0.x, P1.y - P0.y), tol = clamp(chord * 0.004, 0.3, 0.7), ok = chord > 2;
        for (var q = 0; q < np.length && ok; q++) if (distToLine(np[q], P0, P1) > tol) ok = false;
        if (!ok) break;
        pts = np; j++; bestJ = j;
      }
      if (bestJ > i) { out.push({ t: 'L', p0: segs[a].p0, p1: segs[(start + bestJ) % n].p1 }); i = bestJ + 1; }
      else { out.push(segs[a]); i++; }
    }
    return out.length >= 3 ? out : segs;
  }

  /* ---- global run simplification (line runs + Schneider cubic refit) ---- */
  var FIT_TOL = 0.45;
  function sampleSeg(sg, out, skipFirst) {
    var n = Math.max(2, Math.ceil(segLen(sg) * (sg.t === 'C' ? 1.5 : 0.5)));
    if (sg.t === 'C') { var c1 = Math.hypot(sg.c1.x - sg.p0.x, sg.c1.y - sg.p0.y) + Math.hypot(sg.c2.x - sg.c1.x, sg.c2.y - sg.c1.y) + Math.hypot(sg.p1.x - sg.c2.x, sg.p1.y - sg.c2.y); n = Math.max(3, Math.ceil(c1 * 1.5)); }
    for (var k = skipFirst ? 1 : 0; k <= n; k++) {
      var t = k / n;
      out.push(sg.t === 'C' ? bez(sg, t) : { x: sg.p0.x + (sg.p1.x - sg.p0.x) * t, y: sg.p0.y + (sg.p1.y - sg.p0.y) * t });
    }
  }
  function simplifyRuns(segs, tol) {
    var n = segs.length; if (n < 2) return segs;
    var corner = new Array(n), nc = 0;
    // corner = the outline really turns when looked at over +-4px of arc length
    var poly = [], segStart = [];
    segs.forEach(function (sg) { segStart.push(poly.length); sampleSeg(sg, poly, true); });
    var cum = [0]; for (var q0 = 1; q0 < poly.length; q0++) cum.push(cum[q0 - 1] + Math.hypot(poly[q0].x - poly[q0 - 1].x, poly[q0].y - poly[q0 - 1].y));
    var total = cum[cum.length - 1] + Math.hypot(poly[0].x - poly[poly.length - 1].x, poly[0].y - poly[poly.length - 1].y);
    function at(sv) { sv = ((sv % total) + total) % total; var lo = 0, hi = cum.length - 1; while (lo < hi) { var mid = (lo + hi + 1) >> 1; if (cum[mid] <= sv) lo = mid; else hi = mid - 1; } return poly[lo]; }
    for (var j = 0; j < n; j++) {
      var a = dirIn(segs[(j - 1 + n) % n]), b = dirOut(segs[j]);
      var sharp = (a.x * b.x + a.y * b.y) < 0.9; // > ~25deg tangent break
      if (sharp && total > 24) {
        var P = segs[j].p0, sj = cum[Math.max(0, segStart[j] - 1)] || 0;
        var A = at(sj - 4), B = at(sj + 4);
        var u1x = P.x - A.x, u1y = P.y - A.y, u2x = B.x - P.x, u2y = B.y - P.y, l1 = Math.hypot(u1x, u1y) || 1, l2 = Math.hypot(u2x, u2y) || 1;
        // keep only turns that are also visible at a 4px scale (> ~35deg)
        sharp = (u1x * u2x + u1y * u2y) / (l1 * l2) < 0.82 || segs[j].t === 'L' && segLen(segs[j]) >= 4 || segs[(j - 1 + n) % n].t === 'L' && segLen(segs[(j - 1 + n) % n]) >= 4;
      }
      corner[j] = sharp;
      if (corner[j]) nc++;
    }
    var start = 0;
    if (nc) { while (!corner[start]) start++; }
    var runs = [], cur = [];
    for (var k = 0; k < n; k++) {
      var idx = (start + k) % n;
      if (k > 0 && corner[idx]) { runs.push(cur); cur = []; }
      cur.push(segs[idx]);
    }
    runs.push(cur);
    var out = [];
    runs.forEach(function (run) {
      var P0 = run[0].p0, P1 = run[run.length - 1].p1, closed = !nc;
      var chord = Math.hypot(P1.x - P0.x, P1.y - P0.y);
      // 1. a corner-to-corner run made only of straight pieces -> one line
      if (!closed && chord >= 3 && run.length > 1 && run.every(straightBody)) {
        var pts = [];
        run.forEach(function (sg, i) { sampleSeg(sg, pts, i > 0); });
        var md = 0; for (var i = 0; i < pts.length && md <= 0.3; i++) md = Math.max(md, distToLine(pts[i], P0, P1));
        if (md <= 0.3) { out.push({ t: 'L', p0: P0, p1: P1 }); return; }
      }
      // 2. refit maximal curve-only sub-runs (lines and their end points are kept)
      var k = 0;
      while (k < run.length) {
        var curvy = function (q) { return q.t === 'C' || segLen(q) < 4; };
        if (!curvy(run[k])) { out.push(run[k]); k++; continue; }
        var e = k; while (e + 1 < run.length && curvy(run[e + 1])) e++;
        var sub = run.slice(k, e + 1);
        k = e + 1;
        if (sub.length < 2 || !sub.some(function (q) { return q.t === 'C'; })) { Array.prototype.push.apply(out, sub); continue; }
        var sp = [];
        sub.forEach(function (sg, i) { sampleSeg(sg, sp, i > 0); });
        var mnx = Infinity, mny = Infinity, mxx = -Infinity, mxy = -Infinity;
        sp.forEach(function (p) { mnx = Math.min(mnx, p.x); mny = Math.min(mny, p.y); mxx = Math.max(mxx, p.x); mxy = Math.max(mxy, p.y); });
        var size = Math.max(mxx - mnx, mxy - mny), t2 = Math.min(tol, Math.max(0.12, size * 0.025));
        var whole = closed && sub.length === run.length;
        var tA = dirOut(sub[0]), tB = dirIn(sub[sub.length - 1]);
        if (whole) tB = tA;
        var fit = [];
        fitCubic(sp, 0, sp.length - 1, tA, { x: -tB.x, y: -tB.y }, t2, fit, 0);
        Array.prototype.push.apply(out, fit.length < sub.length ? fit : sub);
      }
    });
    // reconnect exactly
    for (var q = 0; q < out.length; q++) {
      var nx = out[(q + 1) % out.length];
      if (out[q].p1 !== nx.p0) { var m = nx.p0; if (out[q].t === 'C') out[q].c2 = { x: out[q].c2.x + m.x - out[q].p1.x, y: out[q].c2.y + m.y - out[q].p1.y }; out[q].p1 = m; }
    }
    return out;
  }
  // Schneider, "An Algorithm for Automatically Fitting Digitized Curves" (Graphics Gems 1990)
  function fitCubic(P, first, last, tHat1, tHat2, tol, out, depth) {
    var nPts = last - first + 1;
    if (nPts <= 2) {
      var d = Math.hypot(P[last].x - P[first].x, P[last].y - P[first].y) / 3;
      out.push({ t: 'C', p0: P[first], c1: { x: P[first].x + tHat1.x * d, y: P[first].y + tHat1.y * d }, c2: { x: P[last].x + tHat2.x * d, y: P[last].y + tHat2.y * d }, p1: P[last] });
      return;
    }
    var u = chordParam(P, first, last), bz = genBezier(P, first, last, u, tHat1, tHat2), err = maxErr(P, first, last, bz, u);
    if (err.e < tol) { out.push(bz); return; }
    if (err.e < tol * 4) {
      for (var it = 0; it < 6; it++) {
        u = reparam(P, first, last, u, bz); bz = genBezier(P, first, last, u, tHat1, tHat2); err = maxErr(P, first, last, bz, u);
        if (err.e < tol) { out.push(bz); return; }
      }
    }
    if (depth > 12 || nPts < 6) { out.push(bz); return; }
    var sp = clamp(err.i, first + 2, last - 2);
    var c = { x: P[sp - 1].x - P[sp + 1].x, y: P[sp - 1].y - P[sp + 1].y }, cl = Math.hypot(c.x, c.y) || 1; c = { x: c.x / cl, y: c.y / cl };
    fitCubic(P, first, sp, tHat1, c, tol, out, depth + 1);
    fitCubic(P, sp, last, { x: -c.x, y: -c.y }, tHat2, tol, out, depth + 1);
  }
  function chordParam(P, a, b) {
    var u = [0];
    for (var i = a + 1; i <= b; i++) u.push(u[u.length - 1] + Math.hypot(P[i].x - P[i - 1].x, P[i].y - P[i - 1].y));
    var L = u[u.length - 1] || 1; return u.map(function (v) { return v / L; });
  }
  function genBezier(P, a, b, u, t1, t2) {
    var p0 = P[a], p3 = P[b], C00 = 0, C01 = 0, C11 = 0, X0 = 0, X1 = 0;
    for (var i = 0; i < u.length; i++) {
      var t = u[i], mt = 1 - t, b0 = mt * mt * mt, b1 = 3 * t * mt * mt, b2 = 3 * t * t * mt, b3 = t * t * t;
      var A1x = t1.x * b1, A1y = t1.y * b1, A2x = t2.x * b2, A2y = t2.y * b2;
      C00 += A1x * A1x + A1y * A1y; C01 += A1x * A2x + A1y * A2y; C11 += A2x * A2x + A2y * A2y;
      var tx = P[a + i].x - (p0.x * (b0 + b1) + p3.x * (b2 + b3)), ty = P[a + i].y - (p0.y * (b0 + b1) + p3.y * (b2 + b3));
      X0 += A1x * tx + A1y * ty; X1 += A2x * tx + A2y * ty;
    }
    var det = C00 * C11 - C01 * C01, seg = Math.hypot(p3.x - p0.x, p3.y - p0.y), eps = 1e-6 * seg;
    var al = det !== 0 ? (X0 * C11 - X1 * C01) / det : 0, ar = det !== 0 ? (C00 * X1 - C01 * X0) / det : 0;
    if (!(al > eps) || !(ar > eps) || al > seg * 2 || ar > seg * 2) { al = ar = seg / 3; }
    return { t: 'C', p0: p0, c1: { x: p0.x + t1.x * al, y: p0.y + t1.y * al }, c2: { x: p3.x + t2.x * ar, y: p3.y + t2.y * ar }, p1: p3 };
  }
  function maxErr(P, a, b, bz, u) {
    var e = 0, idx = Math.floor((a + b) / 2);
    for (var i = 1; i < u.length - 1; i++) { var q = bez(bz, u[i]), d = Math.hypot(q.x - P[a + i].x, q.y - P[a + i].y); if (d > e) { e = d; idx = a + i; } }
    return { e: e, i: idx };
  }
  function reparam(P, a, b, u, bz) {
    return u.map(function (t, i) {
      var q = bez(bz, t), mt = 1 - t;
      var d1 = { x: 3 * (mt * mt * (bz.c1.x - bz.p0.x) + 2 * mt * t * (bz.c2.x - bz.c1.x) + t * t * (bz.p1.x - bz.c2.x)), y: 3 * (mt * mt * (bz.c1.y - bz.p0.y) + 2 * mt * t * (bz.c2.y - bz.c1.y) + t * t * (bz.p1.y - bz.c2.y)) };
      var d2 = { x: 6 * (mt * (bz.c2.x - 2 * bz.c1.x + bz.p0.x) + t * (bz.p1.x - 2 * bz.c2.x + bz.c1.x)), y: 6 * (mt * (bz.c2.y - 2 * bz.c1.y + bz.p0.y) + t * (bz.p1.y - 2 * bz.c2.y + bz.c1.y)) };
      var dx = q.x - P[a + i].x, dy = q.y - P[a + i].y, num = dx * d1.x + dy * d1.y, den = d1.x * d1.x + d1.y * d1.y + dx * d2.x + dy * d2.y;
      return den === 0 ? t : clamp(t - num / den, 0, 1);
    });
  }

  function bez(s, t) {
    var u = 1 - t;
    return { x: u * u * u * s.p0.x + 3 * u * u * t * s.c1.x + 3 * u * t * t * s.c2.x + t * t * t * s.p1.x,
             y: u * u * u * s.p0.y + 3 * u * u * t * s.c1.y + 3 * u * t * t * s.c2.y + t * t * t * s.p1.y };
  }
  // Straight edges whose ends were bent by anti-aliasing become true lines, and
  // every junction of two straight edges is moved to their exact intersection.
  function snapCorners(segs, again) {
    var n = segs.length, lines = new Array(n);
    for (var i = 0; i < n; i++) {
      var s = segs[i];
      if (s.t === 'L') { if (segLen(s) >= 1.2) lines[i] = refLine(s); continue; }
      if (segLen(s) < 3 || !hasCornerEnd(segs, i)) continue;
      var a = bez(s, 0.18), b = bez(s, 0.82), ok = true;
      for (var k = 1; k <= 7 && ok; k++) { if (distToLine(bez(s, 0.18 + 0.64 * k / 8), a, b) > Math.max(0.35, 0.02 * segLen(s))) ok = false; }
      if (!ok || distToLine(s.p0, a, b) > 1.2 || distToLine(s.p1, a, b) > 1.2) continue;
      lines[i] = { a: a, b: b, wasCurve: true };
    }
    // snap near-horizontal / near-vertical edges exactly onto the axis
    for (var ii = 0; ii < n; ii++) {
      var ln = lines[ii]; if (!ln) continue;
      var ddx = ln.b.x - ln.a.x, ddy = ln.b.y - ln.a.y, LL = Math.hypot(ddx, ddy);
      if (LL < 5) continue;
      var mx = (ln.a.x + ln.b.x) / 2, my = (ln.a.y + ln.b.y) / 2;
      if (Math.abs(ddy) / LL < 0.05) lines[ii] = { a: { x: ln.a.x, y: my }, b: { x: ln.b.x, y: my }, wasCurve: ln.wasCurve };
      else if (Math.abs(ddx) / LL < 0.05) lines[ii] = { a: { x: mx, y: ln.a.y }, b: { x: mx, y: ln.b.y }, wasCurve: ln.wasCurve };
    }
    function dir(l) { var dx = l.b.x - l.a.x, dy = l.b.y - l.a.y, L = Math.hypot(dx, dy) || 1; return { x: dx / L, y: dy / L }; }
    function proj(p, l) { var d = dir(l), t = (p.x - l.a.x) * d.x + (p.y - l.a.y) * d.y; return { x: l.a.x + d.x * t, y: l.a.y + d.y * t }; }
    var newPt = new Array(n);  // new start point of segment i (= end of i-1)
    for (var j = 0; j < n; j++) {
      var pi = (j - 1 + n) % n, P = segs[j].p0, l1 = lines[pi], l2 = lines[j], q = null;
      if (l1 && l2) {
        var d1 = dir(l1), d2 = dir(l2), det = d1.x * d2.y - d1.y * d2.x;
        if (Math.abs(det) > 0.42) { // > ~25deg turn: corner at the exact intersection
          var t = ((l2.a.x - l1.a.x) * d2.y - (l2.a.y - l1.a.y) * d2.x) / det;
          q = { x: l1.a.x + d1.x * t, y: l1.a.y + d1.y * t };
        } else if (d1.x * d2.x + d1.y * d2.y > 0) {
          var q1 = proj(P, l1), q2 = proj(P, l2); q = { x: (q1.x + q2.x) / 2, y: (q1.y + q2.y) / 2 };
        }
      } else if (l1 && !l1.wasCurve) q = proj(P, l1);
      else if (l2 && !l2.wasCurve) q = proj(P, l2);
      else if (l1) q = proj(P, l1);
      else if (l2) q = proj(P, l2);
      if (q && Math.hypot(q.x - P.x, q.y - P.y) < 1.2) newPt[j] = q;
    }
    for (var m = 0; m < n; m++) {
      var sg = segs[m], np0 = newPt[m], np1 = newPt[(m + 1) % n];
      if (lines[m]) { sg.t = 'L'; delete sg.c1; delete sg.c2; }
      if (sg.t === 'C') {
        if (np0) { sg.c1 = { x: sg.c1.x + np0.x - sg.p0.x, y: sg.c1.y + np0.y - sg.p0.y }; }
        if (np1) { sg.c2 = { x: sg.c2.x + np1.x - sg.p1.x, y: sg.c2.y + np1.y - sg.p1.y }; }
      }
      if (np0) sg.p0 = np0;
      if (np1) sg.p1 = np1;
    }
    // merge any lines that became collinear
    var merged = false;
    for (var r = 0; r < segs.length && segs.length > 3; r++) {
      var A1 = segs[r], B1 = segs[(r + 1) % segs.length];
      if (A1.t === "L" && B1.t === "L" && distToLine(A1.p1, A1.p0, B1.p1) < Math.max(0.25, 0.012 * (segLen(A1) + segLen(B1)))) {
        var da = dirIn(A1), db = dirOut(B1);
        if (da.x * db.x + da.y * db.y > 0.95) { A1.p1 = B1.p1; segs.splice((r + 1) % segs.length, 1); r--; merged = true; }
      }
    }
    return merged && !again ? snapCorners(segs, true) : segs;
  }
  function segsToD(segs) {
    var d = ['M' + f(segs[0].p0.x) + ' ' + f(segs[0].p0.y)];
    segs.forEach(function (s) {
      if (s.t === 'C') d.push('C' + f(s.c1.x) + ' ' + f(s.c1.y) + ' ' + f(s.c2.x) + ' ' + f(s.c2.y) + ' ' + f(s.p1.x) + ' ' + f(s.p1.y));
      else d.push('L' + f(s.p1.x) + ' ' + f(s.p1.y));
    });
    return d.join('') + 'Z';
  }
  function pip(x, y, pts) {
    var inside = false;
    for (var i = 0, j = pts.length - 1; i < pts.length; j = i++) {
      var xi = pts[i].x, yi = pts[i].y, xj = pts[j].x, yj = pts[j].y;
      if ((yi > y) !== (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi) inside = !inside;
    }
    return inside;
  }
  function f(v) { var s = (Math.round(v * 100) / 100).toString(); return s; }

  function buildSVG(layers, w, h, ow, oh, strokes, detailShapes) {
    var out = ['<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" viewBox="0 0 ' + w + ' ' + h + '" width="' + ow + '" height="' + oh + '">'];
    var defs = [], blurs = {}, clips = {};
    layers.forEach(function (l, idx) {
      var g = l.fill, st;
      if (g.type === 'linear' || g.type === 'radial') {
        l.ref = 'grad' + (idx + 1);
        st = g.stops.map(function (s) { return '<stop offset="' + f(s.offset) + '" stop-color="' + s.color + '"/>'; }).join('');
        if (g.type === 'linear') defs.push('<linearGradient id="' + l.ref + '" gradientUnits="userSpaceOnUse" x1="' + f(g.x1) + '" y1="' + f(g.y1) + '" x2="' + f(g.x2) + '" y2="' + f(g.y2) + '">' + st + '</linearGradient>');
        else defs.push('<radialGradient id="' + l.ref + '" gradientUnits="userSpaceOnUse" cx="' + f(g.cx) + '" cy="' + f(g.cy) + '" r="' + f(g.r) + '">' + st + '</radialGradient>');
      }
      if (l.blur) {
        var bk = (Math.round(l.blur * 2) / 2).toString();
        if (!blurs[bk]) { blurs[bk] = 'soft' + bk.replace('.', '_'); defs.push('<filter id="' + blurs[bk] + '" x="-60%" y="-60%" width="220%" height="220%" color-interpolation-filters="sRGB"><feGaussianBlur stdDeviation="' + bk + '"/></filter>'); }
        l.filt = blurs[bk];
        if (clips[l.clipTo] === undefined) {
          clips[l.clipTo] = 'clip' + (l.clipTo + 1);
          layers[l.clipTo].single = 'shape' + (l.clipTo + 1);
          defs.push('<clipPath id="' + clips[l.clipTo] + '"><use xlink:href="#' + layers[l.clipTo].single + '" clip-rule="evenodd"/></clipPath>');
        }
        l.clip = clips[l.clipTo];
      }
    });
    if (defs.length) out.push('<defs>' + defs.join('') + '</defs>');
    layers.forEach(function (l, idx) {
      var fill = l.ref ? 'url(#' + l.ref + ')' : l.fill.color;
      if (l.blur) {
        // soft-edged shading shape, clipped to the region it shades
        out.push('<g id="layer' + (idx + 1) + '" clip-path="url(#' + l.clip + ')"><g fill="' + fill + '" fill-rule="evenodd" filter="url(#' + l.filt + ')">');
        l.shapes.forEach(function (s) { out.push('<path d="' + s.d + '"/>'); });
        out.push('</g></g>');
        return;
      }
      out.push('<g id="layer' + (idx + 1) + '" fill="' + fill + '" fill-rule="evenodd">');
      if (l.single) out.push('<path id="' + l.single + '" d="' + l.shapes.map(function (s) { return s.d; }).join('') + '"/>');
      else l.shapes.forEach(function (s) { out.push('<path d="' + s.d + '"/>'); });
      out.push('</g>');
    });
    if (strokes && strokes.length) {
      out.push('<g id="strokes" fill="none" stroke-linecap="round" stroke-linejoin="round">');
      strokes.forEach(function (st) { st.d.forEach(function (d) { out.push('<path d="' + d + '" stroke="' + st.color + '" stroke-width="' + f(st.width) + '"/>'); }); });
      out.push('</g>');
    }
    if (detailShapes && detailShapes.length) {
      out.push('<g id="details">');
      detailShapes.forEach(function (ds) {
        if (ds.kind === 'stroke') out.push('<path d="' + ds.d.join('') + '" fill="none" stroke="' + ds.color + '" stroke-width="' + f(ds.width) + '" stroke-linecap="round" stroke-linejoin="round"/>');
        else out.push('<path d="' + ds.d + '" fill="' + ds.color + '" fill-rule="evenodd"/>');
      });
      out.push('</g>');
    }
    out.push('</svg>');
    return out.join('\n');
  }

  var api = { trace: trace, version: '3.0.0', _internal: { detectDetails: detectDetails, fingerprint: fingerprint, learned: function () { return LEARNED; } } };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  root.CleanTrace = api;
})(typeof self !== 'undefined' ? self : this);
