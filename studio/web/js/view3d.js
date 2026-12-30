// Minimal 3-D viewer on a 2-D canvas: orthographic / perspective camera,
// orbit (left drag), pan (right or shift drag), zoom (wheel), painter's
// algorithm for faces, lines and points, face picking, axis triad.
//
//   const v = new View3D(container, {onHover: (face) => ...});
//   v.setScene({faces:[{pts:[[x,y,z],...], fill, stroke, data}], lines:[{a,b,color,width}], points:[{p,color,r}]});
//   v.fit(); v.render();
//
// Editing layer (used by the geometry tabs): scene.handles = [{id, p, r, color, shape, from, label}] are drawn
// on top and can be dragged; scene.labels = [{p, text, color, dx, dy}] are text tags.
//   opts.onHandleDrag(handle, info, view)  info = {mx, my, dx, dy, shift}  (pixels, relative to the press)
//   opts.onHandleDown / onHandleUp(handle, moved)
//   opts.onPick(data|null, event)          click (no drag) on a face with .data, or on empty space
//   view.planeHit(mx, my, P0, n) -> world point on the plane through P0 with normal n (orthographic camera)
//   view.axisDelta(dx, dy, a) -> world distance along unit vector a that a screen drag (dx, dy) corresponds to

import { fitCanvas } from './util.js';

const D2R = Math.PI / 180;
const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const norm = (a) => { const l = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };

// aircraft convention (B82), as in nodemap.js: Front = from ahead of the nose looking aft (the y-z plane: span, dihedral,
// bending), Side = from the left (the x-z plane), Top = from above (x-y)
export const VIEWS = { iso: [-60, 30], below: [-60, -30], top: [-90, 89.9], front: [180, 0.01], side: [-90, 0.01], rear: [0, 25] };

export class View3D {
  constructor(container, opts = {}) {
    this.box = container;
    this.box.classList.add('view3d');
    this.canvas = document.createElement('canvas');
    this.overlay = document.createElement('div'); this.overlay.className = 'overlay';
    this.readout = document.createElement('div'); this.readout.className = 'readout';
    this.box.append(this.canvas, this.overlay, this.readout);
    this.opts = { perspective: false, background: null, triad: true, ...opts };
    this.scene = { faces: [], lines: [], points: [], handles: [], labels: [] };
    this.target = [0, 0, 0]; this.radius = 1;
    [this.yaw, this.pitch] = VIEWS[opts.view || 'iso'];
    this.zoom = 1;
    // opts.export: a PNG button (top right) that saves the view as shown, with its caption and colour scale
    if (this.opts.export) {
      const b = document.createElement('button');
      b.type = 'button'; b.className = 'v3exp'; b.textContent = 'PNG'; b.title = 'Save this view as a PNG picture (as shown: caption, colour scale)';
      b.addEventListener('click', (e) => { e.stopPropagation(); this.savePng(); });
      b.addEventListener('pointerdown', (e) => e.stopPropagation());
      this.box.appendChild(b);
    }
    this._bind();
    this.ro = new ResizeObserver(() => this.render());
    this.ro.observe(this.box);
  }

  /** The canvas with the overlays laid on it (caption, read-out, colour scale): their canvases and text are copied. */
  savePng(name) {
    const W = this.box.clientWidth, H = this.box.clientHeight, k = 2;
    const c = document.createElement('canvas'); c.width = W * k; c.height = H * k;
    const ctx = c.getContext('2d'); ctx.scale(k, k);
    const B = this.box.getBoundingClientRect();
    const g = ctx.createLinearGradient(0, 0, 0, H); g.addColorStop(0, '#fbfaf6'); g.addColorStop(1, '#ece9e0');
    ctx.fillStyle = this.opts.background || g; ctx.fillRect(0, 0, W, H);
    ctx.drawImage(this.canvas, 0, 0, W, H);
    const clear = (v) => !v || v === 'transparent' || /rgba\([^)]*,\s*0\)$/.test(v);
    for (const e of this.box.querySelectorAll('*')) {
      if (e === this.canvas || e.closest('.v3exp')) continue;
      const cs = getComputedStyle(e); if (cs.display === 'none' || cs.visibility === 'hidden' || e.closest('[hidden]')) continue;
      const r = e.getBoundingClientRect(); if (r.width < 1 || r.height < 1) continue;
      const x = r.left - B.left, y = r.top - B.top;
      if (!clear(cs.backgroundColor)) { ctx.fillStyle = cs.backgroundColor; ctx.fillRect(x, y, r.width, r.height); }
      if (e.tagName === 'CANVAS') { ctx.drawImage(e, x, y, r.width, r.height); continue; }
      const t = [...e.childNodes].filter((n) => n.nodeType === 3).map((n) => n.textContent).join('').trim();
      if (!t) continue;
      ctx.fillStyle = cs.color; ctx.font = `${cs.fontWeight} ${cs.fontSize} ${cs.fontFamily}`; ctx.textBaseline = 'middle';
      const al = cs.textAlign === 'center' ? 'center' : cs.textAlign === 'right' || cs.textAlign === 'end' ? 'right' : 'left';
      ctx.textAlign = al;
      const pl = parseFloat(cs.paddingLeft) || 0, pr = parseFloat(cs.paddingRight) || 0;
      ctx.fillText(t, al === 'center' ? x + r.width / 2 : al === 'right' ? x + r.width - pr : x + pl, y + r.height / 2);
    }
    const stem = String(name || this.opts.exportName || (this.overlay.textContent || 'view')).replace(/[–—]/g, '-').replace(/[·|:]/g, ' ')
      .replace(/[^\w\-. ]+/g, '').trim().replace(/\s+/g, '_').slice(0, 60) || 'view';
    c.toBlob((blob) => {
      if (!blob) return;
      const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = `${stem}.png`;
      document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 4000);
    }, 'image/png');
  }

  destroy() { this.ro.disconnect(); this.box.innerHTML = ''; this.box.classList.remove('view3d'); }

  setScene(s) { this.scene = { faces: [], lines: [], points: [], handles: [], labels: [], ...s }; return this; }

  /** World point on the plane (P0, n) under the screen position (mx, my); orthographic camera only. */
  planeHit(mx, my, P0, n) {
    const c = this._cam; if (!c) return null;
    const x = (mx - this._w / 2) / c.scale, y = (this._h / 2 - my) / c.scale;
    const O = [0, 1, 2].map((k) => this.target[k] + c.r[k] * x + c.u[k] * y);
    const f = [-c.d[0], -c.d[1], -c.d[2]];
    const den = dot(f, n);
    if (Math.abs(den) < 1e-6) return null;
    const t = dot(sub(P0, O), n) / den;
    return [0, 1, 2].map((k) => O[k] + t * f[k]);
  }

  /** World distance along the unit vector `a` for a screen drag (dx, dy) in px; 0 when `a` points at the camera. */
  axisDelta(dx, dy, a) {
    const c = this._cam; if (!c) return 0;
    const sx = dot(a, c.r) * c.scale, sy = -dot(a, c.u) * c.scale;
    const n2 = sx * sx + sy * sy;
    if (n2 < 36) return 0;
    return (dx * sx + dy * sy) / n2;
  }

  /** Camera forward vector (from the eye into the scene). */
  forward() { const d = this._cam ? this._cam.d : [0, 0, 1]; return [-d[0], -d[1], -d[2]]; }

  /** Frame the given points (default: everything in the scene) in the current view direction: the camera is
   *  centred on their projected extent and zoomed so that extent fills the canvas, minus `insets` (px, for the
   *  toolbars / legends laid over the canvas). The points are remembered, so a change of view direction refits. */
  fit(pts) {
    const all = pts || this._fitPts || [...this.scene.faces.flatMap((f) => f.pts), ...this.scene.lines.flatMap((l) => [l.a, l.b]),
      ...this.scene.points.map((p) => p.p), ...(this.scene.labels || []).map((l) => l.p).filter(Boolean)];
    if (!all.length) return this;
    this._fitPts = all;
    const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
    for (const p of all) for (let k = 0; k < 3; k++) { if (p[k] < lo[k]) lo[k] = p[k]; if (p[k] > hi[k]) hi[k] = p[k]; }
    const C = [0, 1, 2].map((k) => 0.5 * (lo[k] + hi[k]));
    this.target = C;
    this.radius = Math.max(1e-9, 0.5 * Math.hypot(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]));
    this.zoom = 1;
    const w = this.box.clientWidth, h = this.box.clientHeight;
    if (w < 40 || h < 40) return this;                  // not laid out yet: the bounding-sphere fit is the fallback
    const y = this.yaw * D2R, q = this.pitch * D2R;
    const d = [Math.cos(q) * Math.cos(y), Math.cos(q) * Math.sin(y), Math.sin(q)];
    let r = cross([-d[0], -d[1], -d[2]], [0, 0, 1]);
    if (Math.hypot(...r) < 1e-6) r = [1, 0, 0];
    r = norm(r);
    const u = cross(r, [-d[0], -d[1], -d[2]]);
    let r0 = Infinity, r1 = -Infinity, u0 = Infinity, u1 = -Infinity;
    for (const p of all) {
      const a = dot(p, r), b = dot(p, u);
      if (a < r0) r0 = a; if (a > r1) r1 = a; if (b < u0) u0 = b; if (b > u1) u1 = b;
    }
    // default insets (B45): room for the caption line at the top, and for the axis triad and a colour scale at the bottom
    const cb = this.box.querySelector('.cbar');
    // U25: a label drawn below its point ("root y = 0 m", dy > 0) needs that room above the colour scale too
    const ldy = Math.max(0, ...(this.scene.labels || []).map((l) => (Number(l.dy) > 0 ? Number(l.dy) + 4 : 0)));
    const bot = Math.max(16, this.opts.triad ? 46 : 16, cb ? Math.max(cb.offsetHeight, 44) + 20 + ldy : 0);
    // and one drawn above its point ("tip y = ...", dy < 0) room under the caption / PNG button
    const udy = Math.max(0, ...(this.scene.labels || []).map((l) => (Number(l.dy) < 0 ? 12 - Number(l.dy) : 0)));
    const ins = typeof this.opts.insets === 'function' ? { t: 16, r: 16, b: 16, l: 16, ...this.opts.insets() } : { t: 34 + udy, r: 16, b: bot, l: 16 };
    const aw = Math.max(40, w - ins.l - ins.r), ah = Math.max(40, h - ins.t - ins.b);
    const er = Math.max(r1 - r0, 1e-9), eu = Math.max(u1 - u0, 1e-9);
    const scale = Math.min(aw / er, ah / eu);
    // screen centre of the free area, relative to the canvas centre (y down): shift the target the other way
    const sx = (ins.l - ins.r) / 2, sy = (ins.t - ins.b) / 2;
    const mr = 0.5 * (r0 + r1) - sx / scale, mu = 0.5 * (u0 + u1) + sy / scale;
    this.target = [0, 1, 2].map((k) => C[k] + r[k] * (mr - dot(C, r)) + u[k] * (mu - dot(C, u)));
    this.radius = Math.min(w, h) * 0.46 / scale;
    return this;
  }

  /** Fit what is drawn now (or `pts`): the mirrored half, labels, a changed scene; forgets the points of an earlier fit. */
  refit(pts) { this._fitPts = null; return this.fit(pts); }

  setView(name) {
    [this.yaw, this.pitch] = VIEWS[name] || VIEWS.iso; this.zoom = 1;
    if (this._fitPts) this.fit();
    this.render();
  }

  _camera(w, h) {
    const y = this.yaw * D2R, p = this.pitch * D2R;
    const d = [Math.cos(p) * Math.cos(y), Math.cos(p) * Math.sin(y), Math.sin(p)];
    const f = [-d[0], -d[1], -d[2]];
    let r = cross(f, [0, 0, 1]);
    if (Math.hypot(...r) < 1e-6) r = [1, 0, 0];
    r = norm(r);
    const u = cross(r, f);
    const scale = Math.min(w, h) * 0.46 / this.radius * this.zoom;
    const dist = this.radius * 4;
    const persp = this.opts.perspective;
    const cx = w / 2, cy = h / 2, t = this.target;
    return {
      d, r, u, scale,
      proj: (P) => {
        const v = sub(P, t);
        const xr = dot(v, r), yu = dot(v, u), zd = dot(v, d);
        const k = persp ? dist / Math.max(dist - zd, dist * 0.05) : 1;
        return [cx + xr * scale * k, cy - yu * scale * k, -zd];
      },
    };
  }

  render() {
    const { w, h, ctx } = fitCanvas(this.canvas);
    this._w = w; this._h = h;
    ctx.clearRect(0, 0, w, h);
    if (this.opts.background) { ctx.fillStyle = this.opts.background; ctx.fillRect(0, 0, w, h); }
    const cam = this._camera(w, h);
    this._cam = cam;
    const items = [];
    const light = norm([0.3, -0.4, 0.85]);
    for (const f of this.scene.faces) {
      const sp = f.pts.map(cam.proj);
      let z = 0; for (const q of sp) z += q[2];
      let fill = f.fill;
      if (f.shade && f.pts.length >= 3) {
        const n = norm(cross(sub(f.pts[2], f.pts[0]), sub(f.pts[f.pts.length - 1], f.pts[1])));
        fill = shadeColor(f.fill, 0.72 + 0.28 * Math.abs(dot(n, light)));
      }
      items.push({ t: 0, z: z / sp.length, sp, f, fill });
    }
    for (const l of this.scene.lines) {
      const a = cam.proj(l.a), b = cam.proj(l.b);
      // a floor grid line (under) is drawn first: a long line sorted by its midpoint crossed a wing lying in z = 0
      items.push({ t: 1, z: l.under ? 1e30 : 0.5 * (a[2] + b[2]) - (l.bias || 0) * this.radius, a, b, l });
    }
    for (const p of this.scene.points) {
      const q = cam.proj(p.p);
      items.push({ t: 2, z: q[2] - this.radius * 0.01, q, p });
    }
    items.sort((A, B) => B.z - A.z);
    this._faceItems = items.filter((i) => i.t === 0);
    ctx.lineJoin = 'round';
    for (const it of items) {
      if (it.t === 0) {
        ctx.beginPath();
        it.sp.forEach((q, i) => (i ? ctx.lineTo(q[0], q[1]) : ctx.moveTo(q[0], q[1])));
        ctx.closePath();
        if (it.fill) { ctx.globalAlpha = it.f.alpha ?? 1; ctx.fillStyle = it.fill; ctx.fill(); ctx.globalAlpha = 1; }
        if (it.f.stroke) { ctx.globalAlpha = it.f.strokeAlpha ?? 1; ctx.strokeStyle = it.f.stroke; ctx.lineWidth = it.f.lineWidth || 0.6; ctx.stroke(); ctx.globalAlpha = 1; }
        if (it === this._hoverItem) { ctx.strokeStyle = '#17211e'; ctx.lineWidth = 2; ctx.stroke(); }
      } else if (it.t === 1) {
        ctx.beginPath(); ctx.moveTo(it.a[0], it.a[1]); ctx.lineTo(it.b[0], it.b[1]);
        ctx.strokeStyle = it.l.color || '#17211e'; ctx.lineWidth = it.l.width || 1;
        ctx.setLineDash(it.l.dash || []); ctx.stroke(); ctx.setLineDash([]);
      } else {
        ctx.beginPath(); ctx.arc(it.q[0], it.q[1], it.p.r || 2.5, 0, 2 * Math.PI);
        ctx.fillStyle = it.p.color || '#17211e'; ctx.fill();
      }
    }
    this._drawOverlay(ctx, cam);
    if (this.opts.triad) this._triad(ctx, cam, h);
  }

  _handleScreen(hd, cam) {
    if (hd.dir && hd.from) {                       // arrow of constant screen length along a world direction
      const o = cam.proj(hd.from);
      let sx = dot(hd.dir, cam.r), sy = -dot(hd.dir, cam.u);
      const m = Math.hypot(sx, sy);
      if (m < 1e-3) { sx = 1; sy = 0; } else { sx /= m; sy /= m; }
      const len = (hd.px || 56) * Math.max(0.3, Math.min(1, m));
      return { q: [o[0] + sx * len, o[1] + sy * len, o[2]], o };
    }
    const q = cam.proj(hd.p);
    const o = hd.from ? cam.proj(hd.from) : null;
    return { q, o };
  }

  _drawOverlay(ctx, cam) {
    ctx.font = '600 11px Inter, system-ui, sans-serif';
    for (const l of this.scene.labels || []) {
      const q = cam.proj(l.p);
      const tw = ctx.measureText(l.text).width;
      let x = q[0] + (l.dx ?? 6);
      const y = q[1] + (l.dy ?? -6), W = this.box.clientWidth;
      if (q[0] >= 0 && q[0] <= W) x = Math.max(4, Math.min(x, W - tw - 4));      // a point in view keeps its whole label in view
      ctx.fillStyle = 'rgba(251,250,246,.82)'; ctx.fillRect(x - 3, y - 11, tw + 6, 15);
      ctx.fillStyle = l.color || '#17211e'; ctx.fillText(l.text, x, y);
    }
    this._handleItems = [];
    for (const hd of this.scene.handles || []) {
      const { q, o } = this._handleScreen(hd, cam);
      const hot = this._hoverHandle === hd || (this._hd && this._hd.h === hd);
      const col = hd.color || '#126b57';
      const r = (hd.r || 6) + (hot ? 2 : 0);
      if (hd.shape === 'arrow' && o) {
        ctx.strokeStyle = col; ctx.fillStyle = col; ctx.lineWidth = hot ? 3.5 : 2.5;
        ctx.beginPath(); ctx.moveTo(o[0], o[1]); ctx.lineTo(q[0], q[1]); ctx.stroke();
        const ang = Math.atan2(q[1] - o[1], q[0] - o[0]), L = 10;
        ctx.beginPath(); ctx.moveTo(q[0] + Math.cos(ang) * 4, q[1] + Math.sin(ang) * 4);
        ctx.lineTo(q[0] - L * Math.cos(ang - 0.45), q[1] - L * Math.sin(ang - 0.45));
        ctx.lineTo(q[0] - L * Math.cos(ang + 0.45), q[1] - L * Math.sin(ang + 0.45));
        ctx.closePath(); ctx.fill();
        if (hd.text) { ctx.font = '700 11px Inter, system-ui, sans-serif'; ctx.fillText(hd.text, q[0] + Math.cos(ang) * 12 - 3, q[1] + Math.sin(ang) * 12 + 4); }
      } else {
        ctx.beginPath();
        if (hd.shape === 'square') ctx.rect(q[0] - r, q[1] - r, 2 * r, 2 * r);
        else if (hd.shape === 'diamond') { ctx.moveTo(q[0], q[1] - r - 1); ctx.lineTo(q[0] + r + 1, q[1]); ctx.lineTo(q[0], q[1] + r + 1); ctx.lineTo(q[0] - r - 1, q[1]); ctx.closePath(); }
        else ctx.arc(q[0], q[1], r, 0, 2 * Math.PI);
        ctx.fillStyle = hd.fill || '#fff'; ctx.fill();
        ctx.strokeStyle = col; ctx.lineWidth = hot ? 3 : 2; ctx.stroke();
      }
      this._handleItems.push({ hd, q, o });
    }
  }

  _pickHandle(mx, my) {
    const items = this._handleItems || [];
    for (let i = items.length - 1; i >= 0; i--) {
      const { hd, q, o } = items[i];
      if (hd.shape === 'arrow' && o) {
        const vx = q[0] - o[0], vy = q[1] - o[1], L2 = vx * vx + vy * vy || 1;
        const t = Math.max(0, Math.min(1, ((mx - o[0]) * vx + (my - o[1]) * vy) / L2));
        if (Math.hypot(mx - (o[0] + t * vx), my - (o[1] + t * vy)) <= 7) return hd;
      } else if (Math.hypot(mx - q[0], my - q[1]) <= (hd.r || 6) + 4) return hd;
    }
    return null;
  }

  _triad(ctx, cam, h) {
    const o = [44, h - 44], L = 26;
    const axes = [[[1, 0, 0], 'x', '#b84d48'], [[0, 1, 0], 'y', '#126b57'], [[0, 0, 1], 'z', '#3f6f91']];
    ctx.font = '600 11px Inter, system-ui, sans-serif';
    for (const [a, n, c] of axes) {
      const ex = o[0] + dot(a, cam.r) * L, ey = o[1] - dot(a, cam.u) * L;
      ctx.beginPath(); ctx.moveTo(o[0], o[1]); ctx.lineTo(ex, ey);
      ctx.strokeStyle = c; ctx.lineWidth = 2; ctx.stroke();
      ctx.fillStyle = c; ctx.fillText(n, ex + (ex - o[0]) * 0.25 - 3, ey + (ey - o[1]) * 0.25 + 4);
    }
  }

  _pick(mx, my) {
    const items = this._faceItems || [];
    for (let i = items.length - 1; i >= 0; i--) {
      const sp = items[i].sp;
      let inside = false;
      for (let a = 0, b = sp.length - 1; a < sp.length; b = a++) {
        const [xa, ya] = sp[a], [xb, yb] = sp[b];
        if ((ya > my) !== (yb > my) && mx < (xb - xa) * (my - ya) / (yb - ya) + xa) inside = !inside;
      }
      if (inside) return items[i];
    }
    return null;
  }

  _bind() {
    const c = this.canvas;
    let drag = null;
    c.addEventListener('contextmenu', (e) => e.preventDefault());
    const local = (e) => { const b = c.getBoundingClientRect(); return [e.clientX - b.left, e.clientY - b.top]; };
    c.addEventListener('pointerdown', (e) => {
      c.setPointerCapture(e.pointerId);
      const [mx, my] = local(e);
      const hd = e.button === 0 && !e.shiftKey ? this._pickHandle(mx, my) : null;
      if (hd) {
        this._hd = { h: hd, x0: mx, y0: my, moved: false };
        c.style.cursor = 'grabbing';
        this.opts.onHandleDown?.(hd, this);
        this.render();
        return;
      }
      drag = { x: e.clientX, y: e.clientY, x0: e.clientX, y0: e.clientY, moved: false, button: e.button, pan: e.button === 2 || e.button === 1 || e.shiftKey };
      c.style.cursor = 'grabbing';
    });
    c.addEventListener('pointerup', (e) => {
      if (this._hd) {
        const { h, moved } = this._hd;
        this._hd = null; c.style.cursor = '';
        this.opts.onHandleUp?.(h, moved, this);
        this.render();
        return;
      }
      if (drag && !drag.moved && drag.button === 0 && this.opts.onPick) {
        const [mx, my] = local(e);
        const it = this._pick(mx, my);
        this.opts.onPick(it ? it.f.data ?? null : null, e);
      }
      drag = null; c.style.cursor = '';
    });
    c.addEventListener('pointermove', (e) => {
      if (this._hd) {
        const [mx, my] = local(e);
        const dx = mx - this._hd.x0, dy = my - this._hd.y0;
        if (Math.hypot(dx, dy) > 2) this._hd.moved = true;
        this.opts.onHandleDrag?.(this._hd.h, { mx, my, dx, dy, shift: e.shiftKey }, this);
        this.render();
        return;
      }
      if (drag) {
        const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
        drag.x = e.clientX; drag.y = e.clientY;
        if (Math.hypot(e.clientX - drag.x0, e.clientY - drag.y0) > 3) drag.moved = true;
        if (drag.pan && this._cam) {
          const s = this._cam.scale;
          this.target = [0, 1, 2].map((k) => this.target[k] - (dx * this._cam.r[k] - dy * this._cam.u[k]) / s);
        } else {
          this.yaw -= dx * 0.45;
          this.pitch = Math.max(-89.9, Math.min(89.9, this.pitch + dy * 0.45));
        }
        this.render();
        return;
      }
      if (this.scene.handles && this.scene.handles.length) {
        const [mx, my] = local(e);
        const hd = this._pickHandle(mx, my);
        if (hd !== this._hoverHandle) {
          this._hoverHandle = hd;
          c.style.cursor = hd ? (hd.shape === 'arrow' ? 'ew-resize' : 'pointer') : '';
          this.readout.textContent = hd && hd.label ? hd.label : '';
          this.render();
        }
        if (hd) return;
      }
      if (this.opts.onHover) {
        const b = c.getBoundingClientRect();
        const it = this._pick(e.clientX - b.left, e.clientY - b.top);
        if (it !== this._hoverItem) {
          this._hoverItem = it;
          this.readout.textContent = it ? (this.opts.onHover(it.f) || '') : '';
          this.render();
        }
      }
    });
    c.addEventListener('pointerleave', () => {
      if (this._hoverHandle) { this._hoverHandle = null; this.readout.textContent = ''; this.render(); }
      if (this._hoverItem) { this._hoverItem = null; this.readout.textContent = ''; this.render(); }
    });
    // opts.wheelGate (result views in a scrolling page, B56): the wheel scrolls the page until the view is clicked
    // (or with Ctrl held); leaving the view gives the wheel back to the page
    let active = false;
    c.addEventListener('pointerdown', () => { active = true; }, true);
    c.addEventListener('pointerleave', () => { active = false; });
    c.addEventListener('wheel', (e) => {
      if (this.opts.wheelGate && !active && !e.ctrlKey && !e.metaKey) {
        this.readout.textContent = 'Click the view (or hold Ctrl) to zoom with the wheel';
        clearTimeout(this._wt); this._wt = setTimeout(() => { if (this.readout.textContent.startsWith('Click the view')) this.readout.textContent = ''; }, 1500);
        return;
      }
      e.preventDefault();
      this.zoom *= Math.exp(-e.deltaY * 0.0015);
      this.zoom = Math.max(0.05, Math.min(80, this.zoom));
      this.render();
    }, { passive: false });
    c.addEventListener('dblclick', () => { this.fit(); this.render(); });
  }
}

function shadeColor(col, k) {
  let r, g, b;
  if (col.startsWith('#')) {
    const n = parseInt(col.slice(1), 16);
    r = (n >> 16) & 255; g = (n >> 8) & 255; b = n & 255;
  } else {
    const m = col.match(/\d+/g); if (!m) return col;
    [r, g, b] = m.map(Number);
  }
  return `rgb(${Math.round(r * k)},${Math.round(g * k)},${Math.round(b * k)})`;
}
