// Panel arrangements belong to the workflow step, including the two steps sharing the editor.
import { $, $$, el } from './util.js';

const LABELS = {
  structure: { right: 'Inspector' },
  aero: { left: 'Outline', right: 'Inspector' },
  dlm: { left: 'Settings', right: 'Checks' },
  spline: { left: 'Settings', right: 'Checks' },
  results: { left: 'Runs', right: 'Options', bottom: 'Log' },
};
const STORE = 'flaap.workspaceLayouts.v1';
const clamp = (v, min, max) => Math.round(Math.max(min, Math.min(v, max)));

function readSettings(key) {
  try {
    const v = JSON.parse(localStorage.getItem(key));
    return v && typeof v === 'object' && !Array.isArray(v) ? v : null;
  } catch { return null; }
}

function loadLayouts() {
  const saved = readSettings(STORE);
  if (saved) return saved;
  // Carry forward settings from Studio versions with a single shared layout.
  const shown = readSettings('flaap.panels') || {};
  const sizes = readSettings('flaap.sizes') || {};
  const layouts = {};
  for (const name of Object.keys(LABELS)) {
    layouts[name] = {};
    for (const side of ['left', 'right']) {
      if (typeof shown[side] === 'boolean') layouts[name][side] = shown[side];
      if (sizes[side] > 0) layouts[name][side + 'Size'] = sizes[side];
    }
  }
  return layouts;
}

export function setupPanels() {
  const layouts = loadLayouts();
  const switches = $('#panelSwitches');
  const toggles = $$('[data-panel-toggle]', switches);
  let name, ws, prefs, compact, drawer, backdrop, limits, sizes;
  const save = () => {
    try { localStorage.setItem(STORE, JSON.stringify(layouts)); } catch { /* Storage can be disabled. */ }
  };

  function render() {
    if (!prefs || !ws.clientWidth) return;
    const labels = LABELS[name];
    const width = ws.clientWidth;
    const height = ws.clientHeight;
    const wasCompact = compact;
    compact = width < 860;
    if (compact !== wasCompact) drawer = null;
    ws.classList.toggle('compact', compact);
    const shown = {};
    for (const b of toggles) {
      const k = b.dataset.panelToggle;
      shown[k] = !!labels[k] && (compact && k !== 'bottom' ? drawer === k : prefs[k] ?? k !== 'bottom');
      b.hidden = !labels[k];
      ws.classList.toggle('no-' + k, !shown[k]);
      if (!labels[k]) continue;
      const panel = $('.' + k + '.panel', ws);
      if (!panel.id) panel.id = ws.id + '-' + k;
      b.setAttribute('aria-controls', panel.id);
      b.setAttribute('aria-expanded', String(shown[k]));
      b.title = (shown[k] ? 'Hide ' : 'Show ') + labels[k];
      b.classList.toggle('on', shown[k]);
      if (k !== 'bottom') b.lastElementChild.textContent = labels[k];
    }
    backdrop.hidden = !compact || !drawer;

    // Keep a working area for drawing even when switching from a much larger screen.
    const budget = width - Math.min(480, Math.round(width * .43)) - 2;
    const mins = { left: 170, right: 250, bottom: 76 };
    limits = {
      left: [mins.left, Math.min(520, budget - (shown.right ? mins.right : 0))],
      right: [mins.right, Math.min(700, budget - (shown.left ? mins.left : 0))],
      bottom: [mins.bottom, Math.max(mins.bottom, Math.min(480, height - 190))],
    };
    const defaults = {
      left: ws.classList.contains('verify') ? 280 : name === 'results' && width >= 1600 ? 270 : 212,   // B91: the run list wider on a wide screen
      right: name === 'results' ? 300 : 360,
      bottom: Math.round(height * .22),
    };
    sizes = {};
    for (const k of Object.keys(defaults)) {
      const value = Number(prefs[k + 'Size']);
      sizes[k] = clamp(value > 0 ? value : defaults[k], ...limits[k]);
    }
    if (!compact && shown.left && shown.right && sizes.left + sizes.right > budget) {
      const other = prefs.lastSide === 'left' ? 'right' : 'left';
      sizes[other] = budget - sizes[other === 'left' ? 'right' : 'left'];
    }
    for (const h of $$('[data-resize]', ws)) {
      const k = h.dataset.resize;
      ws.style.setProperty('--' + k + '-w', sizes[k] + 'px');
      h.setAttribute('aria-valuemin', limits[k][0]);
      h.setAttribute('aria-valuemax', Math.max(limits[k][0], limits[k][1]));
      h.setAttribute('aria-valuenow', sizes[k]);
      h.setAttribute('aria-valuetext', sizes[k] + ' pixels');
      h.setAttribute('aria-label', 'Resize ' + labels[k]);
      h.setAttribute('aria-controls', $('.' + k + '.panel', ws).id);
    }
  }

  for (const b of toggles) b.addEventListener('click', () => {
    const k = b.dataset.panelToggle;
    if (compact && k !== 'bottom') drawer = drawer === k ? null : k;
    else if (prefs) {
      prefs[k] = b.getAttribute('aria-expanded') !== 'true';
      save();
    }
    render();
  });
  $('#layoutReset').addEventListener('click', () => {
    prefs = layouts[name] = {};
    drawer = null;
    save();
    render();
  });

  function resize(k, value) {
    prefs[k + 'Size'] = clamp(value, ...limits[k]);
    if (k !== 'bottom') prefs.lastSide = k;
    render();
  }
  for (const h of $$('[data-resize]')) {
    const k = h.dataset.resize;
    const vertical = k !== 'bottom';
    h.tabIndex = 0;
    h.setAttribute('role', 'separator');
    h.setAttribute('aria-orientation', vertical ? 'vertical' : 'horizontal');
    h.title += ' · drag or use arrow keys · double-click to reset';
    h.addEventListener('keydown', e => {
      const arrows = vertical ? ['ArrowLeft', 'ArrowRight'] : ['ArrowUp', 'ArrowDown'];
      if (![...arrows, 'Home', 'End'].includes(e.key)) return;
      e.preventDefault();
      const delta = (e.key === arrows[1] ? 16 : -16) * (k === 'left' ? 1 : -1);
      const target = e.key === 'Home' ? limits[k][0] : e.key === 'End' ? limits[k][1] : sizes[k] + delta;
      resize(k, target);
      save();
    });
    h.addEventListener('pointerdown', e => {
      if (e.button !== 0) return;
      e.preventDefault();
      h.setPointerCapture(e.pointerId);
      h.classList.add('drag');
      document.body.classList.add('resizing');
      const start = vertical ? e.clientX : e.clientY;
      const initialSize = sizes[k];
      const move = ev => {
        const delta = (vertical ? ev.clientX : ev.clientY) - start;
        resize(k, initialSize + (k === 'left' ? delta : -delta));
      };
      const stop = () => {
        h.classList.remove('drag');
        document.body.classList.remove('resizing');
        h.removeEventListener('pointermove', move);
        save();
      };
      h.addEventListener('pointermove', move);
      h.addEventListener('lostpointercapture', stop, { once: true });
    });
    h.addEventListener('dblclick', () => { delete prefs[k + 'Size']; save(); render(); });
  }

  const closeDrawer = () => {
    if (!drawer) return;
    const b = toggles.find(button => button.dataset.panelToggle === drawer);
    drawer = null;
    render();
    b.focus();
  };
  window.addEventListener('keydown', e => {
    if (drawer && e.key === 'Escape' && !e.defaultPrevented && !$('dialog[open]')) closeDrawer();
  });
  window.addEventListener('resize', render);
  return (step, workspace) => {
    const tabs = $('#mainTabs');
    const button = $('[data-tab="' + step + '"]', tabs).getBoundingClientRect();
    const strip = tabs.getBoundingClientRect();
    if (button.left < strip.left) tabs.scrollLeft += button.left - strip.left;
    else if (button.right > strip.right) tabs.scrollLeft += button.right - strip.right;
    name = step;
    ws = workspace;
    drawer = null;
    prefs = null;
    // steps without side panels (Job, Conditions, Run) keep the bar for the "Config keys" switch only
    const noPanels = !LABELS[name];
    for (const b of toggles) if (noPanels) b.hidden = true;
    $('#layoutReset').hidden = noPanels;
    if (noPanels) return;
    prefs = layouts[name] ||= {};
    backdrop = $('.panel-backdrop', ws);
    if (!backdrop) {
      backdrop = el('button.panel-backdrop', { type: 'button', tabIndex: -1, 'aria-label': 'Close panel', onclick: closeDrawer });
      ws.append(backdrop);
    }
    render();
  };
}
