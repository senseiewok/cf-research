// Same-origin lazy loader and curated metadata card controller for the CFTR 3D viewer.
// Keeps all network requests cleanly separated from cftr-viewer.js (which performs zero fetch calls).
import { ready } from './cftr-viewer.js';

export const PDB_ID_RE = /^[0-9][A-Z0-9]{3}$/;
export const DOI_RE = /^10\.\d{4,9}\/[-._;()/:A-Za-z0-9]+$/;
// Palette v3 domain sRGB unit tuples matched to palette_v3.py linear-to-sRGB outputs; exposed only as an opt-in user toggle.
export const V3_PART_COLOURS = [
  [0.5271, 0.5926, 0.8808],
  [0.2717, 0.6944, 0.6012],
  [0.964, 0.8962, 0.6343],
  [0.9309, 0.722, 0.8095],
];
export const V3_GREY = [0.55, 0.6, 0.66];

export function sanitizeBase(raw) {
  if (typeof raw !== 'string') return null;
  const s = raw.trim();
  if (!s || s.startsWith('/') || s.includes('..') || s.includes('//') || s.includes(':') || s.includes('\\') || s.includes('?') || s.includes('#')) return null;
  if (!/^[a-zA-Z0-9._/-]+\/?$/.test(s)) return null;
  const normalized = s.endsWith('/') ? s : s + '/';
  if (typeof location !== 'undefined') {
    try {
      const resolved = new URL(normalized, location.href);
      if (resolved.origin !== location.origin) return null;
    } catch (e) {
      return null;
    }
  }
  return normalized;
}

export function safeDoiUrl(doi) {
  if (typeof doi !== 'string') return null;
  const clean = doi.trim();
  if (!DOI_RE.test(clean)) return null;
  return 'https://doi.org/' + clean;
}

export function selectCuratedIds(meta) {
  if (!meta || !Array.isArray(meta.curated_9) || !Array.isArray(meta.entries)) return { ids: [], metaById: new Map() };
  const byId = new Map();
  for (const e of meta.entries) {
    if (e && typeof e.pdb_id === 'string' && PDB_ID_RE.test(e.pdb_id) && e.render_status === 'curated_3d' && e.in_curated_9 === true) {
      byId.set(e.pdb_id, e);
    }
  }
  const ids = [];
  for (const id of meta.curated_9) {
    if (typeof id === 'string' && PDB_ID_RE.test(id) && byId.has(id) && !ids.includes(id)) ids.push(id);
  }
  return { ids, metaById: byId };
}

function makeEl(tag, cls, text) {
  const el = document.createElement(tag);
  if (cls) el.className = cls;
  if (text !== undefined) el.textContent = text;
  return el;
}

async function init() {
  if (typeof document === 'undefined') return;
  const root = document.getElementById('cftr-viewer');
  const rawBase = root?.dataset.cftrBase;
  if (!rawBase) return;
  const base = sanitizeBase(rawBase);
  const card = document.getElementById('cftr-card');
  if (!base) {
    if (card) { card.hidden = false; card.replaceChildren(makeEl('p', 'cftr-card-title', 'Invalid local CFTR metadata path.')); }
    return;
  }
  const api = await ready;
  if (!api) return;

  let meta;
  try {
    const res = await fetch(base + 'cftr-meta.json', { credentials: 'same-origin' });
    if (!res.ok) throw new Error('HTTP ' + res.status);
    meta = await res.json();
  } catch (e) {
    if (card) { card.hidden = false; card.replaceChildren(makeEl('p', 'cftr-card-title', 'Curated CFTR metadata could not be loaded right now.')); }
    return;
  }

  const { ids, metaById } = selectCuratedIds(meta);
  if (!ids.length) return;
  const curatedSet = new Set(ids);
  const structCache = new Map();
  const inflight = new Map();

  const initial6MSM = api.structureData?.(ids[0]);
  if (initial6MSM && initial6MSM.id === ids[0]) structCache.set(ids[0], initial6MSM);

  async function loadById(id) {
    if (!PDB_ID_RE.test(id) || !curatedSet.has(id)) throw new Error('Unsupported CFTR entry ' + id);
    if (structCache.has(id)) return structCache.get(id);
    if (!inflight.has(id)) {
      inflight.set(id, fetch(base + id + '.json', { credentials: 'same-origin' })
        .then((res) => {
          if (!res.ok) throw new Error('HTTP ' + res.status);
          return res.json();
        })
        .then((st) => {
          if (!st || st.id !== id || !Array.isArray(st.segments)) throw new Error('Malformed CFTR JSON ' + id);
          structCache.set(id, st);
          return st;
        })
        .finally(() => inflight.delete(id)));
    }
    return inflight.get(id);
  }

  let v3On = false;
  const v3ColourFn = (n) => {
    const idx = api.parts.findIndex(p => n >= p.start && n <= p.end);
    return idx >= 0 ? V3_PART_COLOURS[idx % V3_PART_COLOURS.length] : V3_GREY;
  };

  let paletteBtn = null;
  let paletteNote = null;
  const topologyBox = document.getElementById('cftr-layer-topology');
  if (topologyBox) {
    topologyBox.addEventListener('change', () => {
      if (topologyBox.checked && v3On) {
        v3On = false;
        if (paletteBtn) paletteBtn.setAttribute('aria-pressed', 'false');
        if (paletteNote) paletteNote.textContent = '';
      }
    });
  }

  function syncPaletteUi() {
    if (paletteBtn) paletteBtn.setAttribute('aria-pressed', v3On ? 'true' : 'false');
    if (paletteNote) paletteNote.textContent = v3On ? 'Film palette (v3) is active. Toggle off to restore the default high-contrast part palette.' : '';
  }

  function renderCard(id) {
    if (!card) return;
    const entry = metaById.get(id);
    if (!entry) {
      card.hidden = true;
      return;
    }
    const kids = [];
    kids.push(makeEl('p', 'cftr-card-title', entry.pdb_id + ' · ' + entry.status_label + ' (' + entry.resolution_A + ' Å · released ' + entry.released + ')'));
    const list = makeEl('ul', 'cftr-card-list');
    const addRow = (label, value, extraNode) => {
      const li = makeEl('li');
      li.append(makeEl('strong', null, label + ': '), value);
      if (extraNode) li.append(' ', extraNode);
      list.append(li);
    };
    addRow('Residue 508', entry.residue_508);
    addRow('UniProt differences', entry.differences_uniprot);
    addRow('Bound molecules', entry.ligands);
    const doiUrl = safeDoiUrl(entry.doi);
    const doiLink = doiUrl ? makeEl('a', null, 'doi:' + entry.doi) : null;
    if (doiLink) {
      doiLink.setAttribute('href', doiUrl);
      doiLink.setAttribute('target', '_blank');
      doiLink.setAttribute('rel', 'noopener noreferrer');
    }
    addRow('Source', entry.citation, doiLink);
    addRow('Licence', entry.licence);
    kids.push(list);

    if (Array.isArray(entry.caveats) && entry.caveats.length) {
      const cavList = makeEl('ul', 'cftr-card-caveats');
      for (const c of entry.caveats) cavList.append(makeEl('li', null, c));
      kids.push(cavList);
    }
    kids.push(makeEl('p', 'meta', 'Curated 9 sharp-tube entries are selectable here; lower-resolution outline entries such as 8EJ1 (6.9 Å) are omitted from the 3D picker.'));

    const actions = makeEl('div', 'cftr-card-actions');
    paletteBtn = makeEl('button', 'cftr-btn', 'Film palette (v3)');
    paletteBtn.type = 'button';
    paletteBtn.id = 'cftr-palette-toggle';
    paletteBtn.setAttribute('aria-pressed', v3On ? 'true' : 'false');
    paletteBtn.addEventListener('click', () => {
      v3On = !v3On;
      if (v3On && topologyBox && topologyBox.checked) {
        topologyBox.checked = false;
        const tleg = document.getElementById('cftr-topology-legend');
        if (tleg) tleg.hidden = true;
        api.setLayer('topology', false);
      }
      api.setColour(v3On ? v3ColourFn : null);
      syncPaletteUi();
    });
    paletteNote = makeEl('span', 'meta');
    actions.append(paletteBtn, paletteNote);
    kids.push(actions);

    card.replaceChildren(...kids);
    syncPaletteUi();
    card.hidden = false;
  }

  let lastRendered = null;
  api.onChange((st) => {
    if (st && st.structure && st.structure !== lastRendered) {
      lastRendered = st.structure;
      renderCard(st.structure);
    }
  });

  await api.setCatalog({ ids, metaById, loadById });
  const nowId = api.state().structure;
  lastRendered = nowId;
  renderCard(nowId);
}

init();
