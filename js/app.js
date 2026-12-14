/* User interface and pipeline state. */
(function () {
  'use strict';
  const $ = id => document.getElementById(id);
  const el = (tag, props, ...kids) => {
    const n = document.createElement(tag);
    Object.assign(n, props || {});
    n.append(...kids.filter(k => k !== null && k !== undefined));
    return n;
  };
  const SVGNS = 'http://www.w3.org/2000/svg';
  const icon = name => {
    const svg = document.createElementNS(SVGNS, 'svg'), use = document.createElementNS(SVGNS, 'use');
    svg.setAttribute('class', 'i');
    svg.setAttribute('aria-hidden', 'true');
    use.setAttribute('href', '#i-' + name);
    svg.append(use);
    return svg;
  };
  const store = {
    get(k) { try { return localStorage.getItem('seqtool.' + k); } catch (e) { return null; } },
    set(k, v) { try { localStorage.setItem('seqtool.' + k, v); return true; } catch (e) { return false; } }
  };
  const MAX_BYTES = 100 * 1024 * 1024;
  const narrow = () => window.matchMedia('(max-width:760px)').matches;
  const collator = new Intl.Collator(undefined, { numeric: true, sensitivity: 'base' });

  const state = {
    files: new Map(),   // name -> {name, bytes}
    inputs: [],         // [{name, use, why, error, records}]
    records: null,      // translated: [{file, id, seq, meanQ, genes}]
    extraction: null,   // {hits, status, groups, anchor, maxMm}
    aligned: null,      // [{id, seq}]
    tab: 'summary', ref: 'consensus', view: '', busy: false, run: 0, fileMsg: '',
    cols: null, weights: null, pos: null, gridFrom: 1
  };

  /* ---------- engine worker ---------- */
  let worker = null, nextId = 0;
  const pending = new Map();
  function engine(tool, input) {
    if (!worker) {
      worker = new Worker('js/worker.js');
      worker.onmessage = e => {
        const p = pending.get(e.data.id);
        if (!p) return;
        pending.delete(e.data.id);
        if (e.data.error !== undefined) p.reject(new Error(e.data.error));
        else p.resolve(e.data.output);
      };
      worker.onerror = () => stopWorker('The processing engine could not start. Reload the page while online.');
    }
    return new Promise((resolve, reject) => {
      pending.set(++nextId, { resolve, reject });
      worker.postMessage({ id: nextId, tool, input });
    });
  }
  function stopWorker(message) {
    if (worker) worker.terminate();
    worker = null;
    pending.forEach(p => p.reject(new Error(message)));
    pending.clear();
  }

  function status(text, kind) {
    $('status').textContent = text || '';
    $('status').className = kind || '';
  }

  /* ---------- files ---------- */
  async function addFiles(list) {
    const problems = [];
    let total = [...state.files.values()].reduce((n, f) => n + f.bytes.length, 0);
    const put = (name, bytes) => {
      total += bytes.length;
      if (total > MAX_BYTES) throw new Error('more than 100 MB of input');
      state.files.set(name, { name, bytes });
    };
    for (const f of list) {
      try {
        if (f.size > MAX_BYTES) throw new Error('file is larger than 100 MB');
        const bytes = new Uint8Array(await f.arrayBuffer());
        if (/\.zip$/i.test(f.name)) {
          let size = total;
          const entries = fflate.unzipSync(bytes, {
            filter: z => {
              const keep = !/(^|\/)(__MACOSX\/|\.)/.test(z.name) && !z.name.endsWith('/') && Core.INPUT_EXT.test(z.name);
              if (keep && (size += z.originalSize) > MAX_BYTES) throw new Error('ZIP contents exceed 100 MB');
              return keep;
            }
          });
          const names = Object.keys(entries);
          if (!names.length) throw new Error('no sequence files inside');
          names.forEach(n => put(n, entries[n]));
        } else put(f.relativeName || f.name, bytes);
      } catch (e) { problems.push(f.name + ': ' + (e.message || e)); }
    }
    filesChanged();
    if (problems.length) status('Could not add ' + problems.join('; '), 'err');
  }

  function filesChanged() {
    const names = [...state.files.keys()].sort(collator.compare);
    state.inputs = Core.selectInputs(names).map(i => {
      if (!i.use) return i;
      const bytes = state.files.get(i.name).bytes;
      try {
        i.records = /\.(ab1|abi)$/i.test(i.name) ? Core.parseAb1(bytes, i.name) : Core.parseText(new TextDecoder().decode(bytes), i.name);
        if (!i.records.length) throw new Error('no sequences found');
      } catch (e) { i.use = false; i.error = e.message; }
      return i;
    });
    invalidate('translate');
    status('');
  }

  /* Drop every result from `from` onwards, so nothing stale is ever shown. */
  function invalidate(from) {
    state.run++;
    if (state.busy) { stopWorker('cancelled'); state.busy = false; }
    if (from === 'translate') state.records = null;
    if (from === 'translate' || from === 'extract') state.extraction = null;
    state.aligned = state.cols = state.weights = null;
    state.ref = 'consensus';
    state.pos = null;
    state.gridFrom = 1;
    render();
  }

  /* ---------- pipeline ---------- */
  async function step(label, fn) {
    if (state.busy) return false;
    const run = ++state.run;
    state.busy = true;
    render();
    status(label, 'busy');
    await new Promise(r => setTimeout(r, 30)); // let the spinner paint
    try {
      await fn(() => { if (run !== state.run) throw new Error('cancelled'); });
      if (run !== state.run) return false;
      state.busy = false;
      render();
      return true;
    } catch (e) {
      if (run !== state.run) return false;
      state.busy = false;
      render();
      status(e.message || String(e), 'err');
      return false;
    }
  }

  const translate = () => step('Translating with Prodigal…', async check => {
    state.records = state.extraction = state.aligned = null;
    const used = state.inputs.filter(i => i.use);
    const records = [], failed = [];
    for (let k = 0; k < used.length; k++) {
      const input = used[k];
      status('Translating ' + (k + 1) + ' of ' + used.length + ': ' + input.name, 'busy');
      let genes = [], error = '';
      try {
        const fasta = input.records.map((r, i) => '>' + r.id + '\n' + r.seq + '\n').join('');
        genes = Core.parseProdigal(await engine('prodigal', fasta));
      } catch (e) { check(); error = e.message; failed.push(input.name); }
      check();
      input.records.forEach((r, i) => records.push({
        file: input.name, name: r.id, seq: r.seq, meanQ: r.meanQ, error,
        genes: genes.filter(g => g.ordinal === i + 1).map(g => ({ name: g.name, seq: g.seq }))
      }));
    }
    Core.uniqueNames(records);
    const allGenes = [];
    records.forEach(r => r.genes.forEach(g => { g.file = r.file; if (r.id !== r.name) g.name = g.name.replace(r.name, r.id); allGenes.push(g); }));
    Core.uniqueNames(allGenes);
    state.records = records;
    state.tab = 'translated';
    const noGene = records.filter(r => !r.genes.length).length;
    if (failed.length) status('Prodigal failed on ' + failed.join(', ') + '. Six-frame fallback will be used for these.', 'warn');
    else if (noGene) status(noGene + ' sequence(s) had no Prodigal gene. Six-frame fallback (flagged) is used for these.', 'warn');
    else status('Translated ' + records.length + ' sequence(s) with Prodigal.');
    openStep(3);
  });

  /* Rows of translated_sequences.fasta */
  function translatedRows() {
    const out = [];
    state.records.forEach(r => {
      if (r.genes.length) r.genes.forEach(g => out.push({ id: g.id, seq: g.seq, file: r.file, method: 'Prodigal' }));
      else {
        const best = Core.sixFrame(r.seq).sort((a, b) => b.seq.length - a.seq.length)[0];
        if (best) out.push({ id: r.id + '_sixframe' + best.frame, seq: best.seq, file: r.file, method: 'Six-frame' });
      }
    });
    return out;
  }

  function currentAnchor() {
    const v = $('anchorSelect').value;
    if (v === 'custom') return { start: Core.cleanAnchor($('customStart').value), end: Core.cleanAnchor($('customEnd').value) };
    return anchors[+v] || { start: '', end: '' };
  }

  const extract = () => step('Extracting…', async () => {
    state.extraction = state.aligned = null;
    const a = currentAnchor();
    if (!Core.validAnchor(a.start) || !Core.validAnchor(a.end)) {
      openStep(3);
      throw new Error('Enter both anchors using amino-acid letters.');
    }
    const maxMm = +$('mismatch').value;
    const res = Core.extract(state.records, a.start, a.end, maxMm);
    res.groups = Core.groupIdentical(res.hits);
    res.anchor = a;
    res.maxMm = maxMm;
    state.extraction = res;
    state.tab = 'summary';
    const missed = res.status.filter(s => !s.matched).length;
    const six = res.hits.filter(h => h.method === 'Six-frame').length;
    const msg = res.hits.length + ' sequence(s) extracted, ' + res.groups.length + ' unique.' +
      (six ? ' ' + six + ' used the six-frame fallback.' : '') +
      (missed ? ' ' + missed + ' input sequence(s) did not match (see Summary).' : '');
    status(res.hits.length ? msg : 'No sequences matched those anchors. See Summary for the reason per file.', missed || six || !res.hits.length ? 'warn' : '');
    if (res.hits.length) openStep(4);
  });

  const align = () => step('Aligning with MUSCLE…', async check => {
    state.aligned = state.cols = null;
    const unique = $('uniqueOnly').checked;
    const list = unique
      ? state.extraction.groups.map(g => ({ id: g.name + '_n' + g.members.length, seq: g.seq }))
      : state.extraction.hits;
    const out = list.length === 1 ? Core.toFasta(list) : await engine('muscle', Core.toFasta(list));
    check();
    const aligned = Core.parseAligned(out);
    if (!aligned.length) throw new Error('MUSCLE returned no alignment.');
    state.aligned = aligned;
    state.weights = aligned.map(a => unique ? +((/_n(\d+)$/.exec(a.id) || [0, 1])[1]) : 1);
    state.cols = Core.columnFrequencies(aligned, state.weights);
    state.ref = 'consensus';
    state.gridFrom = 1;
    const variable = state.cols.find(c => c.conservation < 1);
    state.pos = variable ? variable.pos : 1;
    state.tab = 'alignment';
    status('Aligned ' + aligned.length + ' sequence(s).');
  });

  async function runAll() {
    const a = currentAnchor();
    if (!Core.validAnchor(a.start) || !Core.validAnchor(a.end)) {
      openStep(3);
      status('Choose anchors in step 3 first.', 'warn');
      return;
    }
    if (!await translate()) return;
    if (!await extract()) return;
    if (state.extraction.hits.length) await align();
    if (narrow()) document.querySelector('main').scrollIntoView({ behavior: 'smooth' });
  }

  /* ---------- results ---------- */
  function summaryRows() {
    const head = ['File', 'Sequence', 'DNA length', 'Mean quality', 'Prodigal genes', 'Method used', 'Result', 'Mismatches', 'Extracted length', 'Variant'];
    const rows = [];
    state.records.forEach((r, i) => {
      const base = [r.file, r.id, r.seq.length, r.meanQ === undefined || r.meanQ === null ? '' : r.meanQ, r.genes.length];
      if (!state.extraction) {
        rows.push(base.concat(r.genes.length ? 'Prodigal' : 'Six-frame', r.error || 'translated', '', '', ''));
        return;
      }
      const hits = state.extraction.hits.filter(h => h.record === i);
      if (hits.length) hits.forEach(h => rows.push(base.concat(h.method, 'matched', h.mismatches, h.seq.length, h.group)));
      else rows.push(base.concat('', state.extraction.status[i].reason, '', '', ''));
    });
    state.inputs.filter(i => !i.use).forEach(i => rows.push([i.name, '', '', '', '', '', i.error || 'skipped: ' + i.why, '', '', '']));
    return [head].concat(rows);
  }

  function resultFiles() {
    const out = [];
    if (!state.records) return out;
    out.push(['translated_sequences.fasta', Core.toFasta(translatedRows())]);
    if (state.extraction && state.extraction.hits.length) {
      out.push(['extracted_sequences.fasta', Core.toFasta(state.extraction.hits)]);
      out.push(['unique_sequences.fasta', Core.toFasta(state.extraction.groups.map(g => ({ id: g.name + '_n' + g.members.length, seq: g.seq })))]);
    }
    if (state.aligned) {
      out.push(['aligned.fasta', Core.toFasta(state.aligned)]);
      out.push(['position_frequencies.csv', Core.frequencyCsv(state.cols)]);
    }
    out.push(['summary.csv', Core.toCsv(summaryRows())]);
    return out;
  }

  function save(name, data) {
    const url = URL.createObjectURL(new Blob([data], { type: 'application/octet-stream' }));
    const a = el('a', { href: url, download: name });
    document.body.append(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 60000);
  }
  function runName() {
    const d = new Date(), p = n => String(n).padStart(2, '0');
    return 'results_' + d.getFullYear() + '-' + p(d.getMonth() + 1) + '-' + p(d.getDate()) + '_' + p(d.getHours()) + p(d.getMinutes());
  }
  function saveZip() {
    const folder = runName(), tree = {};
    resultFiles().forEach(([n, text]) => { tree[folder + '/' + n] = fflate.strToU8(text); });
    save(folder + '.zip', fflate.zipSync(tree));
  }
  async function saveFolder() {
    try {
      const dir = await window.showDirectoryPicker({ mode: 'readwrite' });
      const sub = await dir.getDirectoryHandle(runName(), { create: true });
      for (const [n, text] of resultFiles()) {
        const w = await (await sub.getFileHandle(n, { create: true })).createWritable();
        await w.write(text);
        await w.close();
      }
      status('Saved to ' + dir.name + '/' + sub.name);
    } catch (e) {
      if (e.name !== 'AbortError') status('Could not save to that folder: ' + e.message + '. Use the download buttons instead.', 'err');
    }
  }

  /* ---------- rendering ---------- */
  function openStep(n) {
    for (let i = 1; i <= 4; i++) $('step' + i).open = i === n;
  }

  function render() {
    const used = state.inputs.filter(i => i.use);
    $('fileList').replaceChildren(...state.inputs.map(i => {
      const n = i.use ? i.records.length : 0;
      const del = el('button', { title: 'Remove', onclick: () => { state.files.delete(i.name); filesChanged(); } }, icon('close'));
      del.setAttribute('aria-label', 'Remove ' + i.name);
      return el('li', { className: i.error ? 'bad' : i.use ? '' : 'skip' },
        el('span', {}, i.name, el('small', { textContent: i.error || (i.use ? n + (n === 1 ? ' sequence' : ' sequences') : 'skipped: ' + i.why) })), del);
    }));
    $('badge1').textContent = state.inputs.length ? used.length + ' used' : '';
    $('badge2').replaceChildren(...(state.records ? [icon('check')] : []));
    $('badge3').textContent = state.extraction ? state.extraction.hits.length + ' found' : '';
    $('badge4').replaceChildren(...(state.aligned ? [icon('check')] : []));
    $('btnTranslate').disabled = state.busy || !used.length;
    $('btnRunAll').disabled = state.busy || !used.length;
    $('btnExtract').disabled = state.busy || !state.records;
    $('btnAlign').disabled = state.busy || !(state.extraction && state.extraction.hits.length);

    const files = state.busy ? [] : resultFiles();
    $('downloads').hidden = !files.length;
    $('dlList').replaceChildren(...files.map(([n, text]) => el('button', { onclick: () => save(n, text) }, icon('download'), el('span', { textContent: n }))));
    $('btnFolder').hidden = !(window.showDirectoryPicker && window.matchMedia('(pointer:fine)').matches);
    renderMain();
  }

  function table(head, rows) {
    return el('div', { className: 'scroll' }, el('table', {},
      el('thead', {}, el('tr', {}, ...head.map(h => el('th', { textContent: h })))),
      el('tbody', {}, ...rows.map(r => el('tr', {}, ...r.map(c => c instanceof Node ? (c.tagName === 'TD' ? c : el('td', {}, c)) : el('td', { textContent: c })))))));
  }
  const tag = (text, kind) => el('span', { className: 'tag ' + (kind || ''), textContent: text });
  const methodTag = m => m === 'Six-frame' ? tag('Six-frame', 'warn') : m ? tag(m) : '';
  const seqCell = s => el('td', { className: 'seq', textContent: s });

  function renderMain() {
    const tabs = [];
    if (state.records) tabs.push(['summary', 'Summary'], ['translated', 'Translated']);
    if (state.extraction && state.extraction.hits.length) tabs.push(['extracted', 'Extracted'], ['variants', 'Variants (' + state.extraction.groups.length + ')']);
    if (state.aligned) tabs.push(['alignment', 'Alignment']);
    if (tabs.length && !tabs.some(t => t[0] === state.tab)) state.tab = tabs[0][0];
    $('tabs').replaceChildren(...tabs.map(([key, label]) => {
      const b = el('button', { textContent: label, onclick: () => { state.tab = key; renderMain(); } });
      b.setAttribute('role', 'tab');
      b.setAttribute('aria-selected', String(key === state.tab));
      return b;
    }));
    const view = $('view');
    if (!tabs.length) {
      view.replaceChildren(el('div', { className: 'empty' },
        el('p', { textContent: used() ? 'Press “Run all”, or go step by step.' : 'Add sequencing files to begin.' }),
        el('button', { className: 'link', onclick: () => $('help').showModal() }, icon('help'), 'How does this work?')));
      return;
    }
    if (state.tab === 'summary') {
      const [head, ...rows] = summaryRows();
      view.replaceChildren(table(head, rows.map(r => r.map((c, i) =>
        i === 5 ? methodTag(c) : i === 6 && c ? tag(c, c === 'matched' || c === 'translated' ? 'ok' : 'err') : c))));
    } else if (state.tab === 'translated') {
      view.replaceChildren(table(['Name', 'Method', 'Length', 'Protein'],
        translatedRows().map(r => [r.id, methodTag(r.method), r.seq.length, seqCell(r.seq)])));
    } else if (state.tab === 'extracted') {
      view.replaceChildren(table(['Name', 'Method', 'Mismatches', 'Variant', 'Length', 'Extracted sequence'],
        state.extraction.hits.map(h => [h.id, methodTag(h.method), h.mismatches, h.group, h.seq.length, seqCell(h.seq)])));
    } else if (state.tab === 'variants') {
      view.replaceChildren(table(['Variant', 'Count', 'Members', 'Length', 'Sequence'],
        state.extraction.groups.map(g => [g.name, g.members.length, g.members.map(m => m.id + (m.method === 'Six-frame' ? ' (six-frame)' : '')).join(', '), g.seq.length, seqCell(g.seq)])));
    } else renderAlignment(view);
  }
  const used = () => state.inputs.some(i => i.use);

  const GROUPS = { h: 'AILMFWVC', p: 'NQST', b: 'KR', a: 'DE', g: 'G', o: 'P', y: 'HY' };
  const CLASS = {};
  Object.entries(GROUPS).forEach(([c, letters]) => [...letters].forEach(l => { CLASS[l] = c; }));

  const AA_NAMES = { A: 'Alanine', R: 'Arginine', N: 'Asparagine', D: 'Aspartate', C: 'Cysteine', Q: 'Glutamine', E: 'Glutamate', G: 'Glycine',
    H: 'Histidine', I: 'Isoleucine', L: 'Leucine', K: 'Lysine', M: 'Methionine', F: 'Phenylalanine', P: 'Proline', S: 'Serine', T: 'Threonine',
    W: 'Tryptophan', Y: 'Tyrosine', V: 'Valine', X: 'Unknown', '-': 'Gap', '*': 'Stop' };
  const pct = f => Core.percent(f) + '%';

  let resizeObserver = null, grid = null, panel = null;
  function renderAlignment(view) {
    const aligned = state.aligned, cols = state.cols;
    const mode = state.view || (narrow() ? 'text' : 'grid');
    if (state.ref !== 'consensus' && state.ref !== '' && !aligned.some(a => a.id === state.ref)) state.ref = '';
    const consensusRow = cols.map(c => c.top).join('');
    const refRow = state.ref === 'consensus' ? consensusRow : (aligned.find(a => a.id === state.ref) || {}).seq;
    const body = aligned.map(a => ({
      name: a.id,
      sequence: refRow && a.id !== state.ref ? [...a.seq].map((c, i) => c === refRow[i] && c !== '-' ? '.' : c).join('') : a.seq
    }));
    const shown = state.ref === 'consensus' ? [{ name: 'Consensus', sequence: consensusRow }].concat(body) : body;
    const refSelect = el('select', { onchange: e => { state.ref = e.target.value; renderMain(); } },
      el('option', { value: 'consensus', textContent: 'consensus' }), el('option', { value: '', textContent: 'none' }),
      ...aligned.map(a => el('option', { value: a.id, textContent: a.id })));
    refSelect.value = state.ref;
    const viewSelect = el('select', { onchange: e => { state.view = e.target.value; renderMain(); } },
      el('option', { value: 'grid', textContent: 'scrolling grid' }), el('option', { value: 'text', textContent: 'wrapped text' }));
    viewSelect.value = mode;
    const holder = el('div');
    panel = positionPanel(aligned, cols, state.ref === 'consensus' ? null : refRow);
    const parts = [el('div', { className: 'toolbar' }, el('label', {}, 'View', viewSelect), el('label', {}, 'Reference', refSelect),
      el('span', { className: 'hint', textContent: aligned.length + ' sequences, ' + cols.length + ' columns' })), holder, panel.node];
    if (refRow) {
      const rows = aligned.filter(a => a.id !== state.ref).map(a => {
        const d = Core.differences(refRow, a.seq);
        return [a.id, d.length, d.join(', ') || 'identical'];
      });
      parts.push(el('details', { className: 'fold' }, el('summary', { textContent: 'Changes relative to ' + (state.ref === 'consensus' ? 'the consensus' : state.ref) }),
        table(['Sequence', 'Count', 'Changes'], rows)));
    }
    view.replaceChildren(...parts);
    grid = null;
    if (resizeObserver) resizeObserver.disconnect();
    const draw = mode === 'grid' ? drawGrid : drawText;
    let width = 0;
    resizeObserver = new ResizeObserver(() => {
      if (Math.abs(holder.clientWidth - width) < 8) return;
      width = holder.clientWidth;
      requestAnimationFrame(() => { if (holder.isConnected) draw(holder, shown, width); });
    });
    resizeObserver.observe(holder);
    panel.select(state.pos, true);
  }

  /* Per-position amino acid frequencies: chart, details for one column, and a table of variable columns. */
  function positionPanel(aligned, cols, refRow) {
    const len = cols.length;
    const input = el('input', { type: 'number', min: 1, max: len, step: 1, id: 'posInput' });
    input.setAttribute('aria-label', 'Alignment column number');
    const stepper = d => el('button', { className: 'sq', title: d < 0 ? 'Previous column' : 'Next column', onclick: () => pick(state.pos + d) }, icon(d < 0 ? 'left' : 'right'));
    const summary = el('p', { className: 'posSum' }), bars = el('div', { className: 'bars' });
    const mark = el('div', { className: 'mark' });
    const strip = el('div', { className: 'strip', title: 'Variability across the alignment. Click to select a column.' });
    let svg = '<svg viewBox="0 0 ' + len + ' 40" preserveAspectRatio="none" aria-hidden="true">';
    cols.forEach((c, i) => { if (c.conservation < 1) { const h = Math.max(3, (1 - c.conservation) * 40); svg += '<rect x="' + i + '" y="' + (40 - h) + '" width="1" height="' + h + '"/>'; } });
    strip.innerHTML = svg + '</svg>'; // numbers only
    strip.append(mark);
    strip.onclick = e => { const r = strip.getBoundingClientRect(); pick(Math.floor((e.clientX - r.left) / r.width * len) + 1); };

    const varying = cols.filter(c => c.conservation < 1);
    let order = 'variability';
    const tbody = el('tbody');
    const rowFor = {};
    const fillTable = () => {
      const list = varying.slice().sort(order === 'variability' ? (x, y) => x.conservation - y.conservation || x.pos - y.pos : (x, y) => x.pos - y.pos);
      tbody.replaceChildren(...list.map(c => {
        const tr = el('tr', { tabIndex: 0, onclick: () => pick(c.pos), onkeydown: e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); pick(c.pos); } } },
          el('td', { textContent: c.pos }), el('td', { textContent: c.top === '-' ? 'gap' : c.top }), el('td', { textContent: pct(c.conservation) }),
          el('td', { textContent: c.list.slice(1).map(e => (e.aa === '-' ? 'gap' : e.aa) + ' ' + pct(e.f) + ' (' + e.n + ')').join(', ') }));
        rowFor[c.pos] = tr;
        return tr;
      }));
    };
    const sortSelect = el('select', { onchange: e => { order = e.target.value; fillTable(); mark.dispatchEvent(new Event('sync')); } },
      el('option', { value: 'variability', textContent: 'most variable first' }), el('option', { value: 'position', textContent: 'column number' }));
    const tableBox = varying.length
      ? el('div', {}, el('div', { className: 'toolbar' }, el('strong', { textContent: varying.length + ' of ' + len + ' columns vary' }), el('label', {}, 'Sort', sortSelect)),
        el('div', { className: 'scroll tall' }, el('table', {}, el('thead', {}, el('tr', {}, ...['Column', 'Consensus', 'Conservation', 'Other residues'].map(h => el('th', { textContent: h })))), tbody)))
      : el('p', { className: 'hint', textContent: 'All columns are fully conserved.' });
    fillTable();

    function pick(pos) { select(pos); }
    function select(pos) {
      pos = Math.max(1, Math.min(len, Math.round(+pos) || 1));
      state.pos = pos;
      input.value = pos;
      mark.style.left = ((pos - 1) / len * 100) + '%';
      mark.style.width = 'max(2px,' + (100 / len) + '%)';
      const c = cols[pos - 1], name = aa => AA_NAMES[aa] || aa;
      let extra = '';
      if (refRow) {
        const r = refRow[pos - 1];
        let n = 0;
        for (let i = 0; i < pos; i++) if (refRow[i] !== '-') n++;
        extra = r === '-' ? ' The reference has a gap here.' : ' Reference residue: ' + r + n + '.';
      }
      summary.replaceChildren(el('strong', { textContent: 'Column ' + pos + ' of ' + len + ': ' }),
        c.list.map(e => pct(e.f) + ' ' + name(e.aa).toLowerCase()).join(', ') + '.' + extra);
      bars.replaceChildren(...c.list.map(e => el('div', { className: 'bar' + (e.aa === c.top ? ' top' : '') },
        el('span', { className: 'res ' + (CLASS[e.aa] || ''), textContent: e.aa === '-' ? '' : e.aa }, e.aa === '-' ? icon('close') : null),
        el('span', { className: 'rname', textContent: name(e.aa) }),
        el('span', { className: 'track' }, el('span', { className: 'fill', style: 'width:' + (e.f * 100) + '%' })),
        el('span', { className: 'num', textContent: pct(e.f) + ' (' + e.n + ' of ' + c.total + ')' }))));
      Object.values(rowFor).forEach(tr => tr.classList.remove('sel'));
      if (rowFor[pos]) rowFor[pos].classList.add('sel');
      if (grid) grid.show(pos);
    }
    input.onchange = () => pick(input.value);
    const node = el('section', { className: 'pos' },
      el('h3', {}, icon('chart'), 'Position analysis'),
      el('div', { className: 'toolbar' }, el('label', {}, 'Column', stepper(-1), input, stepper(1)), el('span', { className: 'hint', textContent: 'or click a column number above the grid' })),
      strip, summary, bars, tableBox);
    return { node, select };
  }

  function drawGrid(holder, rows, width) {
    const total = rows[0].sequence.length;
    const msa = document.createElement('nightingale-msa');
    const labelWidth = Math.min(200, Math.max(90, Math.max(...rows.map(r => r.name.length)) * 8), Math.floor(width * 0.4));
    const inner = width - 10, tile = 20;
    const visible = Math.max(1, Math.min(total, Math.max(10, Math.floor((inner - labelWidth) / 17))));
    let from = Math.max(1, Math.min(state.gridFrom || 1, total - visible + 1));
    const attrs = {
      width: inner, height: Math.min(rows.length * tile + 16, Math.max(240, window.innerHeight - 260)),
      'label-width': labelWidth, 'tile-height': tile, 'color-scheme': 'clustal2', length: total,
      'display-start': from, 'display-end': from + visible - 1, 'highlight-color': '#0b66c3'
    };
    Object.entries(attrs).forEach(([k, v]) => msa.setAttribute(k, v));
    const head = el('div', { id: 'colHead' });
    const where = el('span', { className: 'hint' });
    const slider = el('input', { type: 'range', min: 1, max: Math.max(1, total - visible + 1), value: from });
    slider.setAttribute('aria-label', 'Scroll alignment columns');
    const viewer = () => msa.querySelector('msa-sequence-viewer');

    function drawHead() {
      const v = viewer();
      if (!v || !head.isConnected) return;
      const vr = v.getBoundingClientRect(), hr = head.getBoundingClientRect();
      if (!vr.width) return;
      const tw = vr.width / visible, offset = vr.left - hr.left;
      const digits = String(total).length;
      const step = [1, 2, 5, 10, 20, 50, 100, 200, 500].find(n => tw * n >= 7 * digits + 8) || 1000;
      head.dataset.tw = tw;
      head.dataset.offset = offset;
      const cells = [];
      for (let i = 0; i < visible && from + i <= total; i++) {
        const col = from + i, sel = col === state.pos;
        cells.push(el('div', { className: 'hc' + (sel ? ' sel' : ''), style: 'left:' + (offset + i * tw) + 'px;width:' + tw + 'px',
          textContent: sel || col % step === 0 ? String(col) : '' }));
      }
      head.replaceChildren(...cells);
    }
    function applyHighlight() {
      msa.setAttribute('highlight', state.pos + ':' + state.pos);
    }
    function setFrom(f) {
      from = Math.max(1, Math.min(f, total - visible + 1));
      state.gridFrom = from;
      msa.setAttribute('display-start', String(from));
      msa.setAttribute('display-end', String(from + visible - 1));
      slider.value = from;
      where.textContent = 'Columns ' + from + '-' + (from + visible - 1) + ' of ' + total;
      requestAnimationFrame(drawHead);
    }
    slider.oninput = () => setFrom(+slider.value);
    const columnAt = clientX => {
      const hr = head.getBoundingClientRect(), tw = +head.dataset.tw, off = +head.dataset.offset;
      return from + Math.floor((clientX - hr.left - off) / tw);
    };
    head.onclick = e => { const c = columnAt(e.clientX); if (c >= from && c <= Math.min(total, from + visible - 1)) panel.select(c); };
    // Clicking a residue also selects its column (ignore drags).
    let down = null;
    msa.addEventListener('pointerdown', e => { down = [e.clientX, e.clientY]; });
    msa.addEventListener('pointerup', e => {
      if (!down || Math.abs(e.clientX - down[0]) > 4 || Math.abs(e.clientY - down[1]) > 4) return;
      const v = viewer(), r = v && v.getBoundingClientRect();
      if (r && e.clientX >= r.left && e.clientX <= r.right) { const c = from + Math.floor((e.clientX - r.left) / (r.width / visible)); if (c <= total) panel.select(c); }
    });
    // Dragging the grid scrolls it: keep the header and slider in step.
    msa.addEventListener('fake-scroll', () => requestAnimationFrame(() => {
      const v = viewer();
      if (!v || !v.position || !v.tileWidth) return;
      const f = Math.max(1, Math.min(total - visible + 1, Math.round(v.position.xPos / v.tileWidth) + 1));
      if (f !== from) { from = f; state.gridFrom = f; slider.value = f; where.textContent = 'Columns ' + f + '-' + (f + visible - 1) + ' of ' + total; drawHead(); }
    }));

    holder.replaceChildren(el('div', { id: 'colScroll', hidden: total <= visible }, slider, where), el('div', { id: 'gridWrap' }, head, msa));
    where.textContent = 'Columns ' + from + '-' + (from + visible - 1) + ' of ' + total;
    grid = {
      show(pos) {
        if (pos < from || pos > from + visible - 1) setFrom(pos - Math.floor(visible / 2));
        else requestAnimationFrame(drawHead);
        applyHighlight();
      }
    };
    customElements.whenDefined('nightingale-msa').then(() => msa.updateComplete).then(() => {
      msa.data = rows;
      msa.setAttribute('display-end', String(from + visible - 1));
      applyHighlight();
      // The label column upper-cases names by default; keep them as written.
      requestAnimationFrame(() => {
        const labels = (msa.shadowRoot || msa).querySelector('msa-labels');
        const list = labels && (labels.shadowRoot || labels).querySelector('ul');
        if (list) list.style.textTransform = 'none';
        drawHead();
      });
    });
  }

  function drawText(holder, rows, width) {
    const nameWidth = Math.min(narrow() ? 12 : 28, Math.max(...rows.map(r => r.name.length)));
    const chars = Math.floor((width - 20) / 7.85);
    const per = Math.max(10, Math.floor((chars - nameWidth - 1) / 10) * 10);
    grid = null;
    const box = el('div', { id: 'textView' });
    const length = rows[0].sequence.length;
    const esc = s => s.replace(/[&<>]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;' }[c]));
    let html = '';
    for (let from = 0; from < length; from += per) {
      const to = Math.min(length, from + per);
      html += '<span class="name">' + ' '.repeat(nameWidth + 1) + (from + 1) + (to - from > 12 ? String(to).padStart(to - from - String(from + 1).length) : '') + '</span>\n';
      rows.forEach(r => {
        const n = r.name.length > nameWidth ? r.name.slice(0, nameWidth - 1) + '…' : r.name.padEnd(nameWidth);
        html += '<span class="name" title="' + esc(r.name).replace(/"/g, '&quot;') + '">' + esc(n) + '</span> ';
        for (const c of r.sequence.slice(from, to)) html += CLASS[c] ? '<i class="' + CLASS[c] + '">' + c + '</i>' : esc(c);
        html += '\n';
      });
      html += '\n';
    }
    box.innerHTML = html; // all file-derived text above is escaped
    holder.replaceChildren(box);
  }

  /* ---------- anchors ---------- */
  let anchors = [], defaults = [];
  const key = a => a.start + ',' + a.end;

  function saveAnchors() {
    if (!store.set('anchors', JSON.stringify(anchors)))
      $('anchorMsg').textContent = 'This browser is blocking storage: anchors will be lost when the page closes. Export them.';
  }
  function renderAnchors() {
    const select = $('anchorSelect'), previous = select.dataset.key;
    const wasCustom = select.options.length > 1 && select.value === 'custom';
    select.replaceChildren(...anchors.map((a, i) => el('option', { value: String(i), textContent: a.name || a.start + ' … ' + a.end })),
      el('option', { value: 'custom', textContent: 'Custom…' }));
    const at = anchors.findIndex(a => key(a) === previous);
    select.value = wasCustom ? 'custom' : at >= 0 ? String(at) : anchors.length ? '0' : 'custom';
    anchorSelected();
    // Results made with an anchor that is no longer selected are stale.
    if (state.extraction && previous && select.dataset.key !== previous) invalidate('extract');
    $('anchorList').replaceChildren(...anchors.map((a, i) => el('li', {},
      el('span', {}, a.name ? el('strong', { textContent: a.name + ': ' }) : null, a.start + ' … ' + a.end),
      el('button', { title: 'Delete', onclick: () => { anchors.splice(i, 1); saveAnchors(); renderAnchors(); } }, icon('trash')))));
  }
  function anchorSelected() {
    const select = $('anchorSelect');
    select.dataset.key = select.value === 'custom' ? '' : key(anchors[+select.value]);
    $('customBox').hidden = select.value !== 'custom';
  }
  /* Returns an error message, or '' when added. */
  function addAnchor(start, end, name) {
    const a = { start: Core.cleanAnchor(start), end: Core.cleanAnchor(end), name: String(name || '').trim() };
    if (!Core.validAnchor(a.start) || !Core.validAnchor(a.end)) return 'Both anchors are required and may only contain amino-acid letters.';
    if (anchors.some(x => key(x) === key(a))) return 'That anchor pair is already saved.';
    anchors.push(a);
    saveAnchors();
    renderAnchors();
    return '';
  }
  async function loadAnchors() {
    try { anchors = JSON.parse(store.get('anchors')) || []; } catch (e) { anchors = []; }
    anchors = anchors.filter(a => a && Core.validAnchor(a.start) && Core.validAnchor(a.end));
    renderAnchors();
    try {
      const r = await fetch('anchors.txt');
      if (r.ok) defaults = Core.parseAnchors(await r.text()).anchors;
    } catch (e) { /* offline before first cache */ }
    // Add shipped anchors this browser has not seen yet (deleted ones stay deleted).
    let seen = [];
    try { seen = JSON.parse(store.get('seenDefaults')) || []; } catch (e) { /* ignore */ }
    defaults.filter(d => !seen.includes(key(d)) && !anchors.some(a => key(a) === key(d))).forEach(d => anchors.push(Object.assign({}, d)));
    store.set('seenDefaults', JSON.stringify([...new Set(seen.concat(defaults.map(key)))]));
    saveAnchors();
    renderAnchors();
  }

  /* ---------- drag and drop (files or folders) ---------- */
  async function walk(entry, path, out) {
    if (entry.isFile) {
      const f = await new Promise((res, rej) => entry.file(res, rej));
      if (!f.name.startsWith('.')) { if (path) f.relativeName = path + f.name; out.push(f); }
    } else {
      const reader = entry.createReader();
      for (;;) {
        const batch = await new Promise((res, rej) => reader.readEntries(res, rej));
        if (!batch.length) break;
        for (const child of batch) await walk(child, path + entry.name + '/', out);
      }
    }
  }
  async function dropped(e) {
    e.preventDefault();
    $('drop').classList.remove('over');
    const plain = [...e.dataTransfer.files];
    const entries = [...(e.dataTransfer.items || [])].map(i => i.webkitGetAsEntry && i.webkitGetAsEntry()).filter(Boolean);
    if (!entries.some(x => x.isDirectory)) return addFiles(plain);
    const out = [];
    for (const entry of entries) await walk(entry, '', out);
    return addFiles(out);
  }

  /* ---------- theme, panels, events ---------- */
  const THEMES = ['auto', 'light', 'dark'];
  function setTheme(t) {
    if (t === 'auto') delete document.documentElement.dataset.theme;
    else document.documentElement.dataset.theme = t;
    const [name, label] = { auto: ['auto', 'Auto'], light: ['sun', 'Light'], dark: ['moon', 'Dark'] }[t];
    $('btnTheme').replaceChildren(icon(name), el('span', { className: 'lbl', textContent: label }));
    $('btnTheme').setAttribute('aria-label', 'Colour theme: ' + label);
    store.set('theme', t);
    $('btnTheme').dataset.theme = t;
  }
  function setPanel(open) {
    document.body.classList.toggle('nopanel', !open);
    $('btnPanel').setAttribute('aria-expanded', String(open));
    store.set('panel', open ? '1' : '0');
  }
  function setFooter(open) {
    $('footer').hidden = !open;
    $('footerTab').hidden = open;
    store.set('footer', open ? '1' : '0');
  }

  // Initialize footer as closed
  setFooter(false);

  $('btnTheme').onclick = () => setTheme(THEMES[(THEMES.indexOf($('btnTheme').dataset.theme) + 1) % 3]);
  $('btnPanel').onclick = () => setPanel(document.body.classList.contains('nopanel'));
  $('btnFooter').onclick = () => setFooter(false);
  $('footerTab').onclick = () => setFooter(true);
  $('btnHelp').onclick = () => $('help').showModal();
  $('btnAnchors').onclick = () => { $('anchorMsg').textContent = ''; $('anchorsDlg').showModal(); };
  $('btnFiles').onclick = () => $('fileInput').click();
  $('fileInput').onchange = e => { const f = [...e.target.files]; e.target.value = ''; addFiles(f); };
  $('btnExample').onclick = () => {
    state.files.clear();
    addFiles(window.EXAMPLE_FILES.map(f => new File([f.text], f.name)));
  };
  $('drop').ondragover = e => { e.preventDefault(); $('drop').classList.add('over'); };
  $('drop').ondragleave = () => $('drop').classList.remove('over');
  $('drop').ondrop = dropped;
  // A file dropped elsewhere must not navigate away and lose results.
  window.addEventListener('dragover', e => e.preventDefault());
  window.addEventListener('drop', e => e.preventDefault());
  $('btnRunAll').onclick = runAll;
  $('btnReset').onclick = () => {
    state.files.clear();
    filesChanged();
    ['customStart', 'customEnd', 'customName'].forEach(id => { $(id).value = ''; });
    $('mismatch').value = '0';
    $('uniqueOnly').checked = false;
    openStep(1);
  };
  $('btnTranslate').onclick = translate;
  $('btnExtract').onclick = extract;
  $('btnAlign').onclick = align;
  $('anchorSelect').onchange = () => { anchorSelected(); invalidate('extract'); status(''); };
  ['customStart', 'customEnd', 'mismatch'].forEach(id => { $(id).addEventListener('change', () => { invalidate('extract'); status(''); }); });
  $('uniqueOnly').onchange = () => { invalidate('align'); status(''); };
  $('btnSaveAnchor').onclick = () => {
    const error = addAnchor($('customStart').value, $('customEnd').value, $('customName').value);
    if (!error) { // same pair as the custom fields, so existing results stay valid
      $('anchorSelect').value = String(anchors.length - 1);
      anchorSelected();
    }
    status(error || 'Anchor saved in this browser.', error ? 'err' : '');
  };
  $('addAnchor').onsubmit = e => {
    e.preventDefault();
    const f = e.target.elements;
    const error = addAnchor(f.start.value, f.end.value, f.label.value);
    $('anchorMsg').textContent = error || 'Added.';
    if (!error) e.target.reset();
  };
  $('btnImport').onclick = () => $('anchorFile').click();
  $('anchorFile').onchange = async e => {
    const file = e.target.files[0];
    if (!file) return;
    const parsed = Core.parseAnchors(await file.text());
    e.target.value = '';
    let added = 0;
    parsed.anchors.forEach(a => { if (!addAnchor(a.start, a.end, a.name)) added++; });
    $('anchorMsg').textContent = 'Imported ' + added + ' new anchor pair(s).' + (parsed.bad.length ? ' Skipped invalid line(s): ' + parsed.bad.join(', ') + '.' : '');
  };
  $('btnExport').onclick = () => save('anchors.txt', Core.formatAnchors(anchors));
  $('btnDefaults').onclick = () => {
    let added = 0;
    defaults.forEach(a => { if (!addAnchor(a.start, a.end, a.name)) added++; });
    $('anchorMsg').textContent = added ? 'Restored ' + added + ' default pair(s).' : 'All defaults are already present.';
  };
  $('btnZip').onclick = saveZip;
  $('btnFolder').onclick = saveFolder;

  setTheme(THEMES.includes(store.get('theme')) ? store.get('theme') : 'auto');
  if (!narrow()) setPanel(store.get('panel') !== '0');
  else $('downloads').open = false; // keep results close to the top on phones
  setFooter(store.get('footer') !== '0');
  render();
  loadAnchors();
  if (!store.get('seenHelp')) { $('help').showModal(); store.set('seenHelp', '1'); }
  if ('serviceWorker' in navigator) navigator.serviceWorker.register('sw.js').catch(() => { /* offline mode unavailable */ });
})();
