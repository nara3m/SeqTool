/* Pure pipeline logic (no DOM). Used by the page and by the tests. */
(function (root) {
  'use strict';

  const OUTPUT_NAMES = /^(translated_sequences|translated_sequneces|extracted_sequences|unique_sequences|aligned)( ?\(\d+\))?\.fasta$|^summary( ?\(\d+\))?\.csv$|^anchors( ?\(\d+\))?\.txt$/i;
  const INPUT_EXT = /\.(fasta|fa|fas|fna|seq|txt|ab1|abi)$/i;

  const baseName = n => n.replace(/^.*[\\/]/, '');
  const stem = n => baseName(n).replace(/\.[^.]*$/, '');
  const safeId = s => s.trim().replace(/\s+/g, '_') || 'sequence';

  function cleanDna(raw, where) {
    const seq = raw.replace(/[\s\d\-.*]/g, '').toUpperCase().replace(/U/g, 'T');
    if (!seq) throw new Error(where + ': no sequence found');
    const bad = seq.replace(/[ACGTNRYSWKMBDHV]/g, '').length;
    if (bad) throw new Error(where + ': not a DNA sequence (' + bad + ' unexpected characters)');
    return seq;
  }

  /* FASTA, or a bare sequence (common for .seq files). */
  function parseText(text, fileName) {
    text = text.replace(/^﻿/, '');
    if (!/^\s*>/.test(text)) return [{ id: safeId(stem(fileName)), seq: cleanDna(text, fileName) }];
    const records = [];
    let cur = null;
    for (const line of text.split(/\r\n|\r|\n/)) {
      const t = line.trim();
      if (t.startsWith('>')) {
        cur = { id: t.slice(1).trim().split(/\s+/)[0] || safeId(stem(fileName)), parts: [] };
        records.push(cur);
      } else if (cur && t && !t.startsWith(';')) cur.parts.push(t);
    }
    return records.map(r => ({ id: r.id, seq: cleanDna(r.parts.join(''), fileName + ' > ' + r.id) }));
  }

  /* ABIF (.ab1) reader: base calls (PBAS) and per-base quality (PCON). */
  function parseAb1(bytes, fileName) {
    const dv = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    const str = (o, n) => String.fromCharCode.apply(null, bytes.subarray(o, o + n));
    if (bytes.length < 34 || str(0, 4) !== 'ABIF') throw new Error(fileName + ': not a valid .ab1 file');
    const count = dv.getInt32(18), dir = dv.getInt32(26), tags = {};
    if (count < 0 || dir < 0 || dir + count * 28 > bytes.length) throw new Error(fileName + ': damaged .ab1 file');
    for (let i = 0; i < count; i++) {
      const o = dir + i * 28, size = dv.getInt32(o + 16);
      const at = size <= 4 ? o + 20 : dv.getInt32(o + 20);
      if (size >= 0 && at >= 0 && at + size <= bytes.length) tags[str(o, 4) + dv.getInt32(o + 4)] = { at, size };
    }
    const calls = tags.PBAS2 || tags.PBAS1;
    if (!calls) throw new Error(fileName + ': .ab1 file contains no base calls');
    const q = tags.PCON2 || tags.PCON1;
    let meanQ = null;
    if (q && q.size) {
      let sum = 0;
      for (let i = 0; i < q.size; i++) sum += bytes[q.at + i];
      meanQ = Math.round(sum / q.size);
    }
    return [{ id: safeId(stem(fileName)), seq: cleanDna(str(calls.at, calls.size), fileName), meanQ }];
  }

  /* Decide which uploaded files are used. files: [{name}] */
  function selectInputs(names) {
    const ab1 = new Set(names.filter(n => /\.(ab1|abi)$/i.test(n)).map(n => n.replace(/\.[^.]*$/, '').toLowerCase()));
    return names.map(n => {
      if (OUTPUT_NAMES.test(baseName(n))) return { name: n, use: false, why: 'result file from an earlier run' };
      if (!INPUT_EXT.test(n)) return { name: n, use: false, why: 'unsupported file type' };
      if (/\.seq$/i.test(n) && ab1.has(n.replace(/\.[^.]*$/, '').toLowerCase()))
        return { name: n, use: false, why: '.ab1 of the same sample is used instead' };
      return { name: n, use: true };
    });
  }

  /* ---------- translation ---------- */
  const BASES = 'TCAG';
  const AAS = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
  const IUPAC = { A: 'A', C: 'C', G: 'G', T: 'T', R: 'AG', Y: 'CT', S: 'CG', W: 'AT', K: 'GT', M: 'AC', B: 'CGT', D: 'AGT', H: 'ACT', V: 'ACG', N: 'ACGT' };
  const COMP = { A: 'T', C: 'G', G: 'C', T: 'A', R: 'Y', Y: 'R', S: 'S', W: 'W', K: 'M', M: 'K', B: 'V', D: 'H', H: 'D', V: 'B', N: 'N' };

  function translateCodon(c) {
    let aa = null;
    for (const a of IUPAC[c[0]]) for (const b of IUPAC[c[1]]) for (const d of IUPAC[c[2]]) {
      const x = AAS[BASES.indexOf(a) * 16 + BASES.indexOf(b) * 4 + BASES.indexOf(d)];
      if (aa === null) aa = x; else if (aa !== x) return 'X';
    }
    return aa;
  }
  const revComp = s => { let o = ''; for (let i = s.length - 1; i >= 0; i--) o += COMP[s[i]]; return o; };

  /* Stop-free stretches from all six frames. */
  function sixFrame(dna) {
    const out = [];
    [['+', dna], ['-', revComp(dna)]].forEach(([sign, s]) => {
      for (let f = 0; f < 3; f++) {
        let p = '';
        for (let i = f; i + 3 <= s.length; i += 3) p += translateCodon(s.substr(i, 3));
        p.split('*').forEach(seg => { if (seg) out.push({ frame: sign + (f + 1), seq: seg }); });
      }
    });
    return out;
  }

  function parseProdigal(text) {
    const genes = [];
    let g = null;
    for (const line of text.split('\n')) {
      if (line.startsWith('>')) {
        const m = /ID=(\d+)_(\d+)/.exec(line);
        g = { name: line.slice(1).split(/\s+/)[0], ordinal: m ? +m[1] : 1, seq: '' };
        genes.push(g);
      } else if (g) g.seq += line.trim();
    }
    return genes;
  }

  /* Give every name a unique value: duplicates get the file name, then a number. */
  function uniqueNames(items) {
    const count = new Map(), used = new Set();
    items.forEach(i => count.set(i.name, (count.get(i.name) || 0) + 1));
    items.forEach(i => {
      let n = count.get(i.name) > 1 ? i.name + '__' + safeId(stem(i.file)) : i.name;
      for (let k = 2, base = n; used.has(n); k++) n = base + '_' + k;
      used.add(n);
      i.id = n;
    });
    return items;
  }

  /* ---------- anchors ---------- */
  const cleanAnchor = s => String(s || '').replace(/\s+/g, '').toUpperCase();
  const validAnchor = s => /^[ACDEFGHIKLMNPQRSTVWYX]+$/.test(s);

  function parseAnchors(text) {
    const anchors = [], bad = [];
    text.replace(/^﻿/, '').split(/\r\n|\r|\n/).forEach((line, i) => {
      if (!line.trim() || line.trim().startsWith('#')) return;
      const p = line.split(',');
      const start = cleanAnchor(p[0]), end = cleanAnchor(p[1]);
      if (validAnchor(start) && validAnchor(end)) anchors.push({ start, end, name: p.slice(2).join(',').trim() });
      else bad.push(i + 1);
    });
    return { anchors, bad };
  }
  const formatAnchors = list => list.map(a => a.start + ',' + a.end + (a.name ? ',' + a.name : '')).join('\n') + '\n';

  /* Positions where `pat` matches with at most `max` substitutions. */
  function findAll(seq, pat, max) {
    if (pat.length < 8) max = 0; // short anchors would match by chance
    const hits = [];
    for (let i = 0; i + pat.length <= seq.length; i++) {
      let mm = 0;
      for (let j = 0; j < pat.length && mm <= max; j++) if (seq[i + j] !== pat[j]) mm++;
      if (mm <= max) hits.push({ pos: i, mm });
    }
    return hits;
  }

  /* Best start anchor (fewest mismatches, then first), then best end anchor after it
     (fewest mismatches, then last). */
  function cut(protein, start, end, maxMm) {
    const p = protein.replace(/\*+$/, '');
    const firsts = findAll(p, start, maxMm).sort((a, b) => a.mm - b.mm || a.pos - b.pos);
    if (!firsts.length) return null;
    const lasts = findAll(p, end, maxMm).sort((a, b) => a.mm - b.mm || b.pos - a.pos);
    for (const f of firsts) {
      const l = lasts.find(x => x.pos >= f.pos + start.length);
      if (l) return { seq: p.slice(f.pos + start.length, l.pos), mismatches: f.mm + l.mm };
    }
    return null;
  }

  function whyNoMatch(proteins, start, end, maxMm) {
    const s = proteins.some(p => findAll(p, start, maxMm).length), e = proteins.some(p => findAll(p, end, maxMm).length);
    if (s && e) return 'end anchor not found after start anchor';
    if (s) return 'end anchor not found';
    if (e) return 'start anchor not found';
    return 'neither anchor found';
  }

  /* records: [{file, id, seq, genes:[{id, seq}]}]
     Prodigal genes are searched first; six-frame translation only if none match. */
  function extract(records, start, end, maxMm) {
    const hits = [], status = [];
    records.forEach((r, index) => {
      let found = [], empty = false;
      r.genes.forEach(g => {
        const c = cut(g.seq, start, end, maxMm);
        if (c && c.seq) found.push({ name: g.id, file: r.file, record: index, method: 'Prodigal', seq: c.seq, mismatches: c.mismatches });
        else if (c) empty = true;
      });
      let frames = null;
      if (!found.length) {
        frames = sixFrame(r.seq);
        let best = null;
        frames.forEach(f => {
          const c = cut(f.seq, start, end, maxMm);
          if (c && c.seq && (!best || c.mismatches < best.mismatches || (c.mismatches === best.mismatches && c.seq.length > best.seq.length)))
            best = { seq: c.seq, mismatches: c.mismatches, frame: f.frame };
          else if (c && !c.seq) empty = true;
        });
        if (best) found = [{ name: r.id + '_sixframe' + best.frame, file: r.file, record: index, method: 'Six-frame', frame: best.frame, seq: best.seq, mismatches: best.mismatches }];
      }
      hits.push(...found);
      status.push(found.length ? { matched: true } : {
        matched: false,
        reason: empty ? 'nothing between the anchors' : whyNoMatch(r.genes.map(g => g.seq).concat(frames.map(f => f.seq)), start, end, maxMm)
      });
    });
    return { hits: uniqueNames(hits), status };
  }

  function groupIdentical(hits) {
    const map = new Map();
    hits.forEach(h => { if (!map.has(h.seq)) map.set(h.seq, []); map.get(h.seq).push(h); });
    return [...map.entries()].sort((a, b) => b[1].length - a[1].length).map(([seq, members], i) => {
      const name = 'V' + (i + 1);
      members.forEach(m => { m.group = name; });
      return { name, seq, members };
    });
  }

  const toFasta = list => list.map(x => '>' + x.id + '\n' + x.seq + '\n').join('');
  function parseAligned(text) {
    const out = [];
    for (const line of text.split('\n')) {
      if (line.startsWith('>')) out.push({ id: line.slice(1).trim(), seq: '' });
      else if (out.length) out[out.length - 1].seq += line.trim();
    }
    return out;
  }
  /* Per-position residue frequencies. weights (optional) gives how many real sequences
     each row stands for, e.g. when only unique variants were aligned. */
  function columnFrequencies(aligned, weights) {
    const len = aligned.length ? aligned[0].seq.length : 0;
    const cols = [];
    for (let i = 0; i < len; i++) {
      const counts = {};
      let total = 0;
      aligned.forEach((a, k) => {
        const w = weights ? weights[k] : 1;
        counts[a.seq[i]] = (counts[a.seq[i]] || 0) + w;
        total += w;
      });
      // Highest count first; on a tie a residue beats a gap, then alphabetical.
      const list = Object.keys(counts)
        .sort((x, y) => counts[y] - counts[x] || (x === '-') - (y === '-') || (x < y ? -1 : 1))
        .map(aa => ({ aa, n: counts[aa], f: counts[aa] / total }));
      cols.push({ pos: i + 1, total, list, top: list[0].aa, conservation: list[0].f });
    }
    return cols;
  }
  const consensus = (aligned, weights) => columnFrequencies(aligned, weights).map(c => c.top).join('');
  const percent = f => Math.round(f * 1000) / 10;
  const residueName = aa => (aa === '-' ? 'gap' : aa);

  function frequencyCsv(cols) {
    const rows = [['Column', 'Consensus', 'Conservation (%)', 'Sequences', 'Distinct residues', 'Frequencies']];
    cols.forEach(c => rows.push([c.pos, residueName(c.top), percent(c.conservation), c.total, c.list.length,
      c.list.map(e => residueName(e.aa) + ' ' + percent(e.f) + '% (' + e.n + ')').join('; ')]));
    return toCsv(rows);
  }

  /* Changes versus a reference row, numbered on the ungapped reference. */
  function differences(ref, seq) {
    const out = [];
    let pos = 0;
    for (let i = 0; i < ref.length; i++) {
      const r = ref[i], s = seq[i];
      if (r !== '-') pos++;
      if (r === s) continue;
      if (r === '-') out.push('ins' + pos + s);
      else if (s === '-') out.push(r + pos + 'del');
      else out.push(r + pos + s);
    }
    return out;
  }

  function toCsv(rows) {
    return rows.map(r => r.map(v => {
      let s = v === null || v === undefined ? '' : String(v);
      if (/^[=+\-@\t\r]/.test(s) && typeof v !== 'number') s = "'" + s; // no spreadsheet formulas
      return /[",\n\r]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
    }).join(',')).join('\r\n') + '\r\n';
  }

  const api = { INPUT_EXT, baseName, stem, parseText, parseAb1, selectInputs, sixFrame, revComp, parseProdigal, uniqueNames,
    cleanAnchor, validAnchor, parseAnchors, formatAnchors, cut, extract, groupIdentical, toFasta, parseAligned, consensus, columnFrequencies, frequencyCsv, percent, differences, toCsv };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.Core = api;
})(this);
