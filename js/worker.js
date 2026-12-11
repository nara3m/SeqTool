/* Runs Prodigal and MUSCLE (WebAssembly) off the main thread. */
'use strict';
importScripts('../vendor/prodigal.js', '../vendor/muscle.js');

const FACTORY = { prodigal: () => createProdigal, muscle: () => createMuscle };
const ARGS = {
  prodigal: ['-i', '/in.fa', '-a', '/out.fa', '-p', 'meta', '-q', '-o', '/dev/null'],
  muscle: ['-in', '/in.fa', '-out', '/out.fa', '-quiet']
};
const compiled = {};

function compile(tool) {
  if (!compiled[tool]) {
    compiled[tool] = fetch('../vendor/' + tool + '.wasm')
      .then(r => { if (!r.ok) throw new Error('could not load ' + tool + '.wasm (' + r.status + ')'); return r.arrayBuffer(); })
      .then(b => WebAssembly.compile(b));
    compiled[tool].catch(() => { delete compiled[tool]; });
  }
  return compiled[tool];
}

async function run(tool, input) {
  const wasm = await compile(tool);
  let status = 0, log = '', failed;
  const failure = new Promise((_, reject) => { failed = reject; });
  // A fresh instance per run: both programs keep global state.
  const ready = new Promise(resolve => {
    FACTORY[tool]()({
      print: () => {},
      printErr: t => { log += t + '\n'; },
      quit: (code, err) => { status = code; throw err; },
      instantiateWasm: (imports, done) => {
        WebAssembly.instantiate(wasm, imports).then(i => done(i, wasm)).catch(failed);
        return {};
      }
    }).then(m => { delete m.then; resolve({ m }); });
  });
  const { m } = await Promise.race([ready, failure]);
  m.FS.writeFile('/in.fa', input);
  const argv = [tool, ...ARGS[tool]];
  const ptr = m.stackAlloc((argv.length + 1) * 4);
  argv.forEach((a, i) => m.setValue(ptr + i * 4, m.allocateUTF8OnStack(a), 'i32'));
  m.setValue(ptr + argv.length * 4, 0, 'i32');
  try {
    m.ccall('run_tool', 'number', ['number', 'number'], [argv.length, ptr]);
  } catch (e) {
    if (!e || e.name !== 'ExitStatus') throw new Error(tool + ' crashed: ' + (e && e.message || e));
  }
  if (status) throw new Error(tool + ' failed (code ' + status + ') ' + log.trim().slice(-300));
  return m.FS.readFile('/out.fa', { encoding: 'utf8' });
}

self.onmessage = async e => {
  const { id, tool, input } = e.data;
  try { self.postMessage({ id, output: await run(tool, input) }); }
  catch (err) { self.postMessage({ id, error: String(err && err.message || err) }); }
};
