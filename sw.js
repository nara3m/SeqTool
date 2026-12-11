/* Offline support: always try the network first, fall back to the saved copy. */
const CACHE = 'seqtool-v1';
const FILES = ['./', 'anchors.txt', 'icon.svg', 'css/app.css',
  'js/theme.js', 'js/core.js', 'js/example.js', 'js/app.js', 'js/worker.js',
  'vendor/fflate.js', 'vendor/msa-viewer.js', 'vendor/prodigal.js', 'vendor/prodigal.wasm', 'vendor/muscle.js', 'vendor/muscle.wasm'];

self.addEventListener('install', e => {
  e.waitUntil(caches.open(CACHE).then(c => c.addAll(FILES)).then(() => self.skipWaiting()));
});
self.addEventListener('activate', e => {
  e.waitUntil(caches.keys().then(keys => Promise.all(keys.filter(k => k !== CACHE).map(k => caches.delete(k)))).then(() => self.clients.claim()));
});
self.addEventListener('fetch', e => {
  const url = new URL(e.request.url);
  if (e.request.method !== 'GET' || url.origin !== location.origin) return;
  e.respondWith(fetch(e.request).then(res => {
    if (res.ok) { const copy = res.clone(); e.waitUntil(caches.open(CACHE).then(c => c.put(e.request, copy))); }
    return res;
  }).catch(() => caches.match(e.request, { ignoreSearch: true }).then(hit => hit || Response.error())));
});
