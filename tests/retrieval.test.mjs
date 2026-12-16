import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import vm from 'node:vm';

// Exercise the same retrieval functions called by Run Analysis, with isolated DOM and network.
const page = readFileSync(new URL('../index.html', import.meta.url), 'utf8');
const code = page.split('<script>')[1].split('//  EVENT DETECTION')[0];
const ctx = vm.createContext({
  location: { hostname: 'stridasaurus.github.io' },
  setStatus() {},
  URLSearchParams,
  document: { getElementById: () => ({ value: 'H' }) },
});
vm.runInContext(code, ctx);
const base = Date.parse('2026-01-01T00:00:00Z');
const row = (minute, value, active = true, source = 'A') => ({
  time_tag: new Date(base + minute * 60000).toISOString().slice(0, -1),
  active, source, bz_gsm: value,
});
const main = Array.from({ length: 130 }, (_, i) => row(i, i));
const short = Array.from({ length: 125 }, (_, i) => row(130 + i, 210 + i, true, 'B'));
const extra = [row(0, 999, false), row(1, null), row(1010, 5)];
const data = [...main, ...short, ...extra].reverse();
assert.deepEqual(Array.from(ctx.parseNOAASignal(data)), Array.from({ length: 130 }, (_, i) => i));
assert.throws(() => ctx.parseNOAASignal(main.filter((_, i) => i !== 60)), /128 consecutive/);
assert.throws(() => ctx.parseNOAASignal(main.map(r => ({ ...r, active: false }))), /128 consecutive/);
ctx.fetch = async url => {
  assert.match(url, /\/json\/rtsw\/rtsw_mag_1m\.json$/);
  return { ok: true, json: async () => data };
};
assert.equal((await ctx.fetchBaseSignal()).bz.length, 130);
ctx.fetch = async () => ({ ok: false, status: 503 });
assert.match((await ctx.fetchBaseSignal()).error, /NOAA SWPC: HTTP 503/);
assert.match((await ctx.fetchUSGS([{id:'BOU'}, {id:'FRD'}], '2024-05-10T12:00')).error, /HTTP 503/);
assert.match((await ctx.fetchSuperMag([], '', null, 60)).error, /requires a user ID/);
console.log('Retrieval tests passed.');

if (process.argv.includes('--live')) {
  // curl uses the environment's configured network proxy (Node fetch may not).
  const { execFile } = await import('node:child_process');
  const { promisify } = await import('node:util');
  const curl = promisify(execFile);
  ctx.fetch = async url => {
    const { stdout } = await curl('curl', ['-fsS', '--max-time', '25', url], { maxBuffer: 4000000 });
    return { ok: true, json: async () => JSON.parse(stdout) };
  };
  const dsp = await import('../dsp.js');
  ctx.parseUSGSSeries = dsp.default.parseUSGSSeries;
  ctx.medianCadenceSec = dsp.default.medianCadenceSec;
  const live = await ctx.fetchBaseSignal();
  assert.ok(live.bz, live.error);
  console.log('Live NOAA:', live.bz.length, 'consecutive samples');
  const stations = 'BOU FRD CMO SIT NEW TUC HON SJG GUA'.split(' ').map(id => ({ id }));
  const historical = await ctx.fetchUSGS(stations, '2024-05-10T12:00');
  assert.ok(historical.sigs, historical.error);
  assert.equal(Object.keys(historical.sigs).length, 9);
  console.log('Live request for historical USGS example:', Object.keys(historical.sigs).length, '/ 9 stations');
}

// Exercise the app's Run Analysis and actual DSP worker; stub only rendering and DOM.
const nodes = new Map();
function node(id) {
  if (!nodes.has(id)) nodes.set(id, {
    value: '', style: {}, querySelectorAll: () => [], appendChild() {},
    classList: {remove() {}},
  });
  return nodes.get(id);
}
node('srcSelect').value = 'swpc1d';
node('stationDropPanel').style.display = 'none';
node('cadenceSel').value = '60';
node('datePick').value = '2024-05-10T12:00'; // hidden historical date must not label NOAA/synthetic
const host = vm.createContext({
  document: { getElementById: node, createElement: () => ({}) },
  location: { hostname: 'stridasaurus.github.io' },
  console, setTimeout, clearTimeout, URLSearchParams,
});
let resolve;
host.Worker = class {
  constructor() {
    this.listeners = {};
    this.worker = vm.createContext({
      self: {
        addEventListener: (_, handler) => { this.onRequest = handler; },
        postMessage: data => { this.listeners.message({ data }); if(data.type==='result') resolve(data.result); },
      },
      importScripts: () => vm.runInContext(
        readFileSync(new URL('../dsp.js', import.meta.url), 'utf8'), this.worker),
    });
    vm.runInContext(readFileSync(new URL('../dsp.worker.js', import.meta.url), 'utf8'), this.worker);
  }
  addEventListener(type, listener) { this.listeners[type] = listener; }
  postMessage(data) { queueMicrotask(() => this.onRequest({ data })); }
};
vm.runInContext(page.split('<script>')[1].split('// Rerender coherogram when significance mask is toggled')[0], host);
vm.runInContext(readFileSync(new URL('../dsp.js', import.meta.url), 'utf8'), host);
for (const fn of ['saveSettings','renderCoherogram','drawColorbar','updateStationDropLabel']) host[fn] = () => {};
host.fetch = async () => ({ok:false,status:503});
async function runApp() {
  const result = new Promise(r => { resolve = r; });
  await host.runAnalysis();
  return result;
}
const fallback = await runApp();
assert.equal(fallback.pickDate, null);
assert.ok(fallback.useSynth);
assert.match(node('statusText').textContent, /synthetic substorm only.*NOAA SWPC: HTTP 503/);
assert.match(node('provBadge').textContent, /SYNTHETIC/);
host.fetch = async () => ({ok:true,json:async () => data});
const modeled = await runApp();
assert.equal(modeled.pickDate, null);
assert.equal(modeled.useSynth, false);
assert.match(node('statusText').textContent, /modeled from NOAA SWPC solar wind/);
assert.match(node('provBadge').textContent, /MODELED/);
console.log('Run Analysis and DSP worker integration passed (DOM and provider mocked).');
