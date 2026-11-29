// Light TH2Poly for the JSROOT GUI of THttpServer (PolyLightSniffer.cc).
//
// The server sends each large TH2Poly (alone or inside a canvas) as a proxy
// TH1D holding only the bin contents. JSROOT imports this module through the
// "_autoload" field of the top item ("tpcmap/" is in the import map of the
// THttpServer page) and calls polyLightAfterRequest() (item field
// "_after_request") on every object received for those items, monitoring
// included. It puts back a TH2Poly: the polygons and drawing attributes of a
// template TH2Poly read once per proxy ("?polyfull=1"), the contents, title,
// entries and minimum/maximum of the proxy.

import { parse, create } from 'jsroot/core';

const templates = {}; // proxy name -> TH2Poly read once

function proxyMap(hp) {
  try { return JSON.parse(hp?.h?._polylight || '{}'); } catch (e) { return {}; }
}

// full TH2Poly of a proxy, read once (blocks the page ~2 s the first time)
function getTemplate(hp, name, item) {
  if (templates[name]) return templates[name];
  try {
    const base = hp?.h?._online || '';
    const xhr = new XMLHttpRequest();
    xhr.open('GET', `${base}${item}/root.json?compact=23&polyfull=1`, false);
    xhr.send(null);
    if (xhr.status === 200) {
      const obj = parse(xhr.responseText);
      if (obj?.fBins?.arr) templates[name] = obj;
    } else
      console.error(`polylight: ${item}: HTTP ${xhr.status}`);
  } catch (err) {
    console.error(`polylight: cannot read TH2Poly of ${item}`, err);
  }
  return templates[name] || null;
}

function toPoly(hp, map, h) {
  const tpl = getTemplate(hp, h.fName, map[h.fName]);
  if (!tpl) return null;
  const src = h.fArray, tbins = tpl.fBins.arr, n = tbins.length;
  const bins = create('TList');
  bins.arr = new Array(n);
  bins.opt = new Array(n).fill('');
  for (let i = 0; i < n; ++i) // new bins, same polygons
    bins.arr[i] = Object.assign({}, tbins[i], { fContent: src[i + 1] || 0 });
  // JSROOT methods are own properties (core addMethods), copied as well
  return Object.assign({}, tpl, {
    fTitle: h.fTitle, fEntries: h.fEntries,
    fMinimum: h.fMinimum, fMaximum: h.fMaximum,
    fBins: bins, fCells: null
  });
}

function convert(hp, map, obj) {
  if (!obj || typeof obj !== 'object') return obj;
  if ((obj._typename === 'TH1D') && (map[obj.fName] !== undefined))
    return toPoly(hp, map, obj) || obj;
  if (((obj._typename === 'TCanvas') || (obj._typename === 'TPad')) && obj.fPrimitives?.arr) {
    const arr = obj.fPrimitives.arr;
    for (let i = 0; i < arr.length; ++i) arr[i] = convert(hp, map, arr[i]);
  }
  return obj;
}

export function polyLightAfterRequest(hp, item, obj) {
  return convert(hp, proxyMap(hp), obj);
}

// "_after_request" is looked up by name in the global scope
globalThis.polyLightAfterRequest = polyLightAfterRequest;
