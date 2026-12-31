"use strict";
/* Uniserve Weather service worker — shell only.
   Caches the app shell (page, manifest, icons) so the installed app
   opens fast and survives a dead connection. Weather data is NEVER
   cached: the station archive, the volume JSON, NWS, and every
   cross-origin request go straight to the network, so the read on
   screen is always as fresh as the bot's last run — or a named hole,
   never a stale copy wearing a fresh face. */

var CACHE = "uniserve-shell-v2";
var SHELL = [
  "./",
  "./index.html",
  "./manifest.webmanifest",
  "./icon-192.png",
  "./icon-512.png",
  "./favicon-32.png",
  "./apple-touch-icon.png"
];

self.addEventListener("install", function (event) {
  event.waitUntil(
    caches.open(CACHE).then(function (cache) {
      /* addAll would fail the whole install if one optional icon is
         missing; add each shell file on its own instead. */
      return Promise.all(SHELL.map(function (url) {
        return cache.add(url).catch(function () { /* named hole, shell still installs */ });
      }));
    }).then(function () { return self.skipWaiting(); })
  );
});

self.addEventListener("activate", function (event) {
  event.waitUntil(
    caches.keys().then(function (keys) {
      return Promise.all(keys.map(function (key) {
        return key === CACHE ? null : caches.delete(key);
      }));
    }).then(function () { return self.clients.claim(); })
  );
});

self.addEventListener("fetch", function (event) {
  var req = event.request;
  if (req.method !== "GET") return;

  var url = new URL(req.url);

  /* Cross-origin (archive mirror, NWS, map tiles, CDN): network only. */
  if (url.origin !== self.location.origin) return;

  /* Data beside the page (station archive, volume JSON, cards):
     network only, never cached, never served stale. */
  if (url.pathname.indexOf("/data/") !== -1 ||
      url.pathname.indexOf("/cards/") !== -1 ||
      /\.(csv|json)$/.test(url.pathname)) return;

  /* Page navigations: network first so a newly placed page lands
     immediately; cached shell only as the offline fallback. */
  if (req.mode === "navigate") {
    event.respondWith(
      /* no-cache: GitHub Pages sends max-age=600, so a plain fetch can
         serve the previous page for ~10 min after a placement. */
      fetch(req, { cache: "no-cache" }).then(function (res) {
        var copy = res.clone();
        caches.open(CACHE).then(function (cache) { cache.put("./index.html", copy); });
        return res;
      }).catch(function () {
        return caches.match("./index.html");
      })
    );
    return;
  }

  /* Shell assets (manifest, icons): cache first, refresh in background. */
  event.respondWith(
    caches.match(req).then(function (cached) {
      var network = fetch(req).then(function (res) {
        if (res && res.ok) {
          var copy = res.clone();
          caches.open(CACHE).then(function (cache) { cache.put(req, copy); });
        }
        return res;
      }).catch(function () { return cached; });
      return cached || network;
    })
  );
});
