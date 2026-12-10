/* Comb Code, Copyright (c) 2026 Avi Shor. Free to use, with or without credit. See LICENSE.md. No warranty. */
// Registers the Comb Code offline service worker. Safe to include on any page:
// <script src="comb-pwa.js"></script>  (duplicate includes are harmless)
if('serviceWorker'in navigator&&(location.protocol==='https:'||location.hostname==='localhost'||location.hostname==='127.0.0.1')){
  navigator.serviceWorker.register('/comb-sw.js',{updateViaCache:'none'}).catch(()=>{});
}
