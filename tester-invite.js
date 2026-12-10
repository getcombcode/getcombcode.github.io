(function(){
var OPT='https://play.google.com/apps/testing/app.combcode.scanner';
var GROUP='https://groups.google.com/g/comb-code-testers';
var INSTALL='https://play.google.com/store/apps/details?id=app.combcode.scanner';
if(window.top!==window.self)return;
try{
var nav=(performance.getEntriesByType&&performance.getEntriesByType('navigation')[0])||null;
var type=nav?nav.type:((performance.navigation&&performance.navigation.type===1)?'reload':'navigate');
var ref=document.referrer||'';
if(type!=='reload'&&ref&&(new URL(ref)).origin===location.origin)return;
}catch(_){}
var css='#ccInv{position:fixed;right:20px;bottom:20px;z-index:60;width:340px;max-width:calc(100vw - 32px);background:#fff;color:#1b1b1b;border-radius:22px;box-shadow:0 18px 50px rgba(0,0,0,.18),0 0 0 1px rgba(0,0,0,.06);padding:22px 22px 20px;font:400 15px/1.45 Poppins,system-ui,sans-serif;opacity:0;transform:translateY(16px);transition:opacity .35s ease,transform .35s cubic-bezier(.2,.8,.2,1)}'
+'#ccInv.on{opacity:1;transform:none}'
+'#ccInv h2{margin:0 28px 8px 0;font-size:18px;line-height:1.2;font-weight:700;letter-spacing:-.02em}'
+'#ccInv p{margin:0 0 12px;color:#6b6567;font-size:14.5px}'
+'#ccInv ol{margin:0 0 14px;padding-left:20px;color:#6b6567;font-size:14px}#ccInv ol li{margin:0 0 5px}'
+'#ccInv ol a{color:#2E5BFF;font-weight:600;text-decoration:none}#ccInv ol a:hover{text-decoration:underline}'
+'#ccInv .row{display:flex;flex-wrap:wrap;gap:8px 14px;align-items:center}'
+'#ccInv a.go{background:#2E5BFF;color:#fff;border-radius:980px;padding:10px 20px;font-weight:600;font-size:15px;text-decoration:none}'
+'#ccInv a.go:hover{background:#2250ec}'
+'#ccInv a.mk{color:#2E5BFF;font-weight:600;font-size:15px;text-decoration:none}#ccInv a.mk:hover{text-decoration:underline}'
+'#ccInv button{position:absolute;top:10px;right:10px;width:34px;height:34px;border:0;border-radius:50%;background:transparent;color:#6b6567;font-size:22px;line-height:1;cursor:pointer}'
+'#ccInv button:hover{background:#f5f3f2}'
+'#ccInv a:focus-visible,#ccInv button:focus-visible{outline:2px solid #2E5BFF;outline-offset:2px}'
+'@media(max-width:560px){#ccInv{left:12px;right:12px;bottom:12px;width:auto;max-width:none}}'
+'@media(prefers-reduced-motion:reduce){#ccInv{transition:none}}';
function show(){
var st=document.createElement('style');st.textContent=css;document.head.appendChild(st);
var d=document.createElement('div');d.id='ccInv';d.setAttribute('role','dialog');d.setAttribute('aria-label','Beta test the Comb Code app');
d.innerHTML='<h2>Beta test the Comb Code app</h2><p>The Android app is in early testing. Three quick steps with the same Google account:</p><ol><li><a href="'+GROUP+'" target="_blank" rel="noopener">Join the testers Google Group</a> (open to everyone)</li><li><a href="'+OPT+'" target="_blank" rel="noopener">Become a tester on Google Play</a></li><li><a href="'+INSTALL+'" target="_blank" rel="noopener">Install the app</a>, then scan a code you make here</li></ol><div class="row"><a class="go" href="'+OPT+'" target="_blank" rel="noopener">Join the beta</a><a class="mk" href="use.html">Make a code</a></div><button type="button" aria-label="Close">\u00d7</button>';
document.documentElement.appendChild(d);
requestAnimationFrame(function(){requestAnimationFrame(function(){d.classList.add('on')})});
function close(){d.classList.remove('on');setTimeout(function(){d.remove()},400)}
d.querySelector('button').addEventListener('click',close);
d.addEventListener('keydown',function(e){if(e.key==='Escape')close()});
}
function go(){setTimeout(show,2500)}
if(document.readyState==='complete')go();else window.addEventListener('load',go);
})();
