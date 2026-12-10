/* Comb Code, Copyright (c) 2026 Avi Shor. Free to use, with or without credit. See LICENSE.md. No warranty. */
/* First-run guide for use.html. Additive: only uses the page's existing element ids; touches nothing else.
   Make a sample, get the scanner onto a phone, scan it, in about ten seconds. */
(function(){
var KEY='prismFirstRunDone',$=function(i){return document.getElementById(i)};
var make=$('createBtn'),prev=$('preview'),nav=document.querySelector('nav[role=tablist]');
if(!make||!prev||!nav)return;
var SCAN='https://getcombcode.github.io/use.html#scan';
try{SCAN=new URL('use.html#scan',location.href.split('#')[0]).href}catch(e){}
var p=document.createElement('section');p.id='firstRun';p.setAttribute('aria-label','מתחילים');
p.innerHTML='<div class="frHead"><h2>התנסו בעשר שניות</h2><button class="frSkip" type="button">הסתרה</button></div><ol>'+
'<li id="frS1"><span class="frNum">1 · יצירה</span><h3>קוד לדוגמה</h3><p>הקוד מכיל את הטקסט <strong>Hello, Comb!</strong>. כדי ליצור קוד משלכם, שנו את הטקסט למטה ולחצו על ׳יצירת הקוד שלי׳.</p><canvas class="frCode" id="frCode" width="10" height="10" aria-label="קוד Comb לדוגמה"></canvas></li>'+
'<li id="frS2"><span class="frNum">2 · פתיחת הסורק</span><h3 class="frDesktop">פתחו את הסורק בטלפון</h3><h3 class="frPhoneOnly">כבר פתחתם בטלפון</h3>'+
'<p class="frDesktop">כוונו את המצלמה הרגילה של הטלפון אל קוד הקישור הזה כדי לפתוח את סורק Comb.</p><canvas class="frQR frDesktop" id="frQR" width="10" height="10" aria-label="קישור לסורק של Comb"></canvas>'+
'<p class="frPhoneOnly">שמרו את תמונת הקוד או הציגו אותה במסך אחר.</p>'+
'<div class="frRow"><button class="frBtn alt" id="frCopy" type="button">העתקת הקישור</button><button class="frBtn alt" id="frShare" type="button" hidden>שיתוף הקישור</button></div><p class="frNote">המצלמה הרגילה קוראת את קוד הקישור שלמעלה. לסריקת קודי Comb השתמשו בסורק של Comb.</p></li>'+
'<li id="frS3"><span class="frNum">3 · סריקה</span><h3>כוונו את המצלמה אל הקוד</h3><p class="frDesktop">בסורק שבטלפון לחצו על ׳פתיחת המצלמה׳ וכוונו לקוד שמוצג במסך הזה.</p><p class="frPhoneOnly">לחצו על ׳פתיחת המצלמה׳ וכוונו לקוד שמוצג על מסך אחר.</p>'+
'<div class="frRow"><button class="frBtn" id="frRead" type="button">סריקה כאן במקום זאת</button></div><p id="frOut" class="frNote" role="status" aria-live="polite">הסריקה כאן נמשכת בערך שנייה, בלי להפעיל את המצלמה.</p></li></ol>';
nav.parentNode.insertBefore(p,nav);
function on(n){for(var i=1;i<=3;i++)$('frS'+i).classList.toggle('on',i<=n)}
if(localStorage.getItem(KEY)==='1'){p.hidden=true}
p.querySelector('.frSkip').onclick=function(){p.hidden=true;try{localStorage.setItem(KEY,'1')}catch(e){}};
function mirror(){var c=$('frCode'),s=prev;if(!s.width)return;c.width=s.width;c.height=s.height;c.getContext('2d').drawImage(s,0,0);on(3)}
function init(){
 if(!prev.width&&$('payload')&&!$('payload').value)$('payload').value='Hello, Comb!';
 if(!prev.width)try{make.click()}catch(e){}
 /* the page scrolls to the preview on Make; undo that for the automatic first render */
 window.scrollTo(0,0);mirror();on(3);
}
make.addEventListener('click',function(){setTimeout(mirror,60)});
var q=$('frQR');if(!(window.PrismQR&&PrismQR.draw(q,SCAN,5)))q.style.display='none';
$('frCopy').onclick=function(){var b=this;(navigator.clipboard?navigator.clipboard.writeText(SCAN):Promise.reject()).then(function(){b.textContent='הועתק'},function(){b.textContent=SCAN});setTimeout(function(){b.textContent='העתקת הקישור'},2500)};
if(navigator.share){$('frShare').hidden=false;$('frShare').onclick=function(){navigator.share({title:'סורק Comb',url:SCAN}).catch(function(){})}}
var out=$('frOut'),res=$('result'),waiting=false;
$('frRead').onclick=function(){if(!$('readPreview'))return;waiting=true;out.className='frNote';out.textContent='קוראים…';$('readPreview').click();setTimeout(function(){if(waiting){waiting=false;out.textContent='הסריקה נמשכת זמן רב מדי. פתחו את לשונית הסריקה לפרטים.'}},15000)};
new MutationObserver(function(){if(!waiting)return;var t=res.textContent||'';if(!t||/^(No code read yet|Reading|קוראים|עדיין לא נקרא קוד)/i.test(t))return;waiting=false;
 out.className='frOut frOk';
 var cd=null;try{cd=window.PrismCards&&PrismCards.detect(t)}catch(e){}
 var old=document.getElementById('frCard');if(old)old.remove();
 if(cd&&PrismCards.render){out.textContent='התוצאה: '+({wifi:'רשת Wi-Fi',vcard:'כרטיס איש קשר',ticket:'כרטיס'}[cd.type]||'הקוד שלכם')+'.';var cw=document.createElement('div');cw.id='frCard';cw.appendChild(PrismCards.render(cd));p.appendChild(cw)}
 else out.textContent='התוצאה: '+t;
 var b=document.getElementById('tab-generate');if(b)b.click();window.scrollTo({top:0,behavior:'smooth'})}).observe(res,{childList:true,characterData:true,subtree:true});
/* #scan and #make deep links open the matching tab (works with Comb's own tab buttons) */
function route(){var h=location.hash.slice(1),b={scan:'tab-scan',make:'tab-generate'}[h];if(b&&$(b))$(b).click()}
window.addEventListener('hashchange',route);
if(document.readyState==='complete')setTimeout(init,0);else window.addEventListener('load',function(){setTimeout(init,0)});
setTimeout(route,50);
})();
