/* First-party page logic. No payload, query fields, cookies or referrer are sent. */
(()=>{
 'use strict';
 const endpoint='https://combcode-locale.avishorwork.workers.dev/locale';
 const here=new URL(location.href);
 const isHebrew=here.pathname.startsWith('/he/');
 const aliases={'/prism.html':'/comb.html','/prism-secure.html':'/comb-secure.html','/fast-camera.html':'/scan.html','/fast-reader.html':'/reader-lab.html','/slow-reader.html':'/reader.html'};
 const raw=here.pathname.replace(/^\/he(?=\/)/,'')||'/';
 const english=aliases[raw]||raw;
 const hebrew='/he'+(english==='/'?'/index.html':english);
 const key='cc-locale-english-fallback';
 const jump=path=>location.replace(path+here.search+here.hash);
 function toHebrew(){
   if((english==='/'||english==='/index.html')&&hebrew==='/he/index.html'){
     try{if(!document.referrer||new URL(document.referrer).origin!==here.origin)sessionStorage.setItem('cc-he-beta-entry',String(Date.now()));}catch(_){}
   }
   jump(hebrew);
 }
 function toEnglish(){try{sessionStorage.setItem(key,JSON.stringify([english,Date.now()]));}catch(_){}jump(english);}
 function ready(){const gate=document.getElementById('cc-locale-cover');if(gate)gate.remove();}
 async function check(){
   const controller=new AbortController();const timer=setTimeout(()=>controller.abort(),2300);
   try {const r=await fetch(endpoint,{method:'GET',mode:'cors',credentials:'omit',referrerPolicy:'no-referrer',cache:'no-store',redirect:'error',signal:controller.signal});return r.ok&&(await r.text())==='he';}catch(_){return false;}finally{clearTimeout(timer);}
 }
 function run(){
   if(isHebrew){
     window.combIsraelConfirmed=check();
     window.combLocaleStays=window.combIsraelConfirmed.then(isIL=>{if(isIL)ready();else toEnglish();return isIL;});
   }else{
     try{const skip=JSON.parse(sessionStorage.getItem(key)||'null');if(skip?.[0]===english&&Date.now()-skip[1]<5000){sessionStorage.removeItem(key);window.combLocaleStays=Promise.resolve(true);return;}}catch(_){}
     window.combLocaleStays=check().then(isIL=>{if(isIL)toHebrew();return !isIL;});
   }
 }
 window.addEventListener('pageshow',e=>{if(e.persisted)run();});
 if(isHebrew)window.addEventListener('pagehide',()=>{if(!document.getElementById('cc-locale-cover')){const style=document.createElement('style');style.id='cc-locale-cover';style.textContent='html{visibility:hidden!important}';document.head.append(style);}});
 run();
})();
