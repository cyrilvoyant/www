(()=>{
'use strict';
/* Search of www.cyrilvoyant.com and cyrilvoyant.github.io, in the browser: nothing is sent to a server.
   Light index (titles, keywords, headings, descriptions) first, then the full text of the pages. */
const GREEK={'α':' alpha ','β':' beta ','γ':' gamma ','δ':' delta ','σ':' sigma ','ς':' sigma ','χ':' khi','λ':' lambda ','μ':' mu ','π':' pi ','φ':' phi ','θ':' theta ','η':' eta ','ω':' omega '};
const norm=s=>s.normalize('NFKD').replace(/[\u0300-\u036f\u00ad]/g,'').toLowerCase().replace(/[αβγδσςχλμπφθηω]/g,c=>GREEK[c]).replace(/œ/g,'oe').replace(/æ/g,'ae').replace(/[^\p{L}\p{N}%]+/gu,' ').trim();
const STOP=new Set('le la les l un une des de du d et ou en au aux a dans sur pour par avec sans ce cet cette ces est sont que qui quoi qu quel quelle quels quelles comment pourquoi faire fait je j mon ma mes me m votre vos ton ta tes son sa ses il elle on nous vous plus the an of to in for and or with without how what which is are do does i my your from by on at it its this that should can use sert servent servir signifie signifient veut veulent dire explique expliques expliquer expliquez utilise utilisent utiliser trouver trouve savoir peut peux peuvent quand ou where when why who whom used uses using meaning explain explains explained tell show find there was were be'.split(' '));
const stem=w=>w.length>3&&/[sx]$/.test(w)&&!/(ss|us|is|os)$/.test(w)?w.slice(0,-1):w;
const words=s=>{const n=norm(s);return n?n.split(' '):[]};
/* several ways to write the same thing */
const SAME=[['khi2',/\b(?:khi|chi|ki) ?(?:2|deux|carre|square|squared)\b/g],['r2',/\br ?(?:2|carre|squared?|square)\b/g],['student',/\b(?:t test de student|test t de student|student s t test|student t test|test de student|t test|ttest|test t)\b/g],['p value',/\b(?:pvalue|valeur p|valeurs p|p valeur)\b/g],['lql equiv',/\blqlequiv\b/g],['frugalcast',/\bfrugal cast\b/g],['autoregressi',/\b(?:auto regressi)/g]];
const same=n=>{for(const [to,rx] of SAME)n=n.replace(rx,to);return n};
const prep=s=>same(norm(s));
const toks=s=>{const n=prep(s);return n?n.split(' ').map(stem):[]};
const uniq=a=>[...new Set(a)];
const FIELD=[['T',12],['K',10],['W',8],['H',5],['D',4]];
class Engine{
  constructor(rows){this.E=rows.map(r=>{const k=r.k.map(prep),w=r.w.map(prep);return{r,T:uniq(toks(r.t+' '+(r.a||''))),K:uniq(r.k.flatMap(toks)),W:uniq(r.w.flatMap(toks)),H:uniq(r.h.flatMap(toks)),D:uniq(toks(r.d)),pt:prep(r.t+' · '+(r.a||'')),pk:new Set(k),pw:new Set(w),kj:' '+k.join(' | ')+' | '+w.join(' | ')+' ',ph:r.h.map(prep),pd:prep(r.d),X:null,px:''}});this.full=false;this.voc={};this.tx={};this.raw={};for(const e of this.E)this.learn(e,['T','K','W','H','D']);for(const [l,w] of [['fr','carre'],['en','square']])this.voc[l]?.set(w,5);
    for(const r of rows)for(const s of [r.t,...r.k,...r.w,...r.h,r.d])for(const w of s.toLowerCase().match(/[\p{L}\p{N}]+/gu)||[]){const t=toks(w)[0];if(t)this.raw[r.l+t]??=w}}
  learn(e,F){const v=this.voc[e.r.l]??=new Map();for(const w of uniq(F.flatMap(f=>e[f]||[])))v.set(w,(v.get(w)||0)+1)}
  addText(texts){this.E.forEach((e,i)=>{e.px=prep(texts[i]||'');const m=new Map();for(const w of e.px.split(' ')){const s=stem(w);m.set(s,(m.get(s)||0)+1)}e.X=m;const x=this.tx[e.r.l]??=new Map();for(const w of m.keys())x.set(w,(x.get(w)||0)+1)});this.full=true}
  /* how well one word of the question matches a list of words: 1 same word, less for a beginning */
  hit(list,q){let b=0;for(const w of list){if(w===q)return 1;if(q.length>2&&w.startsWith(q))b=Math.max(b,w.length-q.length<3?.8:.6);else if(w.length>4&&q.length>w.length&&q.startsWith(w)&&q.length-w.length<3)b=Math.max(b,.55)}return b}
  known(q,l){const v=this.voc[l];if(!v)return false;if(q.length<3||v.has(q)||(this.tx[l]?.get(q)||0)>2)return true;for(const w of v.keys())if(w.startsWith(q))return true;return false}
  parse(query){const p=prep(query).replace(/^(what do(?:es)? .+) means?$/,'$1'),all=p?p.split(' '):[];let t=all.filter(w=>!STOP.has(w)&&w.length>1);if(!t.length)t=all;return{phrase:p,terms:uniq(t.map(stem))}}
  score(e,q){let sum=0,ok=0;for(const t of q.terms){let best=0;for(const [f,w] of FIELD)best=Math.max(best,w*this.hit(e[f],t));let extra=0;for(const [f,w] of FIELD)if(w*this.hit(e[f],t)<best)extra+=w*this.hit(e[f],t)*.12;
      if(e.X){const n=e.X.get(t)||0;if(n)extra+=Math.min(2.5,.7+Math.log2(n)*.45);else if(!best&&t.length>3)for(const w of e.X.keys())if(w.startsWith(t)){extra+=.5;break}}
      if(best+extra>0){ok++;sum+=(best+extra)*(q.idf?.[t]??1)}}
    if(!ok)return{s:0,ok:0};
    const p=q.phrase,pad=' '+p+' ';let b=0;if(e.r.z&&e.pk.has(p))b+=e.r.z;
    if(p.length>1){if(e.pk.has(p))b+=26;else if(e.pw.has(p))b+=22;else if(e.kj.includes(pad))b+=8;
      const T=' '+e.pt+' ';if(T.startsWith(pad))b+=16;else if(T.includes(pad))b+=12;if(e.ph.some(h=>(' '+h+' ').includes(pad)))b+=5;if((' '+e.pd+' ').includes(pad))b+=3;if(q.terms.length>1&&e.px&&(' '+e.px+' ').includes(pad))b+=3}
    return{s:(sum+b)*Math.pow(ok/q.terms.length,2),ok}}
  weigh(q,l){const v=this.voc[l]||new Map(),N=this.E.filter(e=>e.r.l===l).length||1;q.idf={};for(const t of q.terms){const n=v.get(t)||0;q.idf[t]=.55+.45*Math.min(1,Math.log((N+1)/(n+1))/Math.log(N+1))}}
  run(q,l,kind){this.weigh(q,l);const R=[];for(const e of this.E){if(e.r.l!==l||(kind&&e.r.c!==kind))continue;const x=this.score(e,q);if(x.s>0)R.push({e,...x})}
    const top=Math.max(0,...R.map(x=>x.ok));const all=R.filter(x=>x.ok===top).sort((a,b)=>b.s-a.s||a.e.r.t.localeCompare(b.e.r.t));return{list:all,complete:top===q.terms.length}}
  static dist(a,b,max){if(Math.abs(a.length-b.length)>max)return max+1;let p2=[],p1=Array.from({length:b.length+1},(_,i)=>i);for(let i=1;i<=a.length;i++){const c=[i];let m=i;for(let j=1;j<=b.length;j++){let v=Math.min(p1[j]+1,c[j-1]+1,p1[j-1]+(a[i-1]===b[j-1]?0:1));if(i>1&&j>1&&a[i-1]===b[j-2]&&a[i-2]===b[j-1])v=Math.min(v,p2[j-2]+1);c[j]=v;m=Math.min(m,v)}if(m>max)return max+1;p2=p1;p1=c}return p1[b.length]}
  fix(q,l){let changed=false;const v=this.voc[l]||new Map();const T=q.terms.map(t=>{if(t.length<4||/\d/.test(t)||this.known(t,l))return t;const max=t.length<7?1:2;let best=null,bd=max+1,bn=-1;for(const [w,n] of v){if(w.length<4||/\d/.test(w))continue;const d=Engine.dist(t,w,Math.min(max,bd));if(d<bd||(d===bd&&d<=max&&n>bn)){best=w;bd=d;bn=n}}if(best&&bd<=max){changed=true;return best}return t});return changed?{...this.parse(T.join(' ')),show:T.map(t=>this.raw[l+t]||t).join(' ')}:null}
  /* the answer to a question, in the language of the page first */
  ask(query,l,kind){const q=this.parse(query);if(!q.terms.length)return null;let r=this.run(q,l,kind),fixed=null;const o=l==='fr'?'en':'fr';
    const weak=r.complete&&r.list.length<3&&r.list[0].s<2.2;if(!r.complete||weak){const f=this.fix(q,l);if(f){const r2=this.run(f,l,kind);if(weak){if(r2.complete&&r2.list.length&&r2.list[0].s>15){r=r2;fixed=f}}else if(r2.list.length&&(r2.complete||!r.list.length)){const other=this.run(this.parse(query),o,kind);if(r.list.length||!(other.complete&&other.list.length&&other.list[0].s>12&&!r2.complete)){r=r2;fixed=f}}}}
    return{q:fixed||q,fixed,local:r.list,complete:r.complete,other:this.run(this.parse(query),o,kind)}}
}
if(typeof module!=='undefined'&&module.exports){module.exports={Engine,prep,toks};return}
globalThis.SiteSearch=Engine;
/* ------------------------------------------------------------------ the page */
const form=document.querySelector('.site-search-page'),input=form?.querySelector('input'),status=document.getElementById('search-status'),list=document.getElementById('search-results');
if(!form||!input||!list||!status)return;
const L=document.documentElement.lang==='fr'?'fr':'en',fr=L==='fr',T=(a,b)=>fr?a:b,V=new URL(document.currentScript.src).search,STEP=12;
const KIND={tool:T('Outils et simulateurs','Tools and simulators'),course:T('Cours','Courses'),research:T('Recherche','Research'),news:T('Actualités','News'),code:T('Méthodes & codes','Codes & methods'),resource:T('Données et ressources','Data and resources'),profile:T('Parcours et contact','Background and contact')};
const el=(t,a={},...k)=>{const n=document.createElement(t);for(const [x,y] of Object.entries(a)){if(x==='on')n.addEventListener('click',y);else if(x==='text')n.textContent=y;else n.setAttribute(x,y)}n.append(...k);return n};
const P=new URLSearchParams(location.search);input.value=P.get('q')||'';let kind=KIND[P.get('type')]?P.get('type'):'',both=P.get('languages')==='all',shown=STEP,engine=null,failed=false;
const kinds=el('div',{class:'sr-kinds',role:'group','aria-label':T('Type de page','Page type')});form.append(kinds);
const tries=el('p',{class:'sr-try'},el('span',{text:T('Essayez : ','Try: ')}));
for(const q of T(['prévision solaire','persistance','NICE','FrugalCast','khi-deux','loi normale','EQD2','thyroïde','données FAIR','code MATLAB'],['solar forecasting','persistence','NICE','FrugalCast','chi-square','normal distribution','EQD2','thyroid','FAIR data','MATLAB code']))tries.append(el('button',{type:'button',text:q,on(){input.value=q;kind='';go()}}));
form.after(tries);
const box=el('div',{});list.after(box);
const names=q=>q.terms;
function mark(node,text,terms){const parts=text.split(/([\p{L}\p{N}]+)/u);for(const w of parts){const s=w&&/[\p{L}\p{N}]/u.test(w)?toks(w):[];if(s.length&&terms.some(t=>s.some(x=>x===t||(t.length>2&&x.startsWith(t)))))node.append(el('mark',{text:w}));else node.append(w)}}
function snippet(e,terms){const t=e.txt||'';let best=e.r.d,score=-1;if(terms.some(x=>e.D.includes(x)))return e.r.d;if(!t)return best;
  for(const x of t.split(/(?<=[.!?…])\s+/)){if(x.length<30)continue;const s=new Set(toks(x));let n=0;for(const q of terms)if(s.has(q))n+=2;else for(const w of s)if(q.length>3&&w.startsWith(q)){n+=1;break}if(n>score){score=n;best=x}if(n>=terms.length*2)break}
  return score>0?(best.length>260?best.slice(0,best.lastIndexOf(' ',250))+'…':best):e.r.d}
const date=d=>new Intl.DateTimeFormat(fr?'fr-FR':'en-GB',{day:'numeric',month:'long',year:'numeric',timeZone:'UTC'}).format(new Date(d+'T00:00:00Z'));
function card(e,terms){const h=el('h3'),p=el('p');mark(h,e.r.t,terms);mark(p,snippet(e,terms),terms);const m=[KIND[e.r.c]];if(e.r.x)m.push(date(e.r.x));if(e.r.l!==L)m.unshift(e.r.l==='fr'?'En français':'In English');if(/^https:\/\/frugalcast/.test(e.r.u))m.push(T('application en ligne','online application'));
  return el('li',{lang:e.r.l},el('a',{class:'sr',href:e.r.u},el('img',{src:'/assets/mini/'+(e.r.i||'found')+'.svg',alt:'',width:104,height:59,loading:'lazy'}),el('div',{},h,el('small',{text:m.join(' · ')}),p)))}
function sync(){const u=new URL(location.href);for(const [k,v] of [['q',input.value.trim()],['type',kind],['languages',both?'all':'']])v?u.searchParams.set(k,v):u.searchParams.delete(k);history.replaceState({},'',u)}
function go(){shown=STEP;render();sync()}
function render(){list.replaceChildren();box.replaceChildren();kinds.replaceChildren();status.replaceChildren();const Q=input.value.trim();tries.hidden=!!Q;document.documentElement.classList.toggle('sr-on',!!Q);
  if(failed){status.textContent=T('La recherche est indisponible pour le moment. Le menu et la vue d’ensemble donnent accès à toutes les pages.','Search is unavailable for the moment. The menu and the overview lead to every page.');return}
  if(!Q){status.textContent=T('Écrivez un mot, ou choisissez un exemple.','Type a word, or choose an example.');return}
  if(!engine){status.textContent=T('Recherche…','Searching…');return}
  const A=engine.ask(Q,L,'');if(!A){status.textContent=T('Écrivez un mot, ou choisissez un exemple.','Type a word, or choose an example.');return}
  const count={};for(const x of A.local)count[x.e.r.c]=(count[x.e.r.c]||0)+1;if(kind&&!count[kind])kind='';
  const button=(k,t,n)=>el('button',{type:'button','aria-pressed':String(kind===k),on(){kind=k;go()}},t,el('b',{text:n}));
  if(A.local.length>1){kinds.append(button('',T('Tout','All'),A.local.length));for(const k of Object.keys(KIND))if(count[k])kinds.append(button(k,KIND[k],count[k]))}
  const R=A.local.filter(x=>!kind||x.e.r.c===kind),O=A.other.complete||!R.length?A.other.list.filter(x=>x.s>6):[];
  if(!R.length&&!O.length){if(!engine.full){status.textContent=T('Recherche…','Searching…');return}
    status.textContent=T(`Aucune page ne contient « ${Q} ».`,`No page contains “${Q}”.`);box.append(el('div',{class:'sr-help'},el('p',{text:T('Essayez un mot plus court ou plus courant, ou passez par une de ces pages :','Try a shorter or more common word, or start from one of these pages:')}),el('ul',{},...T([['/fr/vue-d-ensemble/','Le site en un coup d’œil'],['/fr/outils/','Tous les outils'],['/fr/enseignement/','Tous les cours'],['/fr/lexique/','Lexique'],['/fr/collaborer/','Poser une question']],[['/overview/','The site at a glance'],['/tools/','All tools'],['/teaching/','All courses'],['/glossary/','Glossary'],['/collaborate/','Ask a question']]).map(([u,t])=>el('li',{},el('a',{href:u,text:t}))))));tries.hidden=false;return}
  const n=R.length;
  if(A.fixed&&n)status.append(T('Résultats pour « ','Results for “'),el('strong',{text:A.fixed.show}),T(' » (vous avez écrit « ','” (you typed “')+Q+T(' »). ','”). '));
  else if(!A.complete&&n)status.append(T('Aucune page ne contient tous ces mots ; voici les plus proches. ','No page contains all these words; here are the closest. '));
  if(n)status.append(T(`${n} page${n>1?'s':''} en français.`,`${n} page${n>1?'s':''} in English.`)+' ');else status.append(T('Pas de page en français sur ce mot, mais en anglais oui.','No page in English on this word, but there are in French.')+' ');
  for(const x of R.slice(0,shown))list.append(card(x.e,A.q.terms));
  if(n>shown)box.append(el('p',{class:'sr-end'},el('button',{type:'button',class:'sr-more',text:T(`Afficher la suite (${n-shown})`,`Show more (${n-shown})`),on(){shown+=STEP;render()}})));
  if(O.length){const k=n?(both?30:Math.min(3,O.length)):30,q=engine.parse(Q).terms;const ul=el('ol',{class:'search-results'});for(const x of O.slice(0,k))ul.append(card(x.e,q));box.append(el('h2',{class:'sr-lang',text:n?T('Aussi en anglais','Also in French'):T('En anglais','In French')}),ul);if(O.length>k)box.append(el('p',{class:'sr-end'},el('button',{type:'button',class:'sr-more',text:T(`Toutes les pages en anglais (${O.length})`,`All pages in French (${O.length})`),on(){both=true;render();sync()}})))}}
fetch('/assets/search-index.json'+V).then(r=>{if(!r.ok)throw Error();return r.json()}).then(x=>{engine=new Engine(x);render();return fetch('/assets/search-text.json'+V)}).then(r=>r.ok?r.json():null).then(t=>{if(t){engine.E.forEach((e,i)=>e.txt=t[i]);engine.addText(t);render()}}).catch(()=>{if(!engine){failed=true;render()}});
form.addEventListener('submit',e=>{e.preventDefault();go()});let timer;input.addEventListener('input',()=>{clearTimeout(timer);timer=setTimeout(()=>{shown=STEP;both=false;render()},120)});input.addEventListener('change',sync);
render();
})();
