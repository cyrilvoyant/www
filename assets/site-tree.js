(()=>{
const tree=document.getElementById('site-tree'),trigger=document.querySelector('.site-tree-trigger'),backdrop=document.querySelector('.site-tree-backdrop'),close=tree?.querySelector('.tree-close');
if(!tree||!trigger)return;
function setOpen(open){tree.classList.toggle('is-open',open);trigger.setAttribute('aria-expanded',String(open));document.body.classList.toggle('site-tree-open',open);if(backdrop)backdrop.hidden=!open;if(open)setTimeout(()=>close?.focus(),60);else trigger.focus()}
// Wide screen: the menu is a column, open by default; the reader can close it and the choice is kept.
const wide=()=>matchMedia('(min-width:760px)').matches,root=document.documentElement;
const state=()=>trigger.setAttribute('aria-expanded',String(wide()?!root.classList.contains('menu-off'):tree.classList.contains('is-open')));
function setColumn(on){root.classList.toggle('menu-off',!on);try{on?localStorage.removeItem('menu'):localStorage.setItem('menu','off')}catch(e){}state();(on?close:trigger)?.focus({preventScroll:true});dispatchEvent(new Event('resize'))}
trigger.addEventListener('click',()=>wide()?setColumn(true):setOpen(!tree.classList.contains('is-open')));close?.addEventListener('click',()=>wide()?setColumn(false):setOpen(false));backdrop?.addEventListener('click',()=>setOpen(false));state();addEventListener('resize',state,{passive:true});
// One section open at a time (attribute name of <details>; done here for older browsers), and the title just clicked stays in view.
const keep=()=>{try{sessionStorage.setItem('menuTop',tree.scrollTop)}catch(e){}};
tree.addEventListener('toggle',e=>{const d=e.target;if(d.open){for(const o of d.parentElement.parentElement.children){const x=o.querySelector(':scope>details');if(x&&x!==d&&x.open)x.open=false}const a=d.firstElementChild.getBoundingClientRect(),b=tree.getBoundingClientRect(),h=tree.querySelector('.site-tree-head'),t=b.top+(h?h.offsetHeight:0);if(a.top<t)tree.scrollTop-=t-a.top+6;else if(a.bottom>b.bottom)tree.scrollTop+=a.bottom-b.bottom+6}keep()},true);addEventListener('pagehide',keep);tree.addEventListener('click',keep);
document.addEventListener('keydown',e=>{if(!tree.classList.contains('is-open'))return;if(e.key==='Escape'){setOpen(false);return}
if(e.key!=='Tab')return;const items=[...tree.querySelectorAll('a[href],button,summary')].filter(x=>x.checkVisibility?x.checkVisibility():x.offsetParent!==null);if(!items.length)return;const first=items[0],last=items[items.length-1],cur=document.activeElement;
if(!tree.contains(cur)){e.preventDefault();first.focus()}else if(e.shiftKey&&cur===first){e.preventDefault();last.focus()}else if(!e.shiftKey&&cur===last){e.preventDefault();first.focus()}});
tree.querySelectorAll('a').forEach(a=>a.addEventListener('click',()=>{if(matchMedia('(max-width:759px)').matches)setOpen(false)}));
trigger.addEventListener('click',()=>{const cur=tree.querySelector('[aria-current=page]');if(cur)setTimeout(()=>cur.scrollIntoView({block:'center'}),80)});
const tfr=(document.documentElement.lang||'').startsWith('fr');
const sf=document.querySelector('.xs-bar .site-search');if(sf&&!tree.querySelector('.site-search')){const c=sf.cloneNode(true);c.querySelectorAll('[id]').forEach(e=>e.removeAttribute('id'));c.querySelectorAll('label').forEach(e=>e.remove());c.querySelector('input')?.setAttribute('aria-label',tfr?'Rechercher sur le site':'Search the site');tree.querySelector('nav')?.prepend(c)}
const xs=document.querySelector('.xs-bar');const here=xs&&xs.querySelector('.xs-here');const scroller=xs&&xs.querySelector('.xs-in');if(here&&scroller&&scroller.scrollWidth>scroller.clientWidth)scroller.scrollLeft=Math.max(0,here.offsetLeft-90);
const setH=()=>{if(xs)document.documentElement.style.setProperty('--xs-h',getComputedStyle(xs).position==='sticky'?xs.offsetHeight+'px':'0px')};setH();addEventListener('resize',setH,{passive:true});
const maincol=tree.parentElement.querySelector('.site-maincol');if(!maincol)return;
const ownLanguage=(document.documentElement.lang||'en').startsWith('fr')?'fr':'en';
const requestedLanguage=new URLSearchParams(location.search).get('reading');
const readingLanguage=['en','fr'].includes(requestedLanguage)?requestedLanguage:ownLanguage;
if(new URLSearchParams(location.search).has('reading')){const clean=new URL(location.href);clean.searchParams.delete('reading');history.replaceState(history.state,'',clean.pathname+clean.search+clean.hash)}
const fr=readingLanguage==='fr';
const T=fr?{menu:'Menu',up:'Niveau supérieur',prev:'Page précédente',next:'Page suivante',nextw:'Suivant',start:'Commencer'}:{menu:'Menu',up:'Up one level',prev:'Previous page',next:'Next page',nextw:'Next',start:'Start'};
// The generator has already selected one destination per language and built
// a single, reciprocal sequence. The top bar and static footer share it.
const label=a=>a.textContent.replace(/^[^\p{L}\p{N}]+/u,'').trim();
const cur=tree.querySelector('.site-tree-list a[aria-current=page]');
let contexts={};try{contexts=JSON.parse(cur?.dataset.navContexts||'{}')}catch{}
const data=contexts[readingLanguage]||contexts[ownLanguage]||{};
const make=kind=>{const key=kind.toLowerCase(),href=data[key],title=data[key+'_label'];if(!href)return null;const a=document.createElement('a');a.href=href;a.hreflang=data[key+'_lang']||readingLanguage;a.textContent=title||href;return a};
let prev=make('Prev'),next=make('Next'),up=make('Up');
const n=Number(data.index),count=Number(data.count);
const pos=n>0&&count>1?n+' / '+count:'';
const isHome=cur&&cur.closest('.tree-home');
// Keep crawlable and copied links clean. A language context crosses domains
// only during a normal click, then is removed from the destination address.
document.addEventListener('click',event=>{
 const a=event.target.closest('.reading-bar a,.site-page-steps:not(.tree-hash-steps) a');
 if(!a||event.defaultPrevented||event.button!==0||event.ctrlKey||event.metaKey||event.shiftKey||event.altKey||a.target==='_blank')return;
 const key=a.classList.contains('rb-up')?'up':a.classList.contains('rb-prev')||a.classList.contains('previous')?'prev':a.classList.contains('rb-next')||a.classList.contains('next')?'next':null;
 if(key&&data[key+'_lang']&&data[key+'_lang']!==readingLanguage){
  event.preventDefault();const destination=new URL(a.href);destination.searchParams.set('reading',readingLanguage);location.assign(destination.href);
 }
});

const bar=document.createElement('nav');bar.className='reading-bar';bar.setAttribute('aria-label',fr?'Parcours de lecture':'Reading path');
const link=(a,cls,before,word,after,aria,rel)=>{const e=document.createElement('a');e.href=a.href;e.className=cls;const t=label(a);e.title=aria+(fr?' : ':': ')+t;e.setAttribute('aria-label',aria+(fr?' : ':': ')+t);if(rel)e.rel=rel;e.innerHTML=(before?'<span aria-hidden="true">'+before+'</span>':'')+'<span class="rb-title"></span>'+(word?'<span class="rb-word">'+word+'</span>':'')+(after?'<span aria-hidden="true">'+after+'</span>':'');e.querySelector('.rb-title').textContent=t;return e};
trigger.lastElementChild&&(trigger.lastElementChild.textContent=T.menu);bar.appendChild(trigger);
if(up&&!document.querySelector('.crumbs,.xs-crumbs,main.home'))bar.appendChild(link(up,'rb-up','↑','','',T.up));
const gap=document.createElement('span');gap.className='rb-gap';bar.appendChild(gap);
if(prev)bar.appendChild(link(prev,'rb-prev','←','','',T.prev,'prev'));
if(pos){const s=document.createElement('span');s.className='rb-pos';s.textContent=pos;bar.appendChild(s)}
if(next)bar.appendChild(link(next,'rb-next','',isHome?T.start:T.nextw,'→',T.next,'next'));
const prog=document.createElement('span');prog.className='reading-progress';prog.setAttribute('aria-hidden','true');prog.innerHTML='<i></i>';bar.appendChild(prog);
maincol.insertBefore(bar,maincol.firstChild);
const main=maincol.querySelector('main');
if(main&&(prev||next)&&!isHome){const nav=document.querySelector('.site-page-steps:not(.tree-hash-steps)')||document.createElement('nav');nav.replaceChildren();nav.className='site-page-steps';nav.setAttribute('aria-label',T.prev+' / '+T.next);
 const step=(a,cls,txt)=>{if(!a)return document.createElement('span');const e=document.createElement('a');e.className='page-step '+cls;e.href=a.href;e.innerHTML='<span></span><strong></strong>';e.firstChild.textContent=txt;e.lastChild.textContent=label(a);return e};
 nav.append(step(prev,'previous','← '+T.prev),step(next,'next',T.next+' →'));main.after(nav)}
const fill=prog.firstChild;let tick=false;const paint=()=>{tick=false;const h=document.documentElement.scrollHeight-innerHeight;fill.style.transform='scaleX('+(h>40?Math.min(1,scrollY/h):0)+')'};
addEventListener('scroll',()=>{if(!tick){tick=true;requestAnimationFrame(paint)}},{passive:true});paint();
})();