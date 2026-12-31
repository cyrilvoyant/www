/* Test bench for probabilistic scores: one forecast, its uncertainty, linked charts. No dependency, nothing sent.
   The calculation functions come from Codex's scores.js (27 Dec 2026), checked against numerical integration. */
(function(){
'use strict';
const abs=Math.abs,sqrt=Math.sqrt,sum=a=>a.reduce((x,y)=>x+y,0),mean=a=>sum(a)/a.length,clamp=(v,a,b)=>Math.max(a,Math.min(b,v));
/* ------------------------------------------------------------------ calculation */
const rootPi=sqrt(Math.PI),pdf=z=>Math.exp(-z*z/2)/sqrt(2*Math.PI);
function Phi(z){
 if(z<=-8.3)return 0;if(z>=8.3)return 1;
 const x=abs(z);let a=x,t=x;for(let i=3;i<320;i+=2){t*=x*x/i;const n=a+t;if(n===a)break;a=n}
 const low=Math.max(0,.5-a*pdf(x));return z<0?low:1-low;
}
const memo=new Map();
function norm(p){if(memo.has(p))return memo.get(p);let l=-9,r=9;for(let i=0;i<55;i++){const x=(l+r)/2;if(Phi(x)<p)l=x;else r=x}const v=(l+r)/2;memo.set(p,v);return v}
const gap=(d,s)=>s===0?abs(d):d*(2*Phi(d/s)-1)+2*s*pdf(d/s);
const crps=(d,s)=>gap(d,s)-s/rootPi;                                                        // one reading, normal forecast: d = centre - reading
const TAB=(()=>{const t=new Float64Array(8402);for(let i=0;i<8402;i++){const z=i/1000;t[i]=z*(2*Phi(z)-1)+2*pdf(z)-1/rootPi}return t})();
const quick=(d,s)=>{const z=abs(d)/s;if(!(z<8.4))return abs(d)-s/rootPi;const u=z*1000,i=u|0;return s*(TAB[i]+(u-i)*(TAB[i+1]-TAB[i]))};   // same value to 1e-7 of the spread
const distance=(a,s,b,t)=>Math.max(0,gap(a-b,Math.hypot(s,t))-(s+t)/rootPi);                // two normal forecasts: integral of (F-G)^2
function leftArea(z){if(z<-8.3)return 0;const p=Phi(z);return Math.max(0,z*p*p+2*p*pdf(z)-Phi(Math.SQRT2*z)/rootPi)}
function running(c,s,y,end){                                                                // yellow area up to a value
 const total=crps(c-y,s);if(!s)return clamp(end-Math.min(c,y),0,total);
 const z=(end-c)/s;return clamp(end<=y?s*leftArea(z):total-s*leftArea(-z),0,total);
}
const lowGap=z=>z<-8.3?0:z*Phi(z)+pdf(z);
function runningGap(c,s,y,end){                                                             // same area without the square
 const total=gap(c-y,s);if(!s)return clamp(end-Math.min(c,y),0,total);
 const z=(end-c)/s;return clamp(end<=y?s*lowGap(z):total-s*lowGap(-z),0,total);
}
function sliced(d,s,m){let l=0;for(let i=1;i<=m;i++){const p=i/(m+1),u=-d-s*norm(p);l+=u*(p-(u<0?1:0))}return l*2/m}
const side=(c,h,y)=>y<c-h?-1:y>c+h?1:0;                                                       // one rule for the band everywhere (numbers, chart, CSV): both limits included
function scores(D,b,s,level,fast){                                                          // no spread: no band, so picp and nmil are NaN; nmil also needs a positive mean reading
 const h=norm(.5+level/200)*s,n=D.Y.length,my=mean(D.Y),e=D.X.map((x,i)=>x+b-D.Y[i]);let below=0,above=0;
 D.X.forEach((x,i)=>{const k=side(x+b,h,D.Y[i]);if(k<0)below++;else if(k>0)above++});
 return{h,n,below,above,inside:n-below-above,bias:mean(e),crps:mean(e.map(fast&&n>2000?v=>quick(v,s):v=>crps(v,s))),mae:mean(e.map(abs)),rmse:sqrt(mean(e.map(v=>v*v))),picp:s?100*(n-below-above)/n:NaN,mil:2*h,nmil:s&&my>0?2*h/my:NaN};
}
const meanCrps=(D,b,s)=>{let t=0;for(let i=0;i<D.Y.length;i++)t+=quick(D.X[i]+b-D.Y[i],s);return t/D.Y.length};
function pit(D,b,s){const k=Array(10).fill(0);D.Y.forEach((y,i)=>{const d=y-D.X[i]-b,p=s?Phi(d/s):d>=0?1:0;k[Math.min(9,Math.floor(10*p))]++});return k}
function golden(f,a,b,n=34){const g=.6180339887;let c=b-g*(b-a),d=a+g*(b-a),fc=f(c),fd=f(d);while(n--){if(fc<fd){b=d;d=c;fd=fc;c=b-g*(b-a);fc=f(c)}else{a=c;c=d;fc=fd;d=a+g*(b-a);fd=f(d)}}return(a+b)/2}
function best(D){const R=D.R;let b=0,s=R;for(let k=0;k<5;k++){b=golden(v=>meanCrps(D,v,s),-3*R,3*R);s=golden(v=>meanCrps(D,b,v),0,4*R)}return{b,s}}
/* ------------------------------------------------------------------ data: ten days when the noon forecast was 500, made up so that everything can be checked by hand */
const DEMO={X:Array(10).fill(500),Y:[505,450,560,470,495,600,460,525,425,510],R:50,unit:'W/m²',step:1,demo:true,start:1,src:[1,2,3,4,5,6,7,8,9,10]};   // errors 5 50 60 30 5 100 40 25 75 10: MAE 40, RMSE 50, mean reading 500
const nice=v=>{const p=Math.pow(10,Math.floor(Math.log10(v))),k=v/p;return(k<1.5?1:k<3.5?2:k<7.5?5:10)*p};
const MOST=20000,NUM=/^[+-]?(\d{1,3}([ \u00a0\u2009\u202f]\d{3})+|\d+)?([.,]\d*)?(e[+-]?\d+)?$/i;
function val(t){                                                                            // spaces only between groups of three digits, decimal point or comma
 t=t.trim().replace(/^"(.*)"$/,'$1').trim().replace(/^\u2212/,'-');
 return NUM.test(t)&&/^[+-]?[.,]?\d/.test(t)?parseFloat(t.replace(/[ \u00a0\u2009\u202f]/g,'').replace(',','.')):NaN;
}
const esc=t=>t.replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
const bare=t=>t.trim().replace(/^"(.*)"$/,'$1').trim(),LETTER=/[a-z\u00e0-\u00ff\u0370-\u03ff]/i,NONE=/^(?:na|n\/a|nan|null|none|inf|infinity|undefined|-+)?$/i;   // NONE: ways to write that there is no value
const isTitle=t=>{t=bare(t);return isNaN(val(t))&&!NONE.test(t)&&!/^[+\-\u2212]?[.,]?\d|^#\S*[!?/]/.test(t)};   // a word: not a missing value, not a damaged number (12x), not a spreadsheet error (#N/A)
const isFor=/pr[ée]v|forecast|predict|\bfc\b/i;
/* Two columns, reading then forecast as in the NICE calculator (or the other way round when the titles say so), one separator for the whole file.
   Returns the pairs with their row numbers, the row of titles if there is one and the rows left out, or {error,row,...}. */
function read(txt){
 const rows=txt.replace(/^\ufeff/,'').split(/\r\n|\r|\n/).map((t,i)=>[i+1,t]).filter(q=>q[1].trim());
 if(!rows.length)return{error:'few',n:0,bad:[]};
 const any=(q,L)=>L.some(l=>q.test(l[1]));let cut,sep;
 if(any(/\t/,rows)){sep='\t';cut=t=>t.split('\t')}else if(any(/;/,rows)){sep=';';cut=t=>t.split(';')}
 const words=t=>t.split(sep||/[,\s]+/).map(v=>v.trim()).filter(Boolean),head=LETTER.test(rows[0][1])&&words(rows[0][1]).every(isTitle);
 const body=head?rows.slice(1):rows;
 if(body.length>MOST)return{error:'many',n:body.length};
 if(!cut){
  const inner=body.some(l=>/[^\s,]\s+[^\s,]/.test(l[1].trim())),comma=any(/,/,body);
  if(comma&&!inner){                                                                        // 450.5,400.2 is clear; 450,400 may also be one decimal number
   if(!any(/\./,body)&&!any(/,\s/,body)&&!(head&&rows[0][1].includes(',')))return{error:'comma',row:body[0][0],text:body[0][1].trim()};
   sep=',';cut=t=>t.split(',');
  }else{sep=' ';cut=t=>t.trim().split(/\s+/);
   for(const[n,t]of body){const q=cut(t);if(q.length===2&&/^[+-]?\d{1,3}$/.test(q[0])&&/^\d{3},\d+$/.test(q[1]))return{error:'space',row:n,text:t.trim()}}}
 }
 const C=[];for(const[n,t]of body)for(const v of cut(t))if(v.includes(',')&&!isNaN(val(v)))C.push([n,v.trim()]);
 if(C.length&&C.every(q=>/^"?[+-\u2212]?[1-9]\d{0,2},\d{3}"?$/.test(q[1])))return{error:'thousand',row:C[0][0],text:C[0][1]};   // 1,234: decimal comma or thousands?
 const X=[],Y=[],src=[],bad=[],col=head?cut(rows[0][1]):[],swap=col.length===2&&isFor.test(col[0])&&!isFor.test(col[1]),fc=swap?0:1;   // fc: column of the forecast
 for(const[n,t]of body){const q=cut(t);if(q.length!==2){bad.push([n,'columns',q.length]);continue}
  const v=q.map(val);if(q.some(u=>NONE.test(bare(u))))bad.push([n,'missing']);else if(v.some(isNaN))bad.push([n,'number',q[isNaN(v[0])?0:1].trim()]);else if(v.some(u=>!(abs(u)<=1e12)))bad.push([n,'large']);
  else{X.push(v[fc]);Y.push(v[1-fc]);src.push(n)}}
 if(X.length<10)return{error:'few',n:X.length,bad};
 const R=sqrt(mean(X.map((x,i)=>(x-Y[i])**2)))||1;
 return{X,Y,src,bad,swap,titles:head?rows[0][0]:0,skipped:bad.length,R,step:nice(R/50),demo:false,start:0};
}
const parse=t=>{const q=read(t);return q.error?null:q};
/* ------------------------------------------------------------------ charts (text at its real size on every screen) */
function charts(fr,D,S,Z){
 const L=(a,b)=>fr?a:b,big=D.top||(D.top=D.X.concat(D.Y).reduce((m,v)=>Math.max(m,abs(v)),0)),p3=big>=1e6||D.R>=1e4?3*Math.floor((Math.log10(Math.max(big,1e4))-1)/3):D.R<.02?3*Math.floor((Math.log10(D.R)+.3)/3):0,mul=10**p3,R0=D.R/mul,U=(p3?' × 10'+String(p3).replace('-','⁻').replace(/\d/g,q=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[q]):'')+(D.unit?'\u00a0'+D.unit:''),dec=R0>=1e3?0:R0>=20?1:R0>=2?2:R0>=.2?3:4;
 const f=(n,d=1)=>{let t=(abs(n)<.5*10**-d?0:n).toFixed(d).replace('-','−');const[i,q]=t.split('.');t=i.replace(/\B(?=(\d{3})+(?!\d))/g,fr?'\u202f':',')+(q?(fr?',':'.')+q:'');return t};
 const g=n=>f(n/mul,D.step/mul>=1?0:dec-1),k=n=>f(n/mul,dec),pc=fr?'\u00a0%':'%';
 const my=mean(D.Y),nd=clamp(1-Math.floor(Math.log10(Math.min(...[Z.mae,Z.crps,Z.rmse].filter(v=>v>0),1e99)/my)+1e-9),2,5),two=v=>f(v,v>0&&nd>=0?nd:2);   // values without unit: same number of decimals, two digits at least for the smallest
 const un=U.trim()?' ('+esc(U.trim())+')':'',c=D.X[S.i]+S.b,s=S.s,y0=D.Y[S.i],err=abs(c-y0),one=crps(c-y0,s);
 const tk=(v,st)=>f(v/mul,Math.max(0,-Math.floor(Math.log10(st/mul)+1e-9)));
 const T=(x,y,t,a='middle',cl='')=>`<text x="${x.toFixed(1)}" y="${y.toFixed(1)}" text-anchor="${a}"${cl?` class="${cl}"`:''}>${t}</text>`;
 const ln=(x,y,X,Y,cl='g')=>`<path class="${cl}" d="M${x.toFixed(1)} ${y.toFixed(1)}L${X.toFixed(1)} ${Y.toFixed(1)}"/>`;
 const P=(p,cl,z)=>`<path class="${cl}" d="M${p.map(q=>q[0].toFixed(1)+' '+q[1].toFixed(1)).join('L')}${z?'Z':''}"/>`;
 const O=(x,y,r,cl)=>`<circle class="${cl}" cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${r}"/>`;
 const X=(x,y,r,cl)=>`<path class="${cl}" d="M${(x-r).toFixed(1)} ${(y-r).toFixed(1)}L${(x+r).toFixed(1)} ${(y+r).toFixed(1)}M${(x-r).toFixed(1)} ${(y+r).toFixed(1)}L${(x+r).toFixed(1)} ${(y-r).toFixed(1)}"/>`;
 const B=(x,y,w,h,cl,r=2)=>`<rect class="${cl}" x="${x.toFixed(1)}" y="${y.toFixed(1)}" width="${Math.max(0,w).toFixed(1)}" height="${Math.max(0,h).toFixed(1)}" rx="${r}"/>`;
 const svg=(w,h,b,alt)=>`<svg role="img" aria-label="${alt}" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}">${b}</svg>`;
 const half=Math.max(4*D.R,1.25*abs(D.X[S.i]-y0)),lo=D.X[S.i]-half,hi=D.X[S.i]+half;
 const steps=(a,b,st)=>{const r=[],j=Math.ceil(a/st-1e-9);for(let q=0;q<14&&(j+q)*st<=b+1e-9*st;q++)r.push((j+q)*st||0);return r};
 const wide=(r,st)=>6.9*Math.max(1,...r.map(v=>tk(v,st).length));
 const ticks=w=>{let st=nice((hi-lo)/(w<420?3:5)),r=steps(lo,hi,st);for(let q=0;q<5&&r.length>1&&st/(hi-lo)*(w-60)<wide(r,st)+9;q++){const u=nice(2.1*st),t=steps(lo,hi,u);if(!t.length)break;st=u;r=t}r.t=v=>tk(v,st);return r};   // fewer marks when the labels are long
 const upTo=w=>w<250?L('Chances d’être en dessous','Chance of being below'):L('Chances d’être en dessous de cette valeur','Chance of being below this value');
 const grid=n=>Array.from({length:n},(_,i)=>lo+(hi-lo)*i/(n-1)),dense=(n,...Q)=>{let v=grid(n);for(const[q,u]of Q)if(u&&u<(hi-lo)/30)v=v.concat(Array.from({length:25},(_,i)=>q+u*(i-12)*.3).filter(p=>p>lo&&p<hi));return v.sort((a,b)=>a-b)};   // dense: more points around a steep slope
 const o={dom:[lo,hi],f,g,k,U,pc,two,my,F:u=>s?Phi((u-c)/s):+(u>=c)},l0=44,r0=w=>w-12;                 // margins shared by the two cards of the hour
 // steps 1 and 2: one row per reading, one horizontal axis. Same forecast every day: real values on the axis; otherwise the gap to the forecast
 const same=D.same===undefined?(D.same=D.X.every(v=>v===D.X[0])):D.same,x00=same?D.X[0]:0,at0=x00+S.b;
 o.rows=w=>{const n=D.Y.length,m=Math.min(n,10),a=n>10?clamp(S.i-5,0,n-10):0,idx=Array.from({length:m},(_,j)=>a+j),V=idx.map(i=>same?D.Y[i]:D.Y[i]-D.X[i]),far=Math.max(4*D.R,1.14*Math.max(...V.map(v=>abs(v-x00)))),A=x00-far,Z1=x00+far,slim=w<430,l=slim?26:62,r=w-(slim?10:16),x=v=>l+(r-l)*(v-A)/(Z1-A);
  let st=nice(2*far/(slim?4:7)),R=steps(A,Z1,st);const lab=v=>(same||v<=0?'':'+')+tk(v,st);while(R.length>2&&st/(2*far)*(r-l)<7.2*Math.max(...R.map(v=>lab(v).length))+10){st*=2;R=steps(A,Z1,st)}
  return{a,m,idx,V,A,Z:Z1,slim,l,r,x,rh:slim?20:21,R,lab}};
 const name=(i,slim)=>D.demo?(slim?i+1:L('jour ','day ')+(i+1)):slim?D.src[i]:L('ligne ','row ')+D.src[i];
 const axis=(q,y,h)=>q.R.map(v=>ln(q.x(v),y,q.x(v),y+4,'ax')+T(clamp(q.x(v),q.l+8,q.r-10),y+18,q.lab(v))).join('')+ln(q.l,y,q.r,y,'ax');
 const head1=(xc,l,r)=>{const t=L('prévision ','forecast ')+(same?g(at0)+U:S.b?(S.b>0?'+':'')+g(S.b)+U:''),w1=3.8*t.replace(/<[^>]+>/g,'').length;return T(clamp(xc,Math.max(l-40,2)+w1,r-w1),13,t,'middle','tf')};
 // step 1: the length of each error; the two means are lengths too
 o.val=(w,h)=>{
  const q=o.rows(w),{x,rh,l,r}=q,top=30,base=top+rh*q.m,xc=x(at0),e=q.V.map(v=>v-at0),big=Math.max(...e.map(abs)),k1=(r-l)/(q.Z-q.A);let b='',nums='',seen=false;
  q.idx.forEach((i,j)=>{const y=top+rh*(j+.5),xx=x(q.V[j]),top1=!seen&&abs(e[j])===big&&big>0;seen=seen||top1;b+=ln(l,y,r,y,'g')+T(l-8,y+4,name(i,q.slim),'end',i===S.i?'tb':'')+B(Math.min(xc,xx),y-4,abs(xx-xc),8,top1?'q1':'b0',1)+O(xx,y,5,'md');
   const t=(e[j]>0?'+':'')+g(e[j]),wt=7.2*t.length,right=e[j]>=0?xx+10+wt<r+8:xx-10-wt<l;nums+=T(right?xx+10:xx-10,y+4,t,right?'start':'end',top1?'k':'hl')});
  b+=ln(xc,top-4,xc,base+56,'fc')+O(xc,top-4,6,'hd');
  b+=head1(xc,l,r);
  const mean1=(yy,n,v,cl)=>{const W=v*k1,t=n+' '+k(v),wt=7.6*t.length+10,right=xc+W+wt<r+8||xc-W-wt<0&&r-xc>=xc-l,tx=right?Math.min(xc+W+8,r+8-wt+10):Math.max(xc-W-8,wt-10);b+=B(right?xc:xc-W,yy,Math.max(1,W),13,cl,2)+T(tx,yy+11,t,right?'start':'end','ta')};
  mean1(base+10,'MAE',Z.mae,'b0');mean1(base+33,'RMSE',Z.rmse,'q1');
  return svg(w,h,b+axis(q,base+56,h)+nums,L('Dix erreurs, dessinées comme des longueurs, et leur moyenne','Ten errors drawn as lengths, and their mean'));
 };
 // step 2: the same readings, and the band that the forecast announces. The bell stands on the band.
 o.bandc=(w,h)=>{
  const q=o.rows(w),{x,rh,l,r,A,Z:Zz}=q,t1=66,top=t1+6,base=top+rh*q.m,xc=x(at0),hh=s?Z.h:0,p=x(clamp(at0-hh,A,Zz)),z=x(clamp(at0+hh,A,Zz)),yb=base+20;let b='',nums='';
  if(s){const H=46,pk=H*Math.min(1,.8*D.R/s),V=Array.from({length:161},(_,i)=>A+(Zz-A)*i/160),y=v=>t1-pk*Math.exp(-(((v-at0)/s)**2)/2),a1=clamp(at0-hh,A,Zz),a2=clamp(at0+hh,A,Zz),W=[a1,...V.filter(v=>v>a1&&v<a2),a2];
   b+=B(p,t1,z-p,yb-t1,'band',0)+P([[l,t1],...V.map(v=>[x(v),y(v)]),[r,t1]],'wash',1)+P([[p,t1],...W.map(v=>[x(v),y(v)]),[z,t1]],'left',1)+P(V.map(v=>[x(v),y(v)]),'fc')}
  b+=ln(l,t1,r,t1,'ax');
  q.idx.forEach((i,j)=>{const y=top+rh*(j+.5),xx=x(q.V[j]),out=s>0&&side(D.X[i]+S.b,hh,D.Y[i])!==0;b+=ln(l,y,r,y,'g')+T(l-8,y+4,name(i,q.slim),'end',i===S.i?'tb':'')+(out?X(xx,y,5,'xo'):O(xx,y,5.5,s?'in1':'md'))});
  b+=ln(xc,s?t1:20,xc,base,'gf');
  b+=head1(xc,l,r);
  if(s){const ends=at0-hh>=A&&at0+hh<=Zz,t=k(2*hh),lo1=(same?g(at0-hh):'−'+g(hh)),hi1=(same?g(at0+hh):'+'+g(hh));
   b+=ln(p,yb,z,yb,'ar')+(ends?O(p,yb,5.5,'hd')+O(z,yb,5.5,'hd'):'');
   if(ends){const wl=7.2*lo1.length+8,wh=7.2*hi1.length+8;if(p-wl>l-(q.slim?22:56))nums+=T(p-11,yb+5,lo1,'end','tb');if(z+wh<r+10&&z+13+8.4*hi1.length<w)nums+=T(z+11,yb+5,hi1,'start','tb')}
   const wt=7.4*(t.length+(q.slim?0:9)),tt=(q.slim?'':L('largeur ','width '))+t;nums+=T(clamp((p+z)/2,l+wt/2,r-wt/2),yb+19,tt,'middle','ta')}
  return svg(w,h,b+axis(q,base+46,h)+nums,L(`${Z.inside} mesures sur ${Z.n} dans la bande`,`${Z.inside} readings out of ${Z.n} inside the band`));
 };
 // the two gauges of the band: how many readings it holds, how wide it is
 o.gp=(w,h)=>{
  const n=Z.n,few=n<=12,y=4,hb=26;let b='',x1=1,W=w-2;
  if(few){const gapx=5,bw=Math.min(30,(W-(n-1)*gapx)/n);W=n*bw+(n-1)*gapx;for(let i=0;i<n;i++){const xx=x1+i*(bw+gapx),good=s&&i<Z.inside,mx=xx+bw/2,my1=y+hb/2;b+=B(xx,y,bw,hb,s?(good?'okb':'nob'):'tr',5)+(s?good?`<path class="wk" d="M${(mx-5.5).toFixed(1)} ${my1+.5}l4 4l7-8"/>`:X(mx,my1,4.2,'xo'):'')}}
  else b+=B(x1,y,W,hb,'nob',5)+(s?B(x1,y,W*Z.picp/100,hb,'okb',5):'');
  const xp=x1+(few?W*S.level/100+(S.level<100?0:0):W*S.level/100),t=L('promis : ','promised: ')+S.level+pc,wt=3.6*t.length;b+=ln(xp,y-4,xp,y+hb+7,'pm1')+T(clamp(xp,wt,w-wt),y+hb+20,t,'middle','ti');
  return svg(w,h,b,L(`${Z.inside} mesures sur ${n} dans la bande, pour ${S.level} % promis`,`${Z.inside} readings out of ${n} in the band, for ${S.level}% promised`));
 };
 o.gn=(w,h)=>{
  const t=Math.max(Z.mil,my,1e-12),W=w-2,y=18,hb=14,m=my>0?my:0,wm=s?W*Z.mil/t:0,ta=L('bande ','band ')+k(Z.mil),tm=L('mesure moyenne ','mean reading ')+g(m);
  let b=B(1,y,W*m/t,hb,'tr',5)+(s?B(1,y,Math.max(3,wm),hb,'left',5):'')+(s?T(clamp(1+wm/2,3.6*ta.length,w-3.6*ta.length),13,ta,'middle','tb'):'')+(m?T(1+W*m/t,y+hb+15,tm,'end','ti'):'');
  return svg(w,h,b,L('La largeur de la bande, comparée à la mesure moyenne','The width of the band compared with the mean reading'));
 };
 o.gc=(w,h)=>{                                                                              // the score without and with the announced uncertainty
  const t=Math.max(Z.mae,Z.crps,1e-12),lb=46,W=w-lb-52,row=(y,n,v,cl,c2)=>T(lb-8,y+11,n,'end','ti')+B(lb,y,Math.max(2,W*v/t),14,cl,3)+T(lb+Math.max(2,W*v/t)+7,y+12,k(v),'start',c2);
  return svg(w,h,row(6,'MAE',Z.mae,'b0','ta')+row(30,'CRPS',Z.crps,'b1','ta'),L('La MAE et le CRPS, deux barres','The MAE and the CRPS, two bars'));
 };
 // two cumulative curves. The yellow is as strong as the gap is high, so the quantity of yellow is the area of the squared gap: the CRPS.
 // t = 0: the second curve is a reading. sp: spread of the forecast (0 on the left card).
 const ink=(x,y,c1,sp,y1,t,id,n)=>{                                                          // region between the two curves, one gradient per piece
  const F=v=>sp?Phi((v-c1)/sp):+(v>=c1),G1=v=>t?Phi((v-y1)/t):+(v>=y1),cut=[lo,hi];if(!sp)cut.push(c1);if(!t)cut.push(y1);
  const K=[...new Set(cut.filter(v=>v>=lo&&v<=hi))].sort((a,b)=>a-b),V=dense(n,[c1,sp],[y1,t]),eps=1e-9*(hi-lo);let defs='',body='';
  for(let j=1;j<K.length;j++){const a=K[j-1],b=K[j],m=(a+b)/2,q=[a+eps,...V.filter(v=>v>a&&v<b),b-eps],u=v=>sp?F(v):+(m>=c1),z=v=>t?G1(v):+(m>=y1);
   if(q.every(v=>abs(u(v)-z(v))<.002))continue;
   const Q=[q[0]],d1=v=>abs(u(v)-z(v));for(let i=1;i<q.length;i++)if(i===q.length-1||abs(d1(q[i])-d1(Q[Q.length-1]))>.025){if(q[i-1]!==Q[Q.length-1])Q.push(q[i-1]);Q.push(q[i])}   // a stop only where the strength changes
   defs+=`<linearGradient id="${id+j}" gradientUnits="userSpaceOnUse" x1="${x(a).toFixed(1)}" y1="0" x2="${x(b).toFixed(1)}" y2="0">`+Q.map(v=>`<stop class="yk" offset="${((v-a)/(b-a)).toFixed(3)}" stop-opacity="${abs(u(v)-z(v)).toFixed(3)}"/>`).join('')+'</linearGradient>';
   body+=`<path style="fill:url(#${id+j})" d="M${q.map(v=>x(v).toFixed(1)+' '+y(u(v)).toFixed(1)).join('L')}L${q.slice().reverse().map(v=>x(v).toFixed(1)+' '+y(z(v)).toFixed(1)).join('L')}Z"/>`}
  return{defs:defs&&'<defs>'+defs+'</defs>',body};
 };
 const cum=(x,y,q,u,V)=>u?V.map(v=>[x(v),y(Phi((v-q)/u))]):[[x(lo),y(0)],[x(clamp(q,lo,hi)),y(0)],[x(clamp(q,lo,hi)),y(1)],[x(hi),y(1)]];
 o.area=(w,h,{t=0,probe,upto,id='cl',sp=s}={})=>{
  const l=l0,r=r0(w),top=30,base=h-28,H=base-top,x=v=>l+(r-l)*(v-lo)/(hi-lo),y=p=>base-H*p,F=v=>sp?Phi((v-c)/sp):+(v>=c),G=v=>t?Phi((v-y0)/t):+(v>=y0),V=dense(Math.max(110,Math.round(w/4)),[c,sp],[y0,t]),rt=c>=y0,xm=x(y0),xc=x(clamp(c,lo,hi));
  let b=T(l-38,14,upTo(w),'start','ti');for(const p of[0,.5,1])b+=ln(l,y(p),r,y(p),p?'g':'ax')+T(l-7,y(p)+4,100*p+(p===1||w>400?pc:''),'end');
  const K=ink(x,y,c,sp,y0,t,id,110),cx=upto===undefined?r:x(upto);b+=K.defs+`<clipPath id="${id}"><rect x="${l}" y="${top-3}" width="${Math.max(0,cx-l).toFixed(1)}" height="${H+6}"/></clipPath><g clip-path="url(#${id})">${K.body}</g>`;
  b+=P(cum(x,y,c,sp,V),'fc')+P(cum(x,y,y0,t,V),t?'f2':'ms');
  if(t||id==='cd'){b+=T(rt?Math.min(r-34,xc+8):Math.max(l+34,xc-8),y(rt?.3:.62),L('vous','you'),rt?'start':'end','tf')+T(rt?Math.max(l+58,xm-8):Math.min(r-58,xm+8),y(rt?.62:.3),L('l’autre','the other'),rt?'end':'start','t2')}else{b+=rt?T(Math.max(l+52,xm-7),top+15,L('mesure','reading'),'end','tm'):T(Math.min(r-52,xm+7),base-8,L('mesure','reading'),'start','tm');
   b+=rt?T(Math.min(r-62,x(clamp(c+.35*sp,lo,hi))+9),y(sp?.42:.2),L('prévision','forecast'),'start','tf'):T(Math.max(l+62,x(clamp(c-.35*sp,lo,hi))-9),y(.62),L('prévision','forecast'),'end','tf')}
  const tq=ticks(w);for(const v of tq)b+=ln(x(v),base,x(v),base+4,'ax')+T(clamp(x(v),l+8,r-14),base+18,tq.t(v));
  const u=upto!==undefined?upto:probe;
  if(u!==undefined&&u!==null){const p=F(u),q=G(u),d=abs(p-q),xx=x(u),flip=xx>r-96;
   b+=ln(xx,top-4,xx,base,'pr')+ln(xx,y(p),xx,y(q),'rl')+O(xx,y(p),4,'pf')+O(xx,y(q),4,'pm');
   if(!sp&&!t&&d===1){const e=Math.min(x(c),x(y0))-8,lf=e>l+66;b+=T(lf?e:Math.min(Math.max(x(c),x(y0))+8>w-64?xx+8:Math.max(x(c),x(y0))+8,w-62),(top+base)/2+4,L('hauteur 1','height 1'),lf?'end':'start','pin')}
   else if(d>.004){const yt=clamp(y((p+q)/2)+4,top+12,base-6),edge=sp&&!t?x(c+sp*norm(clamp((base-yt+4)/H,.02,.98))):xx,tx=rt?Math.max(xx,edge)+8:Math.min(xx,edge)-8,in1=rt?tx<w-84:tx>l+80;   // the label stays clear of the curve
    b+=T(in1?tx:xx+(flip?-8:8),yt,f(d,2)+'² = '+f(d*d,2),in1?(rt?'start':'end'):flip?'end':'start','pin')}}
  return svg(w,h,b,L('Courbes cumulées de la prévision et de la mesure, et l’aire jaune entre les deux','Cumulative curves of the forecast and of the reading, and the yellow area between them'));
 };
 // the ten areas, small: the mean of these areas is the mean CRPS
 o.pair=i=>{const c1=D.X[i]+S.b,y1=D.Y[i];return[g(abs(c1-y1)),k(crps(c1-y1,s))]};                // absolute error and CRPS of one reading, as written
 o.grid=w=>{const q=o.rows(w),cols=Math.min(q.m,w<900?5:10),lines=Math.ceil(q.m/cols),cw=w/cols;return{q,cols,lines,cw,ch:92,both:cw>=84&&q.idx.every(i=>6.6*o.pair(i).join(' → ').length+5<cw),at:(X,Y)=>{const j=Math.floor(X/cw)+cols*Math.floor(Y/92);return j>=0&&j<q.m&&X>=0&&X<w?q.idx[j]:-1}}};
 o.days=(w,h)=>{const u=o.grid(w),{q,cols,cw}=u;let b='';
  q.idx.forEach((i,j)=>{const X0=(j%cols)*cw,Y0=Math.floor(j/cols)*u.ch,c1=D.X[i]+S.b,y1=D.Y[i],ha=Math.max(4*D.R,1.25*abs(D.X[i]-y1)),a=D.X[i]-ha,z=D.X[i]+ha,x=v=>X0+7+(cw-14)*(v-a)/(z-a),y=p=>Y0+44-34*p,sl=i===S.i;
   const pr=o.pair(i),mini=thumb(x,y,c1,s,y1,'d'+(i-q.a)+'_',a,z);
   b+=B(X0+2,Y0+2,cw-4,u.ch-6,sl?'sel':'cell',7)+mini+T(X0+cw/2,Y0+61,name(i,cw<70),'middle',sl?'tb':'')+T(X0+cw/2,Y0+79,u.both?pr.join(' → '):pr[1],'middle','k')});
  return svg(w,h,b,L('Une aire jaune par mesure, avec l’erreur absolue puis le CRPS','One yellow area per reading, with the absolute error then the CRPS'));
 };
 const thumb=(x,y,c1,sp,y1,id,a,z)=>{const F=v=>sp?Phi((v-c1)/sp):+(v>=c1),cut=[a,z,y1];if(!sp)cut.push(c1);const K=[...new Set(cut.filter(v=>v>=a&&v<=z))].sort((p,q)=>p-q),N=26,V=Array.from({length:N+1},(_,i)=>a+(z-a)*i/N).concat(sp&&sp<(z-a)/10?Array.from({length:11},(_,i)=>c1+sp*(i-5)*.6).filter(v=>v>a&&v<z):[]).sort((p,q)=>p-q);let d='',bd='';   // more points around a steep slope
  for(let j=1;j<K.length;j++){const p=K[j-1],q=K[j],m=(p+q)/2,Q=[p,...V.filter(v=>v>p&&v<q),q],up=v=>sp?F(v):+(m>=c1),st=+(m>=y1);if(Q.every(v=>abs(up(v)-st)<.004))continue;
   d+=`<linearGradient id="${id+j}" gradientUnits="userSpaceOnUse" x1="${x(p).toFixed(1)}" y1="0" x2="${x(q).toFixed(1)}" y2="0">`+Q.map(v=>`<stop class="yk" offset="${((v-p)/(q-p)).toFixed(3)}" stop-opacity="${abs(up(v)-st).toFixed(2)}"/>`).join('')+'</linearGradient>';
   bd+=`<path style="fill:url(#${id+j})" d="M${Q.map(v=>x(v).toFixed(1)+' '+y(up(v)).toFixed(1)).join('L')}L${x(q).toFixed(1)} ${y(st).toFixed(1)}L${x(p).toFixed(1)} ${y(st).toFixed(1)}Z"/>`}
  const cl=(q,u)=>u?V.map(v=>[x(v),y(Phi((v-q)/u))]):[[x(a),y(0)],[x(clamp(q,a,z)),y(0)],[x(clamp(q,a,z)),y(1)],[x(z),y(1)]];
  return(d&&'<defs>'+d+'</defs>')+bd+P(cl(c1,sp),'fc th')+P(cl(y1,0),'ms th')};
 o.at=u=>{const p=s?Phi((u-c)/s):+(u>=c),q=+(u>=y0),d=abs(p-q);return L(`En dessous de ${g(u)} : ${f(100*p,0)}${pc} de chances selon la prévision ; ${q?'oui':'non'} selon le capteur. Écart ${f(d,2)}, au carré ${f(d*d,2)}.`,`Below ${g(u)}: ${f(100*p,0)}% chance according to the forecast; ${q?'yes':'no'} according to the sensor. Gap ${f(d,2)}, squared ${f(d*d,2)}.`)};
 // one ruler, two scales: in the unit of the data above, divided by the mean reading below
 o.rule=(w,h)=>{
  const rel=my>0,bh=72,l=1,r=w-1,t=Math.round(h/2-bh/2)+10,b1=t+bh,Rm=sqrt(mean(D.X.map((v,i)=>(v-D.Y[i])**2))),mx=Math.max(1.3*Rm,1.14*Z.rmse,1.14*Z.crps)||1,x=v=>l+16+(r-l-34)*v/mx;let b=B(l,t,r-l,bh,'ru',8),nums='';
  const marks=(u,yy,dir,txt)=>{let st=nice(mx/u/(w<360?4:6)),R=steps(0,mx/u,st);const put=()=>R.map(v=>{const q=txt(v,st),hw=3.6*q.length+3;return[clamp(x(v*u),l+hw,r-hw),hw,q]});while(R.length>2&&put().some((p,j,P)=>j&&p[0]-P[j-1][0]<p[1]+P[j-1][1]-1)){st*=2;R=steps(0,mx/u,st)}
   for(let j=0;j*st/5<=mx/u*1.0001;j++)b+=ln(x(j*st/5*u),yy,x(j*st/5*u),yy+dir*(j%5?6:12),'rt');for(const p of put())nums+=T(p[0],yy+dir*(dir>0?26:17),p[2],'middle','rn')};
  marks(1,t,1,tk);if(rel)marks(my,b1,-1,(v,st)=>f(v,Math.max(0,-Math.floor(Math.log10(st)+1e-9))));
  const Q=[['CRPS',Z.crps,'py'],['MAE',Z.mae,'pg'],['RMSE',Z.rmse,'pk']].sort((p,q)=>p[1]-q[1]);
  for(const p of Q.slice().reverse())b+=ln(x(p[1]),t,x(p[1]),b1,'pn '+p[2]);                  // thin lines across, behind the numbers
  const place=(up,name,val)=>{const G=[];for(const p of Q){const last=G[G.length-1];if(last&&k(p[1])===k(last.v))last.n.push(p[0]);else G.push({v:p[1],n:[p[0]],c:p[2]})}
   const W=G.map(p=>7.6*Math.max(name(p.n).length,val(p.v).length)/2+5),A=G.map((p,j)=>clamp(x(p.v),l+W[j],r-W[j]));
   for(let j=1;j<A.length;j++)A[j]=Math.max(A[j],A[j-1]+W[j-1]+W[j]);const n=A.length-1,over=A[n]+W[n]-r;if(over>0){A[n]-=over;for(let j=n-1;j>=0;j--)A[j]=Math.min(A[j],A[j+1]-W[j]-W[j+1])}
   G.forEach((p,j)=>{const xx=x(p.v),yy=up?t:b1,q=up?-1:1;b+=P([[xx,yy+q*9],[A[j],yy+q*19]],'pl')+`<path class="${p.c}f" d="M${xx.toFixed(1)} ${yy+q}l-6 ${q*10}h12z"/>`+T(A[j],yy+q*(up?42:34),name(p.n),'middle','ti')+T(A[j],yy+q*(up?24:53),val(p.v),'middle','bg '+(p.n[0]==='CRPS'&&p.n.length<2?'yy':''))})};
  place(true,n=>n.join(' = '),k);if(rel)place(false,n=>n.map(v=>'n'+v).join(' = '),v=>two(v/my));
  const a=x(Math.min(Z.crps,Z.mae)),z=x(Math.max(Z.crps,Z.mae)),d=Z.mae-Z.crps;                // what the announced uncertainty brings
  if(k(d)!==k(0)&&z-a>5){const yy=t-62,tx=(d>0?L('gain ','gain '):L('perte ','loss '))+k(abs(d));b+=P([[a,yy+6],[a,yy],[z,yy],[z,yy+6]],'br')+T(clamp((a+z)/2,l+tx.length*3.8,r-tx.length*3.8),yy-8,tx,'middle',d>0?'ga':'no')}
  return svg(w,h,b+nums,L('CRPS, MAE et RMSE sur une même règle, avec et sans unité','CRPS, MAE and RMSE on one ruler, with and without unit'));
 };
 o.smax=Math.round(4*D.R/D.step)*D.step;                                                     // exactly the end of the slider
 // mean CRPS against the announced uncertainty: it starts at the MAE, its lowest point is close to the RMSE
 o.curve=(w,h,C)=>{
  const l=48,r=w-16,top=20,base=h-42,x=v=>l+(r-l)*v/o.smax,mx=Math.max(Z.mae,...C.y)*1.12,st=nice(mx/4),y=v=>base-(base-top)*v/mx;let b='';
  for(let j=0;j*st<=mx;j++){const v=j*st;b+=ln(l,y(v),r,y(v),j?'g':'ax')+T(l-7,y(v)+4,tk(v,st),'end')}
  let sx=nice(o.smax/4.4);const last=()=>Math.floor(o.smax/sx+1e-9),wd=()=>7.4*tk(sx*last(),sx).length;while(o.smax/sx>=2&&clamp(x(last()*sx),l+4,r-Math.max(12,wd()/2))-x((last()-1)*sx)<wd()+8)sx*=2;for(let j=0;j*sx<=o.smax*1.0001;j++)b+=ln(x(j*sx),base,x(j*sx),base+4,'ax')+T(clamp(x(j*sx),l+4,r-Math.max(12,wd()/2)),base+18,tk(j*sx,sx));b+=T(r,base+36,(w<300?L('incertitude','uncertainty'):L('incertitude annoncée','announced uncertainty'))+un,'end');
  const ym=y(Z.mae),low=Z.mae<.03*mx,yM=Math.min(ym-9,base-24),yL=Math.min(y(C.m)+24,base-28),tl=L('au plus bas : ','lowest: ')+k(C.m),wl=tl.length*7.4,full=w<300?'MAE ':L('sans incertitude : MAE ','no uncertainty: MAE '),end=t=>l+21+(t+k(Z.mae)).length*7.1,xL=clamp(x(C.s),l+16+wl/2,r-wl/2),near=abs(yL-yM)<16&&xL-wl/2<end(full),tM=(near?'MAE ':full)+k(Z.mae),x2=near?Math.max(xL,end('MAE ')+4+wl/2):xL;   // the two labels never meet
  b+=(low?'':ln(l,ym,r,ym,'da'))+T(l+13,yM,tM,'start','ta');
  const xr=x(clamp(Z.rmse,0,o.smax)),tr='RMSE '+g(Z.rmse),rf=xr+12+tr.length*7.4<r;if(Z.rmse>0&&Z.rmse<=o.smax)b+=ln(xr,base,xr,y(C.at(Z.rmse)),'dr')+T(xr+(rf?7:-7),base-10,tr,rf?'start':'end','ta');
  b+=P(C.x.map((v,i)=>[x(v),y(C.y[i])]),'fc')+(low?'':O(x(0),ym,5,'mg'))+O(x(C.s),y(C.m),4,'st');
  if(k(C.m)!==k(Z.mae)&&x2+wl/2<=r+1)b+=T(x2,yL,tl,'middle','tb');
  b+=O(x(clamp(s,0,o.smax)),y(Z.crps),7,'me');return svg(w,h,b,L('CRPS moyen selon l’incertitude annoncée, avec la MAE et la RMSE','Mean CRPS against the announced uncertainty, with the MAE and the RMSE'));
 };
 o.qq=(w,h)=>{
  const E=D.E||(D.E=D.Y.map((v,i)=>v-D.X[i]).sort((a,b)=>a-b)),n=E.length,far=Math.max(3*D.R,-E[0],E[n-1]),sq=nice(far/4),M=Math.ceil(far/sq-1e-9)*sq,side=Math.min(w-80,h-56),l=(w-side)/2+18,top=16,base=top+side,x=v=>l+side*(v+M)/(2*M),y=v=>base-side*(v+M)/(2*M),inside=(p,q)=>abs(p)<=M*1.001&&abs(q)<=M*1.001;
  let b='';for(const v of[-M,0,M])b+=ln(x(v),top,x(v),base)+ln(l,y(v),l+side,y(v))+T(x(v),base+18,tk(v,sq))+T(l-7,y(v)+4,tk(v,sq),'end');b+=P([[l,base],[l+side,top]],'dg');
  const sel=D.Y[S.i]-D.X[S.i];let hit=-1,step=Math.max(1,Math.floor(n/150));for(let i=0;i<n;i++)if(hit<0&&E[i]===sel)hit=i;
  const e=i=>S.b+s*norm((i+.5)/n);for(let i=0;i<n;i++)if((i%step===0||i<9||i>n-10)&&inside(e(i),E[i]))b+=O(x(e(i)),y(E[i]),3.4,'qp');if(hit>=0&&inside(e(hit),E[hit]))b+=O(x(e(hit)),y(E[hit]),7.5,'ring');
  b+=T(l+side,base+36,L('erreur annoncée','announced error')+un,'end')+`<text transform="translate(${(l-44).toFixed(1)} ${top+side/2}) rotate(-90)" text-anchor="middle">${L('erreur constatée','actual error')}</text>`;
  return svg(w,h,b,L('Erreurs annoncées et erreurs constatées, rangées','Announced and actual errors, in order'));
 };
 o.quant=(w,h)=>{
  const M=S.q,ex=one,N=[1,3,9,19,99],v=N.map(m=>sliced(c-y0,s,m)),two=w>430,wa=two?Math.round(w*.56):w,ha=two?h:Math.round(h*.56),l=46,r=wa-10,top=30,base=ha-28,H=base-top,x=q=>l+(r-l)*(q-lo)/(hi-lo),y=p=>base-H*p;
  let b=T(l-38,14,upTo(wa),'start','ti');for(const p of[0,.5,1])b+=ln(l,y(p),r,y(p),p?'g':'ax')+T(l-7,y(p)+4,100*p+(p===1?pc:''),'end');
  b+=P(s?grid(160).map(q=>[x(q),y(Phi((q-c)/s))]):[[l,base],[x(c),base],[x(c),top],[r,top]],'fl');
  const qs=Array.from({length:M},(_,i)=>c+s*norm((i+1)/(M+1))),out=qs.filter(q=>q<lo).length,st=[[l,y(out/M)]];qs.forEach((q,i)=>{if(q>=lo&&q<=hi)st.push([x(q),y(i/M)],[x(q),y((i+1)/M)])});st.push([r,y(qs.filter(q=>q<=hi).length/M)]);b+=P(st,'fc');
  if(M<20)for(let i=1;i<=M;i++){const q=c+s*norm(i/(M+1));if(q>lo&&q<hi)b+=O(x(q),base,3.2,'qp')}const tq=ticks(wa);for(const q of tq)b+=ln(x(q),base,x(q),base+4,'ax')+T(clamp(x(q),l+8,r+9-Math.max(21,3.6*tq.t(q).length)),base+18,tq.t(q));
  const L2=two?wa+48:58,R2=w-Math.max(44,6.9*k(Math.max(...v,ex)).length+8),t2=two?30:ha+16,H2=(two?h-28:h-6)-t2,row=H2/5,mx=Math.max(...v,ex)*1.02||1,X2=q=>L2+(R2-L2)*q/mx;b+=T(two?wa+14:8,t2-(two?16:4),L('note obtenue','score obtained'),'start','ti');
  N.forEach((m,i)=>{const yy=t2+row*(i+.5);b+=`<rect class="${m===M?'bs':'bb'}" x="${L2}" y="${(yy-row*.3).toFixed(1)}" width="${Math.max(1,X2(v[i])-L2).toFixed(1)}" height="${(row*.6).toFixed(1)}" rx="3"/>`+T(L2-8,yy+4,m,'end',m===M?'tb':'')+T(X2(v[i])+6,yy+4,k(v[i]),'start',m===M?'tb':'')});
  b+=ln(X2(ex),t2-2,X2(ex),t2+H2,'ex');return svg(w,h,b,L('Escalier des quantiles et CRPS calculé','Quantile staircase and computed CRPS'));
 };
 o.one=one;o.err=err;o.c=c;o.y0=y0;return o;
}
function strip(w,h,b,s,level){
 const hh=norm(.5+level/200)*s,c=500+b,x=v=>(7+(w-14)*(clamp(v,300,700)-300)/400).toFixed(1),y=h/2;let o=`<path class="ax" d="M7 ${y}H${w-7}"/>`;
 if(s)o+=`<rect class="band" x="${x(c-hh)}" y="2" width="${(x(c+hh)-x(c-hh)).toFixed(1)}" height="${h-4}" rx="4"/>`;o+=`<path class="gf" d="M${x(c)} 1V${h-1}"/>`;
 for(const v of DEMO.Y){const X=+x(v);o+=s&&side(c,hh,v)?`<path class="xo" d="M${(X-4).toFixed(1)} ${y-4}l8 8m-8 0l8-8"/>`:`<circle class="${s?'in1':'md'}" cx="${X}" cy="${y}" r="4.6"/>`}
 return`<svg aria-hidden="true" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}">${o}</svg>`;
}
if(typeof module!=='undefined'&&module.exports){module.exports={strip,Phi,norm,crps,quick,distance,running,sliced,scores,pit,meanCrps,best,parse,DEMO,charts,read,gap,runningGap,side,val};return}
/* ------------------------------------------------------------------ page */
const root=document.querySelector('.lab');if(!root)return;
const fr=root.dataset.lang!=='en',L=(a,b)=>fr?a:b,$=q=>root.querySelector(q),$$=q=>[...root.querySelectorAll(q)];
let five=0,D=DEMO,B={b:0,s:50},S={b:0,s:50,level:80,i:1,q:9,t:50,go:1,note:''},probe=null,upto,C=null,Z,G,anim=0,film=0;
const still=matchMedia('(prefers-reduced-motion: reduce)').matches;
const CASES=[[0,0],[0,50],[0,15],[0,150],[50,75]];                                         // offset, uncertainty: none, well tuned, too confident, too cautious, shifted
const nb=t=>fr?t.replace(/ ([:;?!%»])/g,'\u00a0$1').replace(/« /g,'«\u00a0').replace(/(\d) ([÷×=])/g,'$1\u00a0$2'):t.replace(/(\d) ([÷×=])/g,'$1\u00a0$2');
const strong=t=>'<b>'+t+'</b>',count=()=>L(`${G.f(Z.inside,0)} mesure${Z.inside>1?'s':''} sur ${G.f(Z.n,0)}`,`${G.f(Z.inside,0)} reading${Z.inside===1?'':'s'} out of ${G.f(Z.n,0)}`);
// the dark line under the sliders: what this case shows, in one sentence
function verdict(){
 const{g,f,pc}=G,U=esc(G.U),e=Z.bias,far=g(abs(e)),shift=abs(e)>.35*Z.rmse&&far!==g(0),kept=abs(Z.picp-S.level)<=5,cnt=strong(count());
 const high=L(`La prévision est trop ${e>0?'haute':'basse'} de ${strong(far+U)}`,`The forecast is ${strong(far+U)} too ${e>0?'high':'low'}`);
 if(!S.s)return(shift?high+'. ':'')+L('Aucune incertitude annoncée : il n’y a pas de bande, et le CRPS est égal à la MAE.','No uncertainty is announced: there is no band, and the CRPS equals the MAE.');
 if(shift)return high+(kept?L('. Le PICP ne le voit pas : la bande, élargie, tient sa promesse. La MAE et le CRPS le voient.','. The PICP does not see it: the band, made wider, keeps its promise. The MAE and the CRPS see it.'):L(`. La bande contient ${cnt}.`,`. The band holds ${cnt}.`));
 if(S.s>1.7*C.s)return L(`Trop prudente : la bande contient ${cnt}, mais elle est si large qu’elle n’apprend presque rien.`,`Too cautious: the band holds ${cnt}, but it is so wide that it tells almost nothing.`);
 if(S.s<.6*C.s)return kept?L(`Incertitude trop petite : la bande contient ${cnt}, mais le CRPS baisserait avec une incertitude plus grande.`,`The uncertainty is too small: the band holds ${cnt}, but the CRPS would go down with a larger one.`):L(`Trop sûre d’elle : la bande est étroite, mais elle ne contient que ${cnt}.`,`Too confident: the band is narrow, but it holds only ${cnt}.`);
 return kept?L(`Bien réglée : la bande tient sa promesse (${cnt}) et le CRPS est presque au plus bas.`,`Well tuned: the band keeps its promise (${cnt}) and the CRPS is almost at its lowest.`):L(`Le CRPS est presque au plus bas. La bande contient ${cnt}, pour ${S.level}${pc} promis.`,`The CRPS is almost at its lowest. The band holds ${cnt}, for ${S.level}% promised.`);
}
function caps(both){                                                                         // both: the small pictures have room for the error and the CRPS
 const{f,g,k,pc,one,err,c,y0,my,two}=G,U=esc(G.U),s=S.s,n=Z.n,m={},few=n<=12&&D.step>=.001&&G.k(1)===f(1,1),gain=err-one,w10=G.rows(600);
 const part=n>10?L(`Lignes ${f(D.src[w10.a],0)} à ${f(D.src[w10.a+w10.m-1],0)} sur ${f(n,0)} ; les notes portent sur toutes. `,`Rows ${f(D.src[w10.a],0)} to ${f(D.src[w10.a+w10.m-1],0)} of ${f(n,0)}; the scores use all of them. `):'';
 const e=D.X.map((x,i)=>abs(x+S.b-D.Y[i])),s1=sum(e),s2=sum(e.map(v=>v*v)),top=e.reduce((a,v)=>Math.max(a,v),0);
 m.val=part+L('Tirez la poignée bleue : la prévision se décale.','Drag the blue handle: the forecast shifts.');
 m.bandc=part+(s?L('Tirez un bord de la bande pour l’élargir ou la resserrer.','Drag an edge of the band to widen or tighten it.'):L('Sans incertitude, il n’y a pas de bande. Tirez dans l’image pour en ouvrir une.','With no uncertainty there is no band. Drag in the picture to open one.'));
 m.mae=few?L(`La longueur moyenne des ${n} erreurs : ${g(s1)} ÷ ${n}.`,`The mean length of the ${n} errors: ${g(s1)} ÷ ${n}.`):L(`La moyenne des ${f(n,0)} erreurs, sans leur signe.`,`The mean of the ${f(n,0)} errors, without their sign.`);
 m.rmse=s2>0?L(`Les grosses erreurs pèsent plus : celle de ${g(top)} compte pour ${f(100*top*top/s2,0)}${pc}, contre ${f(100*top/s1,0)}${pc} dans la MAE.`,`Large errors weigh more: the one of ${g(top)} counts for ${f(100*top*top/s2,0)}%, compared with ${f(100*top/s1,0)}% in the MAE.`):L('Aucune erreur.','No error.');
 const d=Z.picp-S.level;
 m.picp=!s?L('Pas de bande : rien à compter.','No band: nothing to count.'):strong(count())+L(' dans la bande. ',' in the band. ')+(abs(d)<=5?L('Promesse tenue.','Promise kept.'):d<0?(Z.inside?L('C’est trop peu : ','Too few: '):'')+(abs(Z.bias)>.35*Z.rmse?L('la bande est trop étroite, ou décalée.','the band is too narrow, or shifted.'):L('la bande est trop étroite.','the band is too narrow.')):L('C’est plus que promis : la bande est trop large.','More than promised: the band is too wide.'));
 m.nmil=!s?L('Pas de bande : rien à mesurer.','No band: nothing to measure.'):my>0?L(`Largeur ${k(Z.mil)} ÷ mesure moyenne ${g(my)}. À promesse tenue, la plus étroite est la meilleure.`,`Width ${k(Z.mil)} ÷ mean reading ${g(my)}. When the promise is kept, the narrowest is the best.`):L('Pas de nMIL ici : la moyenne des mesures doit être positive.','No nMIL here: the mean reading must be positive.');
 m.crps=L(`La moyenne des ${f(n,0)} aires jaunes. `,`The mean of the ${f(n,0)} yellow areas. `)+(!s?L('Sans incertitude, c’est la MAE.','With no uncertainty, it is the MAE.'):Z.crps<=Z.mae?L(`L’incertitude annoncée fait gagner ${k(Z.mae-Z.crps)}.`,`The announced uncertainty saves ${k(Z.mae-Z.crps)}.`):L(`L’incertitude annoncée fait perdre ${k(Z.crps-Z.mae)}.`,`The announced uncertainty loses ${k(Z.crps-Z.mae)}.`));
 m.step=upto!==undefined?L(`Aire jusqu’à ${g(upto)} : ${k(running(c,0,y0,upto))}${U}.`,`Area up to ${g(upto)}: ${k(running(c,0,y0,upto))}${U}.`):err?L(`${g(err)} de large × 1 de haut = ${strong(k(err))} : c’est l’erreur absolue.`,`${g(err)} wide × 1 high = ${strong(k(err))}: the absolute error.`):L('Prévision et mesure sont égales : pas d’aire, pas d’erreur.','Forecast and reading are equal: no area, no error.');
 m.area=upto!==undefined?L(`Aire jusqu’à ${g(upto)} : ${k(running(c,s,y0,upto))}${U}.`,`Area up to ${g(upto)}: ${k(running(c,s,y0,upto))}${U}.`):probe!==null?G.at(probe):!s?L(`Sans incertitude, la pente redevient une marche : ${strong(k(one))}, l’erreur absolue.`,`With no uncertainty, the slope is a step again: ${strong(k(one))}, the absolute error.`):gain>=0?L(`L’aire tombe à ${strong(k(one))} : prévenir a fait gagner ${k(gain)}.`,`The area falls to ${strong(k(one))}: the warning saves ${k(gain)}.`):L(`L’aire est de ${strong(k(one))} : la prévision était presque juste, hésiter a coûté ${k(-gain)}.`,`The area is ${strong(k(one))}: the forecast was almost right, hesitating costs ${k(-gain)}.`);
 m.days=part+(both?L(`Sous chaque image : l’erreur absolue → le CRPS ${D.demo?'du jour':'de la ligne'}. `,`Below each picture: the absolute error → the CRPS of the ${D.demo?'day':'row'}. `):L(`Sous chaque image : le CRPS ${D.demo?'du jour':'de la ligne'}. `,`Below each picture: the CRPS of the ${D.demo?'day':'row'}. `))+(!both?'':!s?L('Sans incertitude, les deux sont égaux.','With no uncertainty, the two are equal.'):Z.crps>Z.mae?L('L’incertitude coûte plus sur les petites erreurs qu’elle ne rapporte sur les grandes.','The uncertainty costs more on the small errors than it saves on the large ones.'):L('L’incertitude rapporte sur les grandes erreurs et coûte un peu sur les petites.','The uncertainty saves on the large errors and costs a little on the small ones.'));
 const low=k(Z.crps)===k(C.m),near=abs(s-Z.rmse)<=.15*Z.rmse;
 m.curve=low?L(`Vous êtes au plus bas : ${strong(k(Z.crps))}. `,`You are at the lowest point: ${strong(k(Z.crps))}. `)+(near?L(`L’incertitude annoncée, ${g(s)}, est proche de la RMSE, ${g(Z.rmse)}.`,`The announced uncertainty, ${g(s)}, is close to the RMSE, ${g(Z.rmse)}.`):L(`RMSE : ${g(Z.rmse)}.`,`RMSE: ${g(Z.rmse)}.`)):L(`Vous êtes à ${strong(k(Z.crps))}${s&&Z.crps>Z.mae?', pire que sans incertitude':''}. Au plus bas, vous seriez à ${k(C.m)}, avec une incertitude de ${g(C.s)}.`,`You are at ${strong(k(Z.crps))}${s&&Z.crps>Z.mae?', worse than with no uncertainty':''}. At the lowest point you would be at ${k(C.m)}, with an uncertainty of ${g(C.s)}.`);
 const w=Z.mae-Z.crps;
 m.rule=(!s?L(`Sans incertitude, CRPS et MAE sont au même endroit : ${k(Z.mae)}. `,`With no uncertainty, CRPS and MAE are at the same place: ${k(Z.mae)}. `):w>=0?L(`De la MAE au CRPS : ${strong(k(w))} de moins, grâce à l’incertitude annoncée. `,`From the MAE to the CRPS: ${strong(k(w))} less, thanks to the announced uncertainty. `):L(`Le CRPS dépasse la MAE de ${strong(k(-w))} : l’incertitude annoncée est mauvaise. `,`The CRPS is ${strong(k(-w))} above the MAE: the announced uncertainty is wrong. `))+(my>0?L(`En bas, tout est divisé par la mesure moyenne, ${g(my)}${U}.`,`Below, everything is divided by the mean reading, ${g(my)}${U}.`):L('Pas de version sans unité ici : la moyenne des mesures doit être positive.','No version without unit here: the mean reading must be positive.'));
 const r=s?B.s/s:99;
 m.qq=!s?L('Aucune erreur n’était annoncée : les points montent tout droit.','No error was announced: the dots go straight up.'):abs(S.b-B.b)>.35*D.R?L('Les points passent à côté de la diagonale : la prévision est décalée.','The dots run beside the diagonal: the forecast is shifted.'):r>1.25?L('Plus raides que la diagonale : les erreurs sont plus grandes qu’annoncé.','Steeper than the diagonal: the errors are larger than announced.'):r<.8?L('Plus plats que la diagonale : les erreurs sont plus petites qu’annoncé.','Flatter than the diagonal: the errors are smaller than announced.'):L('Près de la diagonale : les erreurs ont la taille annoncée.','Close to the diagonal: the errors are as large as announced.');
 const v=sliced(c-y0,s,S.q);
 m.quant=!s?L('Sans incertitude, un seul quantile suffit.','With no uncertainty, a single quantile is enough.'):S.q===1?L(`La médiane seule donne ${k(v)} : l’erreur absolue. Le CRPS exact est ${k(one)} (trait noir).`,`The median alone gives ${k(v)}: the absolute error. The exact CRPS is ${k(one)} (black line).`):L(`${{3:'Les 3 quartiles donnent',9:'Les 9 déciles donnent',19:'19 quantiles donnent',99:'Les 99 centiles donnent'}[S.q]} ${k(v)}. Le CRPS exact est ${k(one)} (trait noir).`,`${{3:'The 3 quartiles give',9:'The 9 deciles give',19:'19 quantiles give',99:'The 99 percentiles give'}[S.q]} ${k(v)}. The exact CRPS is ${k(one)} (black line).`);
 const dd=distance(c,s,y0,S.t*D.R/50);
 m.duo=!S.t?L(`Sans incertitude, l’autre prévision devient une mesure : l’aire est le CRPS, ${k(dd)}.`,`With no uncertainty, the other forecast becomes a reading: the area is the CRPS, ${k(dd)}.`):L(`Elles diffèrent de ${k(dd)}${U}. Cela ne dit pas laquelle a raison.`,`They differ by ${k(dd)}${U}. It does not say which one is right.`);
 return{m,dd};
}
function hourName(i){return D.demo?L('Jour ','Day ')+(i+1):L('Ligne ','Row ')+D.src[i]}
const put=(e,v)=>{if(e&&e.textContent!==v)e.textContent=v},att=(e,n,v)=>{if(e.getAttribute(n)!==v)e.setAttribute(n,v)};
let near=null,idle=0;                                                                       // charts on the screen; the others wait until the movement stops
function draw(all){
 clearTimeout(idle);const W=$$('[data-k]').map(t=>[t,t.dataset.k,t.querySelector('.lab-svg')]).map(q=>[...q,Math.floor(q[2].clientWidth)||500]);let late=all!==true&&D.Y.length>2000;   // long files: table while moving, exact function at rest
 Z=scores(D,S.b,S.s,S.level,all!==true);G=charts(fr,D,S,Z);const{k,g,f,U,pc,two,my}=G;
 if(!C||C.b!==S.b||C.D!==D){const at=v=>meanCrps(D,S.b,v),x=Array.from({length:61},(_,i)=>i*G.smax/60),s=golden(at,0,G.smax,26);C={b:S.b,D,x,y:x.map(at),s,m:at(s),at}}
 const slim=root.clientWidth<=500,H={val:w=>{const q=G.rows(w);return 110+q.rh*q.m},bandc:w=>{const q=G.rows(w);return 142+q.rh*q.m},gp:()=>54,gn:()=>52,gc:()=>52,step:()=>slim?210:236,area:()=>slim?210:236,days:w=>G.grid(w).lines*92,curve:()=>276,rule:()=>276,qq:()=>268,quant:()=>slim?340:316,duo:()=>slim?210:230};
 const mid=G.err?(G.c+G.y0)/2:null,PR=probe!==null?probe:S.s?clamp(G.c,...G.dom):mid,R={step:(w,h)=>G.area(w,h,{sp:0,probe:mid,upto,id:'cs'}),area:(w,h)=>G.area(w,h,{probe:PR,upto}),curve:(w,h)=>G.curve(w,h,C),duo:(w,h)=>G.area(w,h,{t:S.t*D.R/50,id:'cd'})};
 const{m}=caps(G.grid(W.find(q=>q[1]==='days')[3]).both),html=(e,t)=>{if(!e)return;t=nb(t);if(e._t!==t){e._t=t;e.innerHTML=t}};
 for(const[t,id,box,w]of W){if(all!==true&&near&&!near[id]){late=true;continue}box.innerHTML=(R[id]||G[id])(w,H[id](w));html(t.querySelector('.lab-cap'),m[id])}
 if(late)idle=setTimeout(()=>draw(true),160);
 for(const e of $$('.lab-hour'))put(e,hourName(S.i));put($('[data-k=area] .lab-big'),k(upto!==undefined?running(G.c,S.s,G.y0,upto):G.one)+U);put($('[data-k=step] .lab-big'),k(upto!==undefined?running(G.c,0,G.y0,upto):G.err)+U);
 const wide=Z.nmil>=0&&isFinite(Z.nmil),rel=my>0,u1=U.replace(/^\u00a0/,' '),val={mae:k(Z.mae)+u1,rmse:k(Z.rmse)+u1,crps:k(Z.crps)+u1,picp:S.s?f(Z.picp,0)+pc:'–',nmil:wide?f(Z.nmil,2):'–'},sub={mae:rel?'nMAE '+two(Z.mae/my):'',rmse:rel?'nRMSE '+two(Z.rmse/my):'',crps:rel?'nCRPS '+two(Z.crps/my):''};
 for(const id in val){put($(`[data-n=${id}]`),val[id]);html($(`[data-l=${id}]`),m[id]);if(id in sub)put($(`[data-m=${id}]`),sub[id])}
 $('[data-n=picp]').className=!S.s?'':abs(Z.picp-S.level)>5?'bad':'good';
 html($('.lab-say p'),S.note||verdict());
 for(const b of $$('[data-go]'))att(b,'aria-pressed',String(S.go===+b.dataset.go));for(const t of $$('.lab-five tr[data-row]'))t.classList.toggle('on',S.go===+t.dataset.row);
 if(five!==S.level){five=S.level;CASES.forEach(([b,s],i)=>{const q=scores(DEMO,b,s,S.level),w={mae:f(q.mae,0),rmse:f(q.rmse,0),crps:f(q.crps,1),picp:s?f(q.picp,0)+pc:'–',nmil:s?f(q.nmil,2):'–'};for(const id in w)put($(`[data-c="${i}${id}"]`),w[id]);$(`[data-s="${i}"]`).innerHTML=strip(210,26,b,s,S.level);$(`[data-c="${i}picp"]`).className=!s?'':abs(q.picp-S.level)>5?'bad':'good'});put($('.lab-prom'),L('promis : ','promised: ')+S.level+pc)}
 for(const id of['b','s']){const i=$('#lab-'+id);if(+i.value!==S[id])i.value=S[id];const t=(id==='b'&&S.b>0?'+':'')+g(S[id])+U;put($(`#lab-${id}-out`),t);att(i,'aria-valuetext',t)}
 for(const b of $$('[data-level]'))att(b,'aria-pressed',String(+b.dataset.level===S.level));for(const b of $$('[data-q]'))att(b,'aria-pressed',String(+b.dataset.q===S.q));
 {const i=$('#lab-t'),t=g(S.t*D.R/50)+U;i.value=S.t;put($('#lab-t-out'),t);att(i,'aria-valuetext',t)}
}
// one spoken message, once the movement has stopped
const live=$('.lab-live');let hush=0;
const speak=f=>{clearTimeout(hush);hush=setTimeout(()=>put(live,f()),900)},sayText=()=>$('.lab-say p').textContent;
let last=0,q=0;const redraw=()=>{if(!q)q=requestAnimationFrame(()=>{q=0;draw()})};
function glide(b,s){cancelAnimationFrame(anim);if(still||document.hidden){S.b=b;S.s=s;redraw();return}const b0=S.b,s0=S.s,t0=performance.now();(function go(t){const u=clamp((t-t0)/650,0,1),e=u*u*(3-2*u);S.b=u<1?b0+(b-b0)*e:b;S.s=u<1?s0+(s-s0)*e:s;draw();if(u<1)anim=requestAnimationFrame(go)})(t0)}
function goto(n){S.go=n;S.note='';probe=null;stop();if(D!==DEMO){setData(DEMO);tell(L('Les cas à essayer utilisent l’exemple. Cliquez sur « Noter ces lignes » pour retrouver vos données.','The cases to try use the example. Click “Score these rows” to get your data back.'),false)}speak(sayText);glide(CASES[n][0],CASES[n][1])}
function free(){S.note='';S.go=null;speak(sayText)}
function setData(d){D=d;B=best(D);const r=v=>Math.round(v/D.step)*D.step;B.b=r(B.b)||0;B.s=r(B.s);C=null;S.i=D.start;const i=$('#lab-b'),j=$('#lab-s');i.min=-r(3*D.R);i.max=r(3*D.R);i.step=j.step=D.step;j.min=0;j.max=r(4*D.R)}
const field=$('#lab-data'),unit=$('#lab-unit'),fit=$('.lab-fit'),csv=$('.lab-csv'),sample=DEMO.Y.map((y,i)=>y+' ; '+DEMO.X[i]).join('\n');
function tell(t,ok){put($('.lab-msg'),nb(t));csv.disabled=!ok;fit.hidden=!ok||D.demo}                      // ok: the text on screen is the data in the charts
const rowsOf=n=>L(n+(n>1?' lignes':' ligne'),n+(n>1?' rows':' row'));
function reason([n,k,v]){return L(`ligne ${n} : `,`row ${n}: `)+({columns:L(`${v} colonne${v>1?'s':''} au lieu de 2`,`${v} column${v>1?'s':''} instead of 2`),missing:L('valeur manquante','missing value'),number:L(`« ${v} » n’est pas un nombre`,`“${v}” is not a number`),large:L('nombre trop grand','number too large')})[k]}
function refusal(q){const no=L(' Rien n’a été noté : les graphiques montrent toujours ',' Nothing was scored: the charts still show ')+(D.demo?L('l’exemple.','the example.'):L('vos lignes précédentes.','your previous rows.'));
 return({few:()=>L(`Il faut au moins 10 lignes de deux nombres, mesure puis prévision. ${q.n?rowsOf(q.n)+(q.n>1?' sont lisibles':' est lisible'):'Aucune n’est lisible'}`,`At least 10 rows of two numbers are needed, reading then forecast. ${q.n?rowsOf(q.n)+(q.n>1?' are':' is')+' readable':'None is readable'}`)+(q.bad.length?' ('+reason(q.bad[0])+').':'.'),
  many:()=>L(`${G.f(q.n,0)} lignes : la limite est de 20 000.`,`${G.f(q.n,0)} rows: the limit is 20,000.`),
  comma:()=>L(`Ligne ${q.row} : « ${q.text} » peut être un nombre à virgule ou deux nombres. Séparez les colonnes par un point-virgule.`,`Row ${q.row}: “${q.text}” may be one decimal number or two numbers. Separate the columns with a semicolon.`),
  space:()=>L(`Ligne ${q.row} : « ${q.text} » peut se lire de deux façons. Séparez les colonnes par un point-virgule.`,`Row ${q.row}: “${q.text}” can be read in two ways. Separate the columns with a semicolon.`),
  thousand:()=>L(`Ligne ${q.row} : « ${q.text} » peut être un nombre à virgule ou un millier. Écrivez les milliers sans virgule, ou les décimales avec un point.`,`Row ${q.row}: “${q.text}” may be a decimal number or thousands. Write thousands without a comma, or decimals with a point.`)})[q.error]()+no}
function use(){const q=read(field.value);if(q.error){tell(refusal(q),false);return}
 q.unit=unit.value.trim();cancelAnimationFrame(anim);stop();setData(q);S.go=null;S.b=0;S.s=0;probe=null;draw(true);
 const lost=q.bad.length?L(`, ${q.bad.length} laissée${q.bad.length>1?'s':''} de côté (${q.bad.slice(0,3).map(reason).join(' ; ')}${q.bad.length>3?' ; etc.':''})`,`, ${q.bad.length} left out (${q.bad.slice(0,3).map(reason).join('; ')}${q.bad.length>3?'; etc.':''})`):'';
 const e=Z.bias,head=L(`${rowsOf(q.X.length)} notée${q.X.length>1?'s':''}`,`${rowsOf(q.X.length)} scored`)+(q.swap?L(' (prévision d’abord, d’après les titres)',' (forecast first, as the titles say)'):q.titles?L(` (ligne ${q.titles} : titres)`,` (row ${q.titles}: titles)`):'')+lost;
 S.note='<b>'+L('Votre prévision, telle quelle.','Your forecast, as it is.')+'</b> '+esc(head)+L(`. MAE ${G.k(Z.mae)}${esc(G.U)}, biais ${e>0?'+':''}${G.k(e)}. Annoncez une incertitude avec le curseur : la note baisse, puis remonte.`,`. MAE ${G.k(Z.mae)}${esc(G.U)}, bias ${e>0?'+':''}${G.k(e)}. Announce an uncertainty with the slider: the score goes down, then up again.`);
 draw(true);tell(head+L(`. MAE ${G.k(Z.mae)}${G.U}.`,`. MAE ${G.k(Z.mae)}${G.U}.`),true);root.scrollIntoView({behavior:still?'auto':'smooth'})}
function adjust(){S.go=null;S.note='<b>'+L('Réglé sur ces mêmes lignes.','Tuned on these same rows.')+'</b> '+L(`Décalage ${G.g(B.b)}, incertitude ${G.g(B.s)}${esc(G.U)}. Cette note est flattée : pour un vrai test, réglez sur le passé, puis notez de nouvelles lignes.`,`Offset ${G.g(B.b)}, uncertainty ${G.g(B.s)}${esc(G.U)}. This score is flattered: for a real test, tune on past data, then score new rows.`);speak(sayText);glide(B.b,B.s);root.scrollIntoView({behavior:still?'auto':'smooth'})}
function table(){                                                                           // same rule and same function as the page, at full precision
 const v=S.level,h=scores(D,S.b,S.s,v).h,u='"'+D.unit.replace(/"/g,'""')+'"',on=S.s>0;
 return'row,reading,forecast,unit,absolute_error,offset,adjusted_forecast,adjusted_absolute_error,uncertainty_sd,lower_'+v+',upper_'+v+',inside_'+v+',crps\r\n'+D.Y.map((y,i)=>{const x=D.X[i],c=x+S.b;return[D.src[i],y,x,u,abs(x-y),S.b,c,abs(c-y),S.s,on?c-h:'',on?c+h:'',on?+(side(c,h,y)===0):'',crps(c-y,S.s)].join(',')}).join('\r\n')+'\r\n'}
function stop(){cancelAnimationFrame(film);film=0;upto=undefined;$('.lab-film').textContent=L('▶ Remplir l’aire','▶ Fill the area')}
root.addEventListener('input',e=>{const id=e.target.id;if(id==='lab-b'||id==='lab-s'){cancelAnimationFrame(anim);stop();S[id.slice(4)]=+e.target.value;free();redraw()}if(id==='lab-t'){S[id.slice(4)]=+e.target.value;redraw()}if(id==='lab-data'||id==='lab-unit')tell(L('Texte modifié. Cliquez sur « Noter ces lignes » pour mettre les graphiques à jour.','Text changed. Click “Score these rows” to update the charts.'),false)});
root.addEventListener('click',e=>{
 const b=e.target.closest('button');if(!b)return;
 if(b.dataset.go)goto(+b.dataset.go);
 else if(b.classList.contains('lab-best')){free();glide(S.b,Math.round(C.s/D.step)*D.step)}
 else if(b.dataset.hour){S.i=clamp(S.i+ +b.dataset.hour,0,D.Y.length-1);probe=null;stop();hour();redraw()}
 else if(b.dataset.level){S.level=+b.dataset.level;S.note='';speak(()=>L(`Bande à ${S.level}${G.pc}. `,`${S.level}% band. `)+$('[data-l=picp]').textContent);redraw()}
 else if(b.dataset.q){S.q=+b.dataset.q;redraw()}
 else if(b.classList.contains('lab-film')){if(film){stop();redraw();return}probe=null;const[a,z]=G.dom,t0=performance.now(),ms=still?1:4200;b.textContent=L('■ Arrêter','■ Stop');(function run(t){const u=clamp((t-t0)/ms,0,1);upto=a+(z-a)*u;draw();if(u<1)film=requestAnimationFrame(run);else{stop();draw()}})(t0)}
 else if(b.classList.contains('lab-use'))use();
 else if(b===fit)adjust();
 else if(b.classList.contains('lab-demo')){field.value=sample;unit.value=DEMO.unit;setData(DEMO);tell('',true);goto(1)}
 else if(b===csv){const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([table()],{type:'text/csv'}));a.download='scores.csv';document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),3000)}
});
const hour=()=>speak(()=>hourName(S.i)+'. '+$('[data-k=step] .lab-cap').textContent+' '+$('[data-k=area] .lab-cap').textContent);
// slide over the charts: pick an hour, read a gap, choose an uncertainty
// with a finger, wait for a sideways movement or a tap: a finger that only scrolls the page changes nothing
const hold=(el,at,over)=>{let on=false,wait=null;el.addEventListener('pointerdown',e=>{if(e.pointerType==='touch'){wait=e.clientX;return}on=true;el.setPointerCapture(e.pointerId);at(e)});
 el.addEventListener('pointermove',e=>{if(wait!==null&&abs(e.clientX-wait)>7){wait=null;on=true}if(on||over&&e.pointerType==='mouse')at(e)});el.addEventListener('pointerup',e=>{if(wait!==null)at(e);wait=null;on=false});el.addEventListener('pointercancel',()=>{wait=null;on=false})};
const touch=(sel,fn,leave)=>{const el=$(sel);hold(el,e=>{const r=el.getBoundingClientRect();fn(e.clientX-r.left,r.width,e)},!!leave);if(leave)el.addEventListener('pointerleave',e=>{if(e.pointerType==='mouse')leave()})};
// pull the forecast sideways in the first picture, an edge of the band in the second; pick a day in the row of areas
const pull=(id,fn)=>{const el=$(`[data-k=${id}] .lab-svg`);hold(el,e=>{cancelAnimationFrame(anim);if(film)stop();const q=G.rows(el.clientWidth),v=q.A+(q.Z-q.A)*(e.clientX-el.getBoundingClientRect().left-q.l)/(q.r-q.l),x0=D.same?D.X[0]:0;fn(v-x0);S.b=clamp(Math.round(S.b/D.step)*D.step,-3*D.R,3*D.R);S.s=clamp(Math.round(S.s/D.step)*D.step,0,4*D.R);free();redraw()})};
pull('val',v=>S.b=v);pull('bandc',v=>S.s=abs(v-S.b)/norm(.5+S.level/200));
$('[data-k=days] .lab-svg').addEventListener('click',e=>{const el=e.currentTarget,q=el.getBoundingClientRect(),i=G.grid(el.clientWidth).at(e.clientX-q.left,e.clientY-q.top);if(i>=0&&i!==S.i){S.i=i;probe=null;stop();hour();redraw()}});
touch('[data-k=area] .lab-svg',(x,w)=>{if(film)return;const[a,z]=G.dom;probe=clamp(a+(z-a)*(x-44)/(w-56),a,z);redraw()},()=>{probe=null;redraw()});
touch('[data-k=curve] .lab-svg',(x,w)=>{cancelAnimationFrame(anim);S.s=Math.round(clamp((x-48)/(w-64),0,1)*G.smax/D.step)*D.step;free();redraw()});
$('[data-k=area] .lab-svg').addEventListener('keydown',e=>{const d={ArrowRight:1,ArrowLeft:-1}[e.key];if(e.key==='Escape'){probe=null;redraw()}else if(d&&!film){e.preventDefault();const[a,z]=G.dom;probe=clamp((probe===null?G.c:probe)+d*(z-a)/40,a,z);redraw()}});
$('[data-k=area] .lab-svg').addEventListener('blur',()=>{probe=null;redraw()});
$('[data-k=days] .lab-svg').addEventListener('keydown',e=>{const d={ArrowRight:1,ArrowLeft:-1}[e.key];if(d){e.preventDefault();S.i=clamp(S.i+d,0,D.Y.length-1);hour();redraw()}});
field.value=sample;unit.value=DEMO.unit;
{const d=root.querySelector('details'),open=()=>{if(location.hash==='#'+d.id)d.open=true};addEventListener('hashchange',open);open();for(const a of document.querySelectorAll(`a[href="#${d.id}"]`))a.addEventListener('click',()=>d.open=true)}   // the link of the first lines opens the box
let ww=0;new ResizeObserver(()=>{const w=root.clientWidth;if(w!==ww){ww=w;redraw()}}).observe(root);
setData(DEMO);root.classList.add('live');draw(true);
if('IntersectionObserver'in window){const io=new IntersectionObserver(es=>{near=near||{};for(const e of es)near[e.target.dataset.k]=e.isIntersecting},{rootMargin:'160px'});for(const t of $$('[data-k]'))io.observe(t)}
})();
