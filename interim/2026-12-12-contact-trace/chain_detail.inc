#budget h2{margin-bottom:4px}
#budget .keys{display:flex;flex-wrap:wrap;gap:6px 18px;color:#365561;margin:12px 0}
#budget .keys span:before{content:"";display:inline-block;width:13px;height:13px;margin-right:6px;border-radius:3px;background:var(--mark);vertical-align:-1px}
#budget .mid{--mark:#106879}
#budget .rad{--mark:#e39a32}
#budget .hist{--mark:#6c58a6}
#values{display:grid;grid-template-columns:repeat(3,1fr);gap:8px;margin:14px 0}
#values div{padding:9px;background:#f4f7f9;border-left:4px solid var(--mark);border-radius:3px}
#values b{display:block;font-size:18px}
#budgetBars{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:4px 20px;grid-auto-flow:column;grid-template-rows:repeat(9,1fr)}
#budgetBars button{display:grid;align-items:center;grid-template-columns:3.5em 1fr 6.3em;padding:6px;gap:7px;border-color:transparent;font-size:14px;text-align:right}
#budgetBars button[aria-pressed=true]{color:#154458;background:#e2f0ef;border-color:#076c62}
#budgetBars button strong{text-align:left}
#budgetBars button span{display:flex;height:14px;background:#e5eaed;border-right:2px solid #0d1629}
#budgetBars i{background:var(--mark)}
#termText{font-size:16px}
#previousBound{margin:11px 0 0;color:#385765}
@media(max-width:820px){
 #budgetBars{grid-template-columns:1fr;grid-auto-flow:row;grid-template-rows:auto}
 #values{grid-template-columns:1fr}
 #values div{display:flex;flex-wrap:wrap;justify-content:space-between;align-items:center;gap:6px}
 #values b{font-size:16px}
 #budgetBars button{font-size:13px;padding:6px 1px}
}
<!-- split -->
<section id="budget">
<div class="actions"><h2>補正後の上限を分けて見る</h2><a id="partsCsv" download="C02-parts-830-__LAST__.csv">正負 __PAIRS__ 件の内訳 CSV</a></div>
<p class="sub">力の基準を 1 とした倍率です。補正後に残る力の大きさに、面の積分誤差と、それまでの滑りから引き継いだ誤差を足して上限を求めます。</p>
<div class="row"><button id="flip">反対の載荷方向へ</button><button id="worst">上限が最大の増分へ</button><button id="firstRefine">841 の追加補正</button><button id="secondRefine">846 の追加補正</button></div>
<p id="termText" aria-live="polite"></p>
<div id="values">
<div class="mid">力の中心値の上限<b id="termC"></b></div>
<div class="rad">積分誤差の上限<b id="termQ"></b></div>
<div class="hist">履歴誤差の上限<b id="termH"></b></div>
</div>
<p id="previousBound"></p>
<div class="keys"><span class="mid">中心値</span><span class="rad">積分誤差</span><span class="hist">履歴誤差</span></div>
<p class="sub">棒を選ぶと上の力の区間と節点図も切り替わります。右端の黒線は基準の 1 倍、＊は追加補正をした増分です。</p>
<div id="budgetBars" role="group" aria-label="増分ごとの上限"></div>
<a href="#heading" id="toDetail" style="display:inline-block;margin-top:12px">選択した増分の力と節点図へ ↑</a>
</section>
<!-- split -->
function restartNote(n){
 const [first,extra]=n===841?[3,3]:[6,1];
 return '最初の '+first+' 回の補正では区間が基準をまたぐため判定保留。さらに '+extra+' 回補正すると上限が基準を下回りました。節点の図と CSV は追加補正後の値です。';
}
const times=t=>(t/1e8).toFixed(8);
const restart=r=>data.initial[r.step]?.[r.side];
csv('partsCsv','step,side,center_hi_1e-18,quadrature_hi_1e-18,history_hi_1e-18,total_hi_1e-18,first_lo_1e-18,first_hi_1e-18,previous_quadrature_hi_1e-18',data.steps.map(r=>[
 r.step,r.side,...r.terms,r.after[1],...(restart(r)||['','']),r.former??''
]));
function selectStep(n){
 step=n;
 show();
}
function setBars(){
 for(const r of data.steps.filter(r=>r.side==='plus')){
   const b=document.createElement('button');
   b.dataset.step=r.step;
   const title=document.createElement('strong');
   title.textContent=r.step+(restart(r)?' ＊':'');
   const bar=document.createElement('span');
   bar.setAttribute('aria-hidden','true');
   for(const k of ['mid','rad','hist']){
     const part=document.createElement('i');
     part.className=k;
     bar.append(part);
   }
   b.append(title,bar,document.createElement('b'));
   b.onclick=()=>selectStep(r.step);
   el('budgetBars').append(b);
 }
}
function updateTerms(r){
 const text=(r.side==='plus'?'正側':'負側')+'　増分 '+step;
 el('termText').textContent=text+'　合計 '+times(r.after[1])+' 倍　基準以内';
 for(const [j,key] of ['termC','termQ','termH'].entries())el(key).textContent=times(r.terms[j])+' 倍';
 el('previousBound').textContent=r.former===undefined?'':'この増分では面を分割して誤差を評価し、積分誤差の上限が従来の '+times(r.former)+' 倍から '+times(r.terms[1])+' 倍になりました。いずれも同じ変位に対する評価です。';
 el('previousBound').hidden=r.former===undefined;
 for(const b of el('budgetBars').children){
   const x=data.steps.find(s=>s.side===r.side&&s.step===+b.dataset.step);
   b.setAttribute('aria-pressed',x.step===step);
   b.lastChild.textContent=times(x.after[1]);
   for(const [j,item] of [...b.querySelectorAll('i')].entries())item.style.width=x.terms[j]/1e6+'%';
   b.setAttribute('aria-label','増分 '+x.step+'　合計 '+times(x.after[1])+' 倍'+(restart(x)?'　追加補正あり':''));
 }
}
setBars();
el('flip').onclick=()=>{side.value=side.value==='plus'?'minus':'plus';show()};
el('worst').onclick=()=>selectStep(data.steps.filter(r=>r.side===side.value).reduce((a,b)=>a.after[1]>=b.after[1]?a:b).step);
el('firstRefine').onclick=()=>selectStep(841);
el('secondRefine').onclick=()=>selectStep(846);
el('toDetail').onclick=event=>{event.preventDefault();el('heading').scrollIntoView({block:'start'});el('heading').tabIndex=-1;el('heading').focus({preventScroll:true})};
