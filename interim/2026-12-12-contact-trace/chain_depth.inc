#boundsBox{padding:12px 14px;background:#f2f6f8;margin:12px 0;border:1px solid #d8e4e8;border-radius:8px}
#boundsBox h3{margin:0;font-size:17px}
#boundsBox .limitRow{display:grid;grid-template-columns:minmax(140px,1fr) 2fr minmax(7em,auto);align-items:center;gap:10px;margin-top:7px}
#boundsBox .limitRow b{text-align:right;font-size:14px}
#boundsBox .limitRow span{display:block;height:10px;background:#d8e4e8}
#boundsBox .limitRow i{display:block;height:100%;background:#6683ad}
#boundsBox .limitRow.used i{background:#087968}
#boundsBox .limitRow.used{color:#006459;font-weight:600}
#boundsBox p{margin:9px 0 0}
#budgetBars span{overflow:hidden}
#budgetBars i{flex-shrink:0}
#budgetBars button[data-mixed=true] span{position:relative}
#budgetBars button[data-mixed=true] span:after{content:"";position:absolute;left:var(--mixed);top:0;height:100%;border-left:2px solid #112839}
@media(max-width:600px){
 #boundsBox .limitRow{font-size:13px;grid-template-columns:1fr auto;gap:4px}
 #boundsBox .limitRow span{grid-row:2;grid-column:1/-1}
}
<!-- split -->
<div id="boundsBox" hidden>
<h3>同じ補正変位で積分誤差の上限を比べる</h3>
<div id="limitRows"></div>
<p class="sub">基準を 1 倍とした長さです。深さ 4 と 5 は、面をどこまで分けて誤差を集計するかを示します。積分自体の深さは 13〜18 です。採用した上限を緑で示します。</p>
<p id="gain" aria-live="polite"></p>
</div>
<p id="mixNote" hidden></p>
<!-- split -->
function showDepths(r){
 const visible=Array.isArray(r.depths);
 el('boundsBox').hidden=!visible;
 const rows=el('limitRows');rows.replaceChildren();
 if(visible){
  const [four,five]=r.depths;
  for(const [title,value,k] of [['一様な上限',r.former,0],['部分ごとの和',r.patch,1],['内積・深さ 4',four,2],['内積・深さ 5',five,3]]){
   const item=document.createElement('div'),name=document.createElement('strong'),amount=document.createElement('b');
   item.className='limitRow'+(k>=2&&r.terms[1]===value?' used':'');
   name.textContent=title;amount.textContent=times(value)+' 倍';
   const rail=document.createElement('span'),bar=document.createElement('i');
   bar.style.width=Math.min(100,value/1e6)+'%';rail.append(bar);
   item.append(name,rail,amount);rows.append(item);
  }
  el('gain').textContent='深さ 4 と 5 の上限の差は基準の '+times(Math.abs(four-five))+' 倍です。履歴の誤差は別に加えます。';
 }
 el('mixNote').hidden=!r.cross;
 if(r.cross){
   const [sum,patch,mixed]=r.cross;
   el('mixNote').textContent='上限の単純な和は '+times(sum)+' 倍、対向する力の内積を使うと '+times(patch)+' 倍、さらに力の長さで制限すると '+times(mixed)+' 倍です。棒は単純な和を基準まで表示し、途中の縦線と右の数値が判定に使う上限です。';
 }
 for(const b of el('budgetBars').children){
   const t=data.steps.find(s=>s.side===r.side&&s.step===+b.dataset.step);
   b.dataset.mixed=String(!!t.cross);
   if(t.cross)b.style.setProperty('--mixed',t.after[1]/1e6+'%');
 }
}
el('depthStart').onclick=()=>selectStep(850);
el('depthLatest').onclick=()=>selectStep(__LAST__);
