// Both sides use the same checked frames as the main chart and detailed reports.
const quickGuide=(()=>{
 const row=(id,i)=>[samples.findIndex(s=>s.id===id),i];
 const pairs=[
  ["除荷で元の高さに戻るか",row("Column",0),row("Column",2),"min_total_z_mm","鉛直変位の最小値","mm","どちらも節点 11 の値です。負の値は下向きです。除荷後も初期状態よりわずかに下にあります。"],
  ["粘土の除荷後に残る沈下を見る",row("MccColumn",0),row("MccColumn",2),"min_total_z_mm","鉛直変位の最小値","mm","節点 11 で、初期状態から除荷後までの動きを比べます。01 と 02 では材料や要素が異なります。"],
  ["開いた面が再び触れるまで",row("WetCycle",2),row("WetCycle",3),"opening_percent","開離した面積の割合","%","面全体が開いた状態から、再接触で開離した部分がなくなります。下のグラフで最大変位の変化も確認できます。"],
  ["刻みを細かくしたときの変位",row("WetCycle",3),row("WetRefined",3),"max_total_norm_mm","最大節点変位量","mm","03 と、接触の刻みを細かくした 04 の再接触を比べます。この差だけから計算の精度は決まりません。"],
  ["静水圧に戻した後の接触圧",row("SeepageReset",7),row("SeepageReset",8),"effective_contact_kpa","有効接触圧","kPa","復帰と、その直後に静水圧へ戻した工程を比べます。積分点の比較画面で接触面の分布も追えます。"]
 ];
 const choose=$("guidePick");
 pairs.forEach(([title],j)=>choose.add(new Option(pad(j+1)+"　"+title,j)));
 function go(n,side,remember=true){
   const [,a,b,key,metric,unit,note]=pairs[n],p=[a,b][side];
   const focused=$("guide").contains(document.activeElement)?document.activeElement:null;
   $("changes").open=false;
   show(p[0],p[1],false);
   $("guide").hidden=false;$("guideStart").hidden=true;
   choose.value=n;
   $("guidePrev").disabled=n===0;$("guideNext").disabled=n===pairs.length-1;
   $("guideMetric").textContent=metric;
   const values=[a,b].map(([j,i],k)=>{
     const f=samples[j].frames[i],e=$(k?"guideB":"guideA");
     e.setAttribute("aria-pressed",k===side);
     e.querySelector("span").textContent=(k?"B　":"A　")+pad(j+1)+"　"+names[f.name];
     e.querySelector("b").textContent=f[key].toFixed(unit==="%"?1:6)+" "+unit;
     e.onclick=()=>go(n,k);
     return f[key];
   });
   const delta=values[1]-values[0];
   $("guideDelta").textContent="B − A　"+(delta>0?"+":"")+delta.toFixed(unit==="%"?1:6)+(unit==="%"?" ポイント":" "+unit);
   $("guideText").textContent=note;
   $("guidePrev").onclick=()=>go(n-1,0);
   $("guideNext").onclick=()=>go(n+1,0);
   $("guideClose").onclick=()=>{
     show(p[0],p[1]);
     $("guideStart").focus({preventScroll:true});
   };
   if(focused)(focused.disabled?choose:focused).focus({preventScroll:true});
   const hash="#guide/"+(n+1)+"/"+side;
   if(remember&&location.hash!==hash){
     try{history.replaceState(null,"",hash)}catch{location.hash=hash}
   }
 }
 choose.onchange=()=>go(+choose.value,0);
 $("guideStart").onclick=()=>{
   go(0,0);
   choose.focus({preventScroll:true});
   $("viewer").scrollIntoView({block:"start"});
 };
 return {restore(hash){
    if(!hash.startsWith("#guide/"))return false;
    const match=/^#guide\/([1-5])\/([01])$/.exec(hash);
    if(match){
      go(+match[1]-1,+match[2],false);
      $("viewer").scrollIntoView({block:"start"});
    }
    else show(0,undefined,false);
    return true;
 }};
})();
