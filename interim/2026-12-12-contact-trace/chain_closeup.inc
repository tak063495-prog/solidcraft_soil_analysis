<h3 style="margin:16px 0 4px">基準付近を拡大</h3>
<div id="closeup" aria-live="polite"></div>
<div class="actions sub"><span>0</span><span>1 倍</span><span>2 倍</span></div>
<p class="sub" id="passNote"></p>
<!-- JavaScript -->
 const rows=step===841?[['初回の補正',data.initial[r.side],'#ad6012'],['追加補正後',r.after,'#007367']]:[['今回も補正',r.after,'#007367']];
 const closeup=el('closeup');
 closeup.replaceChildren();
 for(const [label,[lo,hi],color] of rows){
   const text=document.createElement('div');
   text.style.color=color;
   text.textContent=label+'　'+ratio(lo)+' 〜 '+ratio(hi,true)+' 倍';
   const rail=document.createElement('div');
   rail.style.cssText='position:relative;height:13px;margin:9px 0;background:#e7eef0;border-radius:3px';
   const bar=document.createElement('div');
   bar.style.cssText='position:absolute;height:100%;border-radius:3px;background:'+color+';left:'+lo/2e6+'%;width:'+(hi-lo)/2e6+'%';
   const line=document.createElement('i');
   line.style.cssText='position:absolute;left:50%;height:19px;top:-3px;border-left:2px solid #112839';
   rail.append(bar,line);closeup.append(text,rail);
 }
 el('passNote').textContent=step===841?'最初の 3 回の補正では区間が基準をまたぐため判定保留。さらに 3 回補正すると上限が基準を下回りました。節点の図と CSV は追加補正後の値です。':'黒線までが基準の 1 倍です。上の図とは横軸の倍率が異なります。';
