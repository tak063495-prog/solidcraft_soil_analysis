"""Build the offline C-01 point and increment explorer from a verified report."""

import argparse
import json
import math
from pathlib import Path

from opening_force import HERE, LEVELS, read, require, sha

PAGE = r"""<!doctype html>
<html lang="ja"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>開離前の反力差を調べる｜SolidCraft C-01</title>
<style>
*{box-sizing:border-box}body{margin:auto;background:#f1f5f5;color:#173646;font:15px/1.65 system-ui,"Yu Gothic",sans-serif;
font-variant-numeric:tabular-nums;max-width:1140px;padding:22px}
h1,h2,p{margin:0 0 .5rem}h1{font-size:clamp(22px,3vw,32px);letter-spacing:.02em}h2{font-size:17px}
small,.muted{color:#4a6775;font-size:13px}
header,article{padding:19px 22px;background:white;border:1px solid #d4e0e1;border-radius:12px}
header{border-top:4px solid #156f6c}header strong{letter-spacing:.08em;color:#086b66;font-size:12px}
section{display:grid;grid-template-columns:1.25fr 1fr;gap:14px;margin:14px 0}
.controls{display:flex;align-items:center;gap:10px;flex-wrap:wrap}
button,select{font:inherit;font-weight:600;color:#075d60;border:1px solid #adccca;background:#f4faf9;border-radius:7px;min-height:38px;padding:5px 11px;cursor:pointer}
button:hover,select:hover{background:#e6f5f1}button:focus-visible,select:focus-visible,input:focus-visible{outline:3px solid #3b82bb}
#export{margin-left:auto;background:#136a66;color:white}
.grid{display:grid;grid-template-columns:repeat(14,1fr);gap:2px;margin:12px 0}
.bar{min-width:0;font-size:13px;padding:0;border:1px solid transparent;background:#eef3f5;display:grid;grid-template-rows:176px 24px;overflow:hidden}
.bar span{position:relative;width:100%;background:linear-gradient(transparent 49.7%,#94a8b1 49.7% 50.3%,transparent 50.3%)}
.bar i{position:absolute;left:19%;width:62%;min-height:1px;border-radius:2px}
.bar[aria-pressed=true]{outline:2px solid #153c55;background:#dce9ec;color:#122d40}
.neg{color:#a33018}.pos{color:#006c67}
input{accent-color:#096d68;width:100%;height:25px}output{font-weight:bold}
#point{font-size:17px}#detail{background:#f2f6f7;padding:12px;border-radius:7px;margin:10px 0}
table{border-collapse:collapse;width:100%;font-size:14px}td,th{padding:6px 3px;text-align:right;border-bottom:1px solid #d6e2e4}
th:first-child,td:first-child{text-align:left}th{color:#44616f;font-size:13px}
#map{width:100%;display:block;max-height:410px;touch-action:manipulation}g.mark{cursor:pointer}
g.mark:focus-visible .ring{stroke:#174e96;stroke-width:3px}
article{min-width:0}.total{font-size:20px;font-weight:bold}.legend{font-size:13px}
@media(max-width:760px){body{padding:9px;font-size:14px}section{display:block}article,header{padding:13px}article{margin:9px 0}#export{margin:0}.bar{font-size:11px}td,th{font-size:12px}button,select{font-size:13px}.controls{gap:6px}}
</style>
<header>
<strong>SOLIDCRAFT　/　C-01　開離量 75%</strong>
<h1>開離前の反力差を調べる</h1>
<p id="intro"></p>
<p>粗い側と細かい側の反力差をそれぞれ二乗して合計し、粗い側から細かい側を引いた値を D とします。図は設定変更による D の変化を滑りの発生区間と反力を観測した時点に分けて示します。</p>
<div class="controls"><label for="mode">集計</label>
<select id="mode"><option value="generated">滑りが変わった区間</option><option value="observed">反力に現れた時点</option></select>
<button id="worst">最も低下した標本</button><button id="export">全点の CSV を保存</button></div>
</header>
<section>
<article>
<h2>全 32 点の寄与 <span class="muted">／ mN²</span></h2>
<div class="legend"><b class="pos">上向き ＋ D が増加</b>　<b class="neg">下向き − D が減少</b></div>
<div id="bars" class="grid"></div>
<label for="sample"><output id="at"></output></label><input type="range" min="1" id="sample" step="1">
<p class="total" id="sum" aria-live="polite"></p>
<p class="muted" id="explain"></p>
<table><thead><tr><th>水準</th><th>受理数</th><th>変更後</th><th>寄与 mN²</th></tr></thead><tbody id="levels"></tbody></table>
<p class="muted">受理数は直前の標本から今回の標本までの全体増分数です。全点が開離した後の標本は図から省いています。</p>
</article>
<article>
<h2>接触面を上から見る <span class="muted">／ m</span></h2>
<p class="legend">円の面積は寄与の絶対値に比例します。× は開離済み、外枠は選択した点です。</p>
<svg viewBox="-32 -15 410 403" id="map" aria-label="接触面上の積分点">
<rect x="0" y="0" width="350" height="350" fill="#f6fafb" stroke="#9ab3ba"/>
<path d="M0 350 L350 0 M175 0 V350 M0 175 H350" stroke="#c2d0d4" stroke-dasharray="5 3"/>
<g font-size="13" fill="#345361"><text x="-23" y="8">1</text><text x="-23" y="177">Y</text><text x="-23" y="354">0</text><text x="0" y="372">0</text><text x="172" y="372">X</text><text x="345" y="372">1</text></g>
<g id="markers"></g></svg>
<div class="controls"><label for="point">積分点</label><select id="point"></select><button id="peak">絶対値が最大の点</button></div>
<div id="detail" aria-live="polite"></div>
</article></section>
<article>
<h2>読み方</h2>
<p id="note"></p>
<p class="muted">単位は mN²。各寄与は 3 水準の同じ載荷座標で求めた内積です。符号は D が増減する向きを示します。個々の点の力や、厳密解からの誤差を示す値ではありません。積分点の番号は 0 から始まります。</p>
</article>
<script type="application/json" id="data">@@REPORT@@</script>
<script>
"use strict";
const $=s=>document.getElementById(s);
const model=JSON.parse($("data").textContent), P=model.points, S=model.before_separation;
const keys=["generated","observed"], add=a=>a.reduce((s,v)=>s+v,0);
const fmt=(v,d=3)=>(v>0?"+":"")+v.toFixed(d), color=v=>v<0?"#ba4425":"#0c8179";
const totals=Object.fromEntries(keys.map(k=>[k,S.map(s=>add(s[k+"_by_level"]))]));
const maxBar=Math.max(1e-15,...Object.values(totals).flat().map(Math.abs));
const maxDot=Math.max(1e-15,...P.flatMap(p=>keys.flatMap(k=>p[k].map(Math.abs))));
const variant=model.variant, control=variant==="matched"?"局所分割の下限を再接触と同じ値に引き上げた場合":"開離前にも滑りを重くした場合";
$("intro").textContent=control+"の D は "+fmt(model.margin[0])+" → "+fmt(model.margin[1])+" mN²。";
$("note").textContent="図に含めていない自由成分の寄与は合計 "+fmt(add(model.free_residual_by_level),6)+" mN² です。滑りの発生区間で集計しても反力の観測時点で集計しても、全期間の寄与は同じです。";
$("sample").max=S.length;
P.forEach((p,i)=>$("point").add(new Option(i,i)));
S.forEach((s,i)=>{
 const btn=document.createElement("button");
 btn.className="bar";
 btn.innerHTML="<span><i></i></span>"+s.sample;
 btn.onclick=()=>draw(i);
 $("bars").append(btn);
});
const svg=(tag,props,parent)=>{
 const n=document.createElementNS("http://www.w3.org/2000/svg",tag);
 Object.entries(props).forEach(([k,v])=>n.setAttribute(k,v));
 parent.append(n);return n;
};
const marks=P.map((p,q)=>{
 const [x,y]=p.position_m;
 const g=svg("g",{class:"mark",transform:"translate("+350*x+" "+350*(1-y)+")",role:"button",tabindex:0},$("markers"));
 svg("circle",{r:13,fill:"transparent"},g);
 svg("circle",{class:"ring",r:13,stroke:"none","stroke-width":2,fill:"none"},g);
 svg("circle",{class:"dot"},g);
 svg("path",{d:"M-4 -4L4 4M-4 4L4 -4",stroke:"#62757f","stroke-width":1.8},g);
 g.onclick=()=>choose(q);
 g.onkeydown=e=>{if(e.key==="Enter"||e.key===" "){e.preventDefault();choose(q)}};
 return g;
});
function choose(q){
 $("point").value=q;
 const i=Number($("sample").value)-1,k=$("mode").value;
 const p=P[q],value=p[k][i], [x,y]=p.position_m;
 marks.forEach((g,j)=>{
   g.querySelector(".ring").setAttribute("stroke",j===q?"#102f4a":"none");
   g.setAttribute("aria-pressed",q===j);
 });
 $("detail").innerHTML="<b>積分点 "+q+"　"+fmt(value,5)+" mN²</b><br>X "+x.toFixed(4)+" m　Y "+y.toFixed(4)+" m<br>最初に開離した標本 "+p.first_open_sample+"　"+(i+1<p.first_open_sample?"接触中":"開離済み");
}
function peak(){
 const k=$("mode").value,i=Number($("sample").value)-1;
 const abs=P.map(p=>Math.abs(p[k][i]));
 choose(abs.indexOf(Math.max(...abs)));
}
function draw(i){
 const k=$("mode").value,t=totals[k],s=S[i],through=k==="generated";
 $("sample").value=i+1;
 $("at").textContent=(through?"標本 "+i+" → "+(i+1):"標本 "+(i+1))+"　接触中 "+s.closed+" / "+P.length+" 点";
 $("explain").textContent=through?"この区間で生じた滑り差が後の標本に及ぼす寄与も含みます。標本 0 はせん断の終了時点です。":"この標本の反力差に対する、それまでに累積した滑り差の寄与です。";
 $("sum").textContent=fmt(t[i],5)+" mN²";
 $("sum").className="total "+(t[i]<0?"neg":"pos");
 Array.from($("bars").children).forEach((b,j)=>{
   const v=t[j],h=49*Math.abs(v)/maxBar;
   b.setAttribute("aria-pressed",j===i);
   b.title="標本 "+(j+1)+"　"+fmt(v,5)+" mN²";
   b.setAttribute("aria-label",b.title);
   const f=b.querySelector("i");
   f.style.cssText="top:"+(v<0?50:50-h)+"%;height:"+h+"%;background:"+color(v);
 });
 $("levels").innerHTML=model.levels.map((n,j)=>"<tr><td>N"+n+"</td><td>"+s.accepted.original[j]+"</td><td>"+s.accepted[variant][j]+"</td><td>"+fmt(s[k+"_by_level"][j],4)+"</td></tr>").join("");
 marks.forEach((g,j)=>{
   const p=P[j],v=p[k][i],closed=i+1<p.first_open_sample;
   g.setAttribute("aria-label","積分点 "+j+"　"+fmt(v,5)+" mN²");
   const dot=g.querySelector(".dot");
   dot.setAttribute("fill",color(v));dot.setAttribute("stroke",closed?"#466473":"none");
   dot.setAttribute("r",closed?11*Math.sqrt(Math.abs(v)/maxDot):0);
   g.querySelector("path").style.display=closed?"none":"";
 });
 choose(Number($("point").value));
}
function worst(){
 const t=totals[$("mode").value];
 draw(t.indexOf(Math.min(...t)));peak();
}
$("point").onchange=()=>choose(Number($("point").value));
$("sample").oninput=e=>draw(Number(e.target.value)-1);
$("mode").onchange=()=>draw(Number($("sample").value)-1);
$("worst").onclick=worst;
$("peak").onclick=peak;
$("export").onclick=()=>{
 const h="variant,sample,point,x_m,y_m,closed,observed_mN2,generated_mN2,N256_before,N512_before,N1024_before,N256_after,N512_after,N1024_after";
 const lines=S.flatMap((s,i)=>P.map(p=>[variant,s.sample,p.point_zero_based,...p.position_m.slice(0,2),Number(s.sample<p.first_open_sample),p.observed[i],p.generated[i],...s.accepted.original,...s.accepted[variant]].join(",")));
 const href=URL.createObjectURL(new Blob([[h,...lines,""].join("\r\n")],{type:"text/csv;charset=utf-8"}));
 const a=document.createElement("a");a.href=href;a.download="opening-force-"+variant+".csv";a.click();
 setTimeout(()=>URL.revokeObjectURL(href),2000);
};
worst();
</script></html>
"""


def render(record):
    label = record["variant"]
    require(
        label in ("matched", "opening_slip")
        and tuple(record["levels"]) == tuple(LEVELS),
        "unknown trial",
    )
    report = HERE / ("matched.json" if label == "matched" else "opening-slip.json")
    require(
        sha(report) == record["study_sha256"] and record["unit"] == "mN^2",
        "wrong source",
    )
    metrics = read(report)["changes"]["reaction"]["open"]
    rows = record["before_separation"]
    points = record["points"]
    require(
        len(points) == 32
        and len(rows) > 0
        and [p["point_zero_based"] for p in points] == list(range(32)),
        "missing points",
    )
    for name, value in zip(("original", label), record["margin"], strict=True):
        m = metrics[name]
        require(
            math.isclose(
                value,
                1e12 * (m["coarse_norm"] ** 2 - m["fine_norm"] ** 2),
                rel_tol=1e-10,
                abs_tol=1e-10,
            ),
            "different margin",
        )
    for key in ("observed", "generated"):
        total = 0.0
        for j, s in enumerate(rows):
            require(
                s["sample"] == j + 1
                and s["closed"] == sum(p["first_open_sample"] > j + 1 for p in points),
                "contact mismatch",
            )
            v = sum(s[key + "_by_level"])
            require(
                math.isclose(v, sum(p[key][j] for p in points), abs_tol=1e-10),
                "different point contributions",
            )
            total += v
        delta = record["margin"][1] - record["margin"][0]
        require(
            abs(total + sum(record["free_residual_by_level"]) - delta) < 1e-4,
            "unbalanced margin",
        )
    body = json.dumps(record, separators=(",", ":"), allow_nan=False).replace(
        "<", r"\u003c"
    )
    return PAGE.replace("@@REPORT@@", body).encode("utf-8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    content = render(read(a.source))
    if a.check:
        require(content == a.output.read_bytes(), "different page")
    else:
        with a.output.open("xb") as stream:
            stream.write(content)
