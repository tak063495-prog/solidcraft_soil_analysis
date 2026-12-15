// Compare two independently calculated columns. Each level has the same four x,y positions.
const profile=(()=>{
  const panel=$("profiles"),base=$("baseCase"),load=$("baseTick"),metric=$("profileMetric"),point=$("profilePoint");
  const plot=$("profilePlot"),locations=["mean","0","1","2","3"];
  const sizes=["surface","interface","bottom","upper_layer","lower_layer"];
  const reference=(k,i)=>catalog.cases[k][Number(i)-1];
  const label=(k,i)=>(k==="Column"?"01":"02")+" · "+(Number(i)/4).toFixed(2)+" kPa";
  const fmt=x=>x===0?"0":(Math.abs(x)<.00001?x.toExponential(2):x.toFixed(5));
  const part=/^#(Column|MccColumn)\/([1-9]|1\d|20)\/from\/(Column|MccColumn)\/([1-9]|1\d|20)\/(loaded|remaining|rebound)\/(mean|[0-3])$/;
  const plain=/^#(Column|MccColumn)\/([1-9]|1\d|20)$/;
  load.replaceChildren(...catalog.cases.Column.map((row,i)=>new Option(row.pressure_kpa.toFixed(2)+" kPa",i+1)));
  function preset(k,i){base.value=k;load.value=i}
  function restore(m){
    preset(m[3],m[4]);metric.value=m[5];point.value=m[6];panel.open=true;
  }
  const saved=part.exec(location.hash);
  if(saved)restore(saved);
  else preset(cases[1-cases.indexOf(sample)],tick);
  function levels(row,key,p){
    const plane=v=>[8,4,0].map(i=>p==="mean"?v.slice(i,i+4).reduce((s,x)=>s+x,0)/4:v[i+Number(p)]);
    const [a,b]=row.profile_mm.map(plane);
    const u=key==="loaded"?a:key==="remaining"?b:a.map((v,i)=>v-b[i]);
    return [...u,u[0]-u[1],u[1]-u[2]];
  }
  function compare(a,b,key,p){
    const left=levels(a,key,p),right=levels(b,key,p);
    return left.map((v,i)=>[v,right[i],right[i]-v]);
  }
  function chart(rows){
    plot.replaceChildren();
    const h=(name,props,text)=>{
      const n=document.createElementNS(plot.namespaceURI,name);
      for(const [k,v] of Object.entries(props))n.setAttribute(k,v);
      if(text!==undefined)n.textContent=text;
      plot.append(n);return n;
    };
    const black="#163a42",green="#00685f",orange="#a1431b";
    const series=rows.slice(0,3),values=series.flatMap(r=>r.slice(0,2));
    const min=Math.min(0,...values),max=Math.max(0,...values);
    const x=v=>68+270*(v-min)/(max-min||1),y=i=>48+72*i;
    const text=(x,y,t,anchor="middle")=>h("text",{x,y,"text-anchor":anchor,"font-size":15,fill:black},t);
    text(12,19,"深さ","start");
    text(220,19,metric.selectedOptions[0].text+"（mm）");
    ["地表","0.5 m","1.0 m"].forEach((name,i)=>{
      h("line",{x1:58,x2:351,y1:y(i),y2:y(i),stroke:"#ccdcd8"});
      text(49,y(i)+5,name,"end");
    });
    for(let i=0;i<=4;i++){
      const v=min+(max-min)*i/4;
      h("line",{x1:x(v),x2:x(v),y1:35,y2:209,stroke:"#dce6e2","stroke-dasharray":"3 3"});
      text(x(v),227,v.toFixed(3));
    }
    for(const j of [0,1]){
      const c=j?green:orange;
      h("polyline",{points:series.map((r,i)=>x(r[j])+","+y(i)).join(" "),fill:"none",stroke:c,"stroke-width":2.6,"stroke-dasharray":j?"none":"5 4"});
      series.forEach((r,i)=>{
        const a=x(r[j]),b=y(i);
        const node=j?h("circle",{cx:a,cy:b,r:4.7,fill:c,stroke:"white"}):h("rect",{x:a-6,y:b-6,width:12,height:12,stroke:c,fill:"white","stroke-width":2});
        const title=document.createElementNS(plot.namespaceURI,"title");
        title.textContent=(j?"比較先 ":"基準 ")+fmt(r[j])+" mm";node.append(title);
      });
    }
  }
  function download(a,b){
    const lines=["base_case,base_kpa,case,kpa,metric,position,x_m,y_m,quantity,base_mm,target_mm,difference_mm"];
    for(const key of fields)for(const p of locations){
      const coords=p==="mean"?["",""]:[Number(p)%2,Math.floor(Number(p)/2)];
      compare(a,b,key,p).forEach((v,i)=>lines.push([base.value,a.pressure_kpa,sample,b.pressure_kpa,key,p,...coords,sizes[i],...v].join(",")));
    }
    const link=$("profileCsv");
    link.download=sample+"-"+tick+"-minus-"+base.value+"-"+load.value+".csv";
    link.href="data:text/csv;charset=utf-8,"+encodeURIComponent(lines.join("\r\n")+"\r\n");
  }
  function update(){
    const hash="#"+sample+"/"+tick+(panel.open?"/from/"+[base.value,load.value,metric.value,point.value].join("/"):"");
    if(location.hash!==hash){
      try{history.replaceState(null,"",hash)}catch{location.hash=hash}
    }
    if(!panel.open)return;
    const a=reference(base.value,load.value),b=reference(sample,tick);
    const rows=compare(a,b,metric.value,point.value);
    const rebound=metric.value==="rebound";
    $("profileLine").replaceChildren();
    for(const [i,t] of ["基準　"+label(base.value,load.value),"比較先　"+label(sample,tick)].entries()){
      const n=document.createElement(i?"strong":"span");
      n.textContent=t;
      if(i)$("profileLine").append("　→　");
      $("profileLine").append(n);
    }
    const table=$("profileTable").tBodies[0];table.replaceChildren();
    const names=["地表","層境界","底面","上層","下層"];
    rows.forEach((values,i)=>{
      const tr=table.insertRow(),th=document.createElement("th");
      th.textContent=names[i];th.scope="row";tr.append(th);
      values.forEach((v,j)=>{
        const cell=tr.insertCell();
        cell.title=String(v);cell.textContent=(j===2&&v>0?"+":"")+fmt(v);
      });
    });
    $("profileUnits").textContent="層境界は地表から 0.5 m、底面は 1 m。上層と下層の行は、"+(rebound?"除荷に伴う層厚の増加量":"各層の短縮量")+"（上端の値 − 下端の値）を表します。";
    $("baseReport").href=a.report+"?step="+(metric.value==="loaded"?1:2);
    chart(rows);download(a,b);
  }
  for(const el of [base,load,metric,point])el.onchange=update;
  panel.ontoggle=update;
  $("profileGo").onclick=e=>{
    e.preventDefault();
    panel.open=true;update();panel.scrollIntoView({block:"start"});
    panel.querySelector("summary").focus({preventScroll:true});
  };
  $("profileMatch").onclick=()=>{preset(cases[1-cases.indexOf(sample)],tick);update()};
  $("profilePin").onclick=()=>{preset(sample,tick);update()};
  $("profileSwap").onclick=()=>{
    const k=base.value,i=Number(load.value);preset(sample,tick);select(k,i);
  };
  window.addEventListener("hashchange",()=>{
    const m=part.exec(location.hash)||plain.exec(location.hash);
    if(!m)return;
    if(m[3])restore(m);else panel.open=false;
    select(m[1],Number(m[2]));
  });
  if(saved)requestAnimationFrame(()=>panel.scrollIntoView({block:"start"}));
  return {update};
})();
