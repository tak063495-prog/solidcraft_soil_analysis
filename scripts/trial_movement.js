// Compare the same node IDs in two verified displacement fields.
// A quadratic tetrahedron's six edge nodes determine the curved edges.
const movement=(()=>{
  const picker=$("moveNode"),field=$("moveField"),view=$("moveView"),scale=$("moveScale");
  const plot=$("deform"),dims="xyz",defaults=["norm","iso","auto"];
  let sample,mesh,edges,peer,from,to,selected=0,peak,changes,manual=false;
  const delta=(a,b)=>a.map((v,i)=>b[i]-v);
  const mm=a=>a.map(x=>1000*x);
  const length=v=>Math.hypot(...v);
  const num=x=>x===0?"0":(Math.abs(x)<0.0001?x.toExponential(3):String(+x.toPrecision(6)));
  const label=i=>pad(i)+" "+(names[sample.frames[i].name]||sample.frames[i].name);
  function save(id,name,headers,rows){
    const a=$(id);
    a.download=sample.id+"-"+name+".csv";
    a.href="data:text/csv;charset=utf-8,"+encodeURIComponent([headers,...rows.map(r=>r.join(",")),""].join("\r\n"));
  }
  function configure(s){
    sample=s;
    const raw=Uint8Array.from(atob(s.downloads["mesh.json"]),c=>c.charCodeAt(0));
    mesh=JSON.parse(new TextDecoder().decode(raw));
    picker.replaceChildren(...mesh.nodes.map((_,id)=>new Option("節点 "+id,id)));
    peer=new Map();
    for(const a of mesh.node_sets["Seam:a"]||[]){
      const b=mesh.node_sets["Seam:b"].find(j=>mesh.nodes[a].every((v,k)=>mesh.nodes[j][k]===v));
      if(b!==undefined){peer.set(a,b);peer.set(b,a)}
    }
    const pairs=new Map();
    for(const [i,tet] of mesh.tetrahedra.entries()){
      const mids=mesh.tetrahedra10?.[i].slice(4);
      for(const a of tet)for(const b of tet)if(a<b){
        const mid=mids?.find(j=>mesh.nodes[j].every((x,k)=>2*x===mesh.nodes[a][k]+mesh.nodes[b][k]));
        if(mids&&mid===undefined)throw Error("要素の辺と中間節点が一致しません");
        pairs.set(a+"-"+b,[a,b,mid]);
      }
    }
    edges=[...pairs.values()];
    reset();
  }
  function reset(){
    manual=false;
    [field,view,scale].forEach((s,i)=>s.value=defaults[i]);
  }
  function svg(name,props){
    const n=document.createElementNS(plot.namespaceURI,name);
    for(const [k,v] of Object.entries(props))n.setAttribute(k,v);
    plot.append(n);
    return n;
  }
  function draw(){
    plot.replaceChildren();
    const max=changes[peak].norm;
    const factor=scale.value==="auto"&&max>0?Math.min(1000,Math.max(1,Math.floor(155/max))):1;
    const projected=([x,y,z])=>{
      if(view.value==="xz")return [x,-z];
      if(view.value==="yz")return [y,-z];
      if(view.value==="xy")return [x,-y];
      return [0.8660254*x-0.5*y,0.25*x+0.4330127*y-0.8660254*z];
    };
    const points=mult=>mesh.nodes.map((v,i)=>projected(v.map((x,k)=>
        x+changes[i].a[k]+mult*changes[i].d[k])));
    const base=points(0),end=points(factor);
    const ctrl=(p,a,b,m)=>p[m].map((x,j)=>2*x-(p[a][j]+p[b][j])/2);
    const bounds=[...base,...end];
    for(const p of [base,end])for(const [a,b,m] of edges)if(m!==undefined)bounds.push(ctrl(p,a,b,m));
    const [xs,ys]=[0,1].map(k=>bounds.map(p=>p[k]));
    const x0=Math.min(...xs),y0=Math.min(...ys),w=Math.max(...xs)-x0,h=Math.max(...ys)-y0;
    const fit=Math.min(282/w,244/h);
    const project=([x,y])=>[160+(x-x0-w/2)*fit,139+(y-y0-h/2)*fit];
    const wire=([a,b,m],p)=>{
      const line=m===undefined?"L":"Q"+project(ctrl(p,a,b,m)).join(" ")+" ";
      return "M"+project(p[a]).join(" ")+line+project(p[b]).join(" ");
    };
    svg("path",{d:edges.map(e=>wire(e,base)).join(""),fill:"none",stroke:"#7d919b",
      "stroke-opacity":.72,"stroke-dasharray":"4 4","data-shape":"base"});
    for(const e of edges){
      const on=e.includes(selected);
      svg("path",{d:wire(e,end),fill:"none",stroke:on?"#00665e":"#39656f",
        "stroke-width":on?1.8:1,"stroke-opacity":on ? .94 : .43,"data-shape":"target"});
    }
    const signed=field.value!=="norm",component=dims.indexOf(field.value);
    const values=changes.map(c=>signed?c.d[component]*1000:c.norm);
    const upper=Math.max(...values.map(Math.abs));
    const rgb=v=>{
      const t=upper===0?0:Math.abs(v)/upper;
      const color=signed?(v<0?[28,98,175]:[199,65,24]):[0,107,91];
      return "rgb("+color.map((z,i)=>Math.round([222,231,235][i]*(1-t)+z*t)).join(",")+")";
    };
    const lo=signed?-upper:0;
    $("moveLow").textContent=num(lo);
    $("moveHigh").textContent=num(upper)+" mm";
    $("moveRamp").style.background="linear-gradient(90deg,"+rgb(lo)+","+(signed?rgb(0)+",":"")+rgb(upper)+")";
    const [x1,y1]=project(base[selected]),[x2,y2]=project(end[selected]);
    svg("line",{x1,y1,x2,y2,stroke:"#b8510c","stroke-width":2.8});
    svg("rect",{x:x1-3.5,y:y1-3.5,width:7,height:7,fill:"white",stroke:"#b8510c"});
    for(const i of values.map((_,i)=>i).filter(i=>i!==selected).concat(selected)){
      const [cx,cy]=project(end[i]),active=i===selected;
      const point=svg("circle",{cx,cy,r:active?6:4.1,fill:rgb(values[i]),stroke:active?"#a63c00":"#fff",
        "stroke-width":active?2.5:1.1,"data-id":i,"data-value":values[i]});
      const title=document.createElementNS(plot.namespaceURI,"title");
      title.textContent="節点 "+i+"　"+num(values[i])+" mm";
      point.append(title);
      point.onclick=()=>choose(i);
    }
    const caption=svg("text",{x:160,y:291,"font-size":13,fill:"#335963","text-anchor":"middle"});
    caption.textContent=pad(from)+" → "+pad(to)+"　"+view.selectedOptions[0].text+"　節点 "+selected;
    $("moveFactor").textContent=factor===1?"実寸比で表示。":"変位差を "+factor+" 倍に拡大。";
    plot.dataset.factor=factor;
  }
  function render(){
    picker.value=selected;
    const r=changes[selected];
    const canSwitch=peer.has(selected);
    $("movePeer").hidden=peer.size===0;
    $("movePeer").disabled=!canSwitch;
    $("movePeer").textContent=canSwitch?"反対側の節点 "+peer.get(selected)+" へ":"反対側へ（接触面のみ）";
    $("moveMax").textContent="最大 "+num(changes[peak].norm)+" mm　節点 "+peak;
    const info=$("moveHeadline");
    info.replaceChildren();
    add("strong",info,"節点 "+selected+" の移動量　"+num(r.norm)+" mm");
    add("span",info,"入力座標 ("+mesh.nodes[selected].join(", ")+") m");
    const body=$("moveTable").tBodies[0];
    body.replaceChildren();
    for(let k=0;k<3;k++){
      const tr=add("tr",body);
      add("th",tr,"XYZ"[k]).scope="row";
      for(const v of [r.a[k],r.b[k],r.d[k]])add("td",tr,num(1000*v)).title=String(1000*v);
    }
    draw();
    const rows=sample.displacements_m.map((u,i)=>{
      const diff=mm(delta(r.a,u[selected]));
      return [sample.id,selected,from,i,sample.frames[i].name,...mm(u[selected]),...diff,length(diff)];
    });
    const highest=Math.max(...rows.map(row=>row.at(-1)));
    const history=$("moveHistory");
    history.replaceChildren();
    rows.forEach((row,i)=>{
      const button=add("button",history);
      button.type="button";
      button.title=label(i)+"　"+row.at(-1)+" mm";
      button.setAttribute("aria-label",button.title);
      add("span",button,pad(i));
      const bar=add("i",button);
      bar.style.width=(highest>0?100*row.at(-1)/highest:0)+"%";
      if(i===to)bar.style.background="#007665";
      add("b",button,num(row.at(-1)));
      button.onclick=()=>{manual=true;stage(sample,i);$("moveHistory").children[i].focus({preventScroll:true})};
    });
    pressed("moveHistory",to);
    save("historyCsv","node-"+selected+"-from-"+pad(from),
      "sample,node,from_index,stage_index,stage,ux_mm,uy_mm,uz_mm,dx_mm,dy_mm,dz_mm,distance_mm",rows);
  }
  function choose(i){
    if(!Number.isInteger(i)||i<0||i>=changes.length)return;
    selected=i;manual=true;render();track(sample,to,true);
  }
  picker.onchange=()=>choose(Number(picker.value));
  for(const menu of [field,view,scale])menu.onchange=()=>choose(selected);
  $("movePeak").onclick=()=>choose(peak);
  $("movePeer").onclick=()=>choose(peer.get(selected));
  return {
    fragment(){
      return manual?"/node/"+[selected,field.value,view.value,scale.value].join("/"):"";
    },
    restore(value){
      reset();selected=peak;
      if(value){
        const [id,...values]=value.split("/");
        const menus=[field,view,scale];
        if(values.length===3&&changes.some((_,i)=>String(i)===id)&&
            menus.every((menu,j)=>[...menu.options].some(o=>o.value===values[j]))){
          selected=Number(id);manual=true;
          menus.forEach((menu,j)=>menu.value=values[j]);
        }
      }
      render();
    },
    update(s,a,b){
      if(s!==sample)configure(s);
      from=a;to=b;
      const fields=sample.displacements_m;
      changes=fields[from].map((v,i)=>{
        const next=fields[to][i],d=delta(v,next);
        return {a:v,b:next,d,norm:length(mm(d))};
      });
      peak=changes.reduce((p,r,i)=>r.norm>changes[p].norm?i:p,0);
      if(!manual)selected=peak;
      const rows=changes.map((r,i)=>[s.id,a,b,i,...mesh.nodes[i],...mm(r.a),...mm(r.b),...mm(r.d),r.norm]);
      save("moveCsv","nodes-"+pad(b)+"-minus-"+pad(a),
        "sample,from_index,to_index,node,x_m,y_m,z_m,from_x_mm,from_y_mm,from_z_mm,to_x_mm,to_y_mm,to_z_mm,dx_mm,dy_mm,dz_mm,distance_mm",rows);
      render();
    }
  };
})();
