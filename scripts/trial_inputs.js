// Read exactly the same embedded files as the three JSON download links.
const inputStage=(()=>{
  const view=$("meshView"),group=$("nodeSet"),node=$("nodeId");
  const setNames={all:"全節点",top:"上面",bottom:"底面",xmin:"X 最小",xmax:"X 最大",ymin:"Y 最小",ymax:"Y 最大","Seam:a":"接触面 A","Seam:b":"接触面 B"};
  let current=null,step=0,mesh,ground,plan,cells,records,layer=0,angle=0;
  const format=n=>String(Number(n.toPrecision(10)));
  const axes="XYZ";
  const choice=(el,items)=>el.replaceChildren(...items.map(([value,text])=>new Option(text,value)));
  function read(sample,file){
    const raw=Uint8Array.from(atob(sample.downloads[file+".json"]),ch=>ch.charCodeAt(0));
    return JSON.parse(new TextDecoder("utf-8",{fatal:true}).decode(raw));
  }
  function condition(){
    const title=names[current.frames[step].name]||current.frames[step].name;
    const target=$("condition"),a=plan.stages[step-1];
    const init=ground.initialization;
    let lines=[];
    if(!a){
      lines.push("初期水位 "+(init.water_level_m===null?"指定なし":init.water_level_m+" m"),
                 "上載圧 "+init.surface_surcharge_kpa+" kPa");
    }else if(a.kind==="pressure"){
      lines.push("目標載荷圧 "+a.target_pressure_kpa+" kPa");
    }else if(a.kind==="boundary"){
      const xyz=[0,0,0];
      for(const c of plan.boundary.constraints){
        if(c.node_set==="top") xyz[c.direction.indexOf(1)]=c.value_m*a.target_factor*1000;
      }
      lines.push("変位の目標倍率 "+a.target_factor,
        "上面の指定変位 (X, Y, Z) = ("+xyz.map(format).join(", ")+") mm",
        "初期増分 "+(a.initial_increment??plan.settings.initial_increment));
      const ref=plan.settings.boundary_refinements?.[a.name];
      lines.push("接触の最小分割数 "+(ref?.minimum_contact_substeps??"工程別の指定なし"));
      if(ref?.minimum_increment)lines.push("最小増分 約 "+ref.minimum_increment.toExponential(5));
    }else if(a.kind==="steady_seepage"){
      for(const h of a.flow.heads) lines.push(setNames[h.face_set]+"の水頭の基準値 "+h.head_m+" m");
      lines.push("外水位 "+a.exterior_water_level_m+" m");
    }else if(a.kind==="hydrostatic_water"){
      lines.push("静水圧の目標水位 "+a.target_level_m+" m");
    }
    target.replaceChildren();
    add("strong",target,pad(step)+" "+title+" の入力条件");
    for(const line of lines)add("span",target,line);
  }
  function material(){
    const r=mesh.regions[layer],m=ground.materials.find(v=>v.id===r.material_id);
    const params=$("parameters"),mc=m.mohr_coulomb;
    const item=(label,value)=>{
      add("dt",params,label);
      add("dd",params,value);
    };
    params.replaceChildren();
    pressed("layers",layer);
    $("matName").textContent=(mc?"Mohr-Coulomb":"修正 Cam Clay")+"　材料 "+m.id;
    item("領域",r.body);
    item("高さ Z",r.bounds_m.map(v=>v[2]).join(" 〜 ")+" m");
    item("体積",r.volume_m3+" m³");
    item("要素数",mesh.region_ids.filter(id=>id===r.id).length);
    item("単位体積重量",m.unit_weight_kn_m3+" kN/m³");
    item("ポアソン比",(mc||m.mcc).poisson);
    if(mc){
      item("ヤング率",mc.young_kpa.toLocaleString("ja-JP")+" kPa");
      item("粘着力",mc.cohesion_kpa+" kPa");
      item("内部摩擦角",mc.friction_deg+"°");
      item("ダイレイタンシー角",mc.dilation_deg+"°");
    }else{
      item("限界状態線の傾き M",m.mcc.critical_state_m);
      item("圧縮指数 λ",m.mcc.lambda);
      item("膨潤指数 κ",m.mcc.kappa);
      item("基準圧力",m.mcc.reference_pressure_kpa+" kPa");
      item("基準圧力での比体積",m.mcc.specific_volume_ncl_at_reference);
    }
    if(plan.joint_system){
      const seam=plan.joint_system.joints[0].material;
      item("接触面の摩擦係数",seam.friction_coefficient);
      item("法線剛性",seam.normal_stiffness_kpa_m.toLocaleString("ja-JP")+" kPa/m");
      item("接線剛性",seam.tangential_stiffness_kpa_m.toLocaleString("ja-JP")+" kPa/m");
    }
    const fixed=plan.boundary.constraints.filter(c=>c.value_m===0).map(c=>setNames[c.node_set]+" "+axes[c.direction.indexOf(1)]);
    $("constraints").textContent="固定条件　"+fixed.join("、");
  }
  function svg(name,attrs){
    const el=document.createElementNS(view.namespaceURI,name);
    for(const [key,value] of Object.entries(attrs))el.setAttribute(key,value);
    view.append(el);
    return el;
  }
  function draw(){
    view.replaceChildren();
    const theta=Math.PI*(0.17+angle/2),c=Math.cos(theta),s=Math.sin(theta);
    const seam=!!plan.joint_system;
    function project([x,y,z],upper){
      const u=(x-0.5)*c-(y-0.5)*s,v=(x-0.5)*s+(y-0.5)*c;
      return [170+192*u,149-152*(z-0.5)+73*v+(seam?(upper?-12:12):0),v];
    }
    const points=mesh.nodes.map((v,i)=>project(v,records[i].layers.includes(1)));
    for(const j of [0,1]){
      const [a,b]=mesh.regions[j].bounds_m;
      const vertices=[0,1,2,3,4,5,6,7].map(k=>project(a.map((x,i)=>(k>>i)&1?b[i]:x),j===1));
      for(const face of [[0,1,3,2],[0,1,5,4],[0,2,6,4],[1,3,7,5],[2,3,7,6],[4,5,7,6]]){
        svg("polygon",{points:face.map(k=>vertices[k].slice(0,2).join(",")).join(" "),
          fill:j===layer?"#3ebca3":"#7594a8","fill-opacity":j===layer ? .13 : .035,
          stroke:j===layer?"#257d72":"#7692a1","stroke-width":.8});
      }
    }
    const chosen=Number(node.value);
    const edges=new Map();
    mesh.tetrahedra.forEach((cell,k)=>{
      const on=records[chosen].elements.includes(k);
      for(const a of cell)for(const b of cell)if(a<b){
        const key=a+"-"+b;
        if(!edges.has(key)||on)edges.set(key,{a,b,on});
      }
    });
    for(const {a,b,on} of edges.values()){
      const [x1,y1]=points[a],[x2,y2]=points[b];
      svg("line",{x1,y1,x2,y2,stroke:on?"#00685f":"#557a88","stroke-opacity":on ? .79 : .28,"stroke-width":on?1.4:.8});
    }
    const visible=mesh.node_sets[group.value];
    const order=records.map(r=>r.id).sort((a,b)=>points[a][2]-points[b][2]);
    for(const id of order.filter(k=>k!==chosen).concat(chosen)){
      const [cx,cy]=points[id],marked=chosen===id,active=visible.includes(id);
      const dot=svg("circle",{cx,cy,r:marked?6.5:active?4.3:2.9,
        fill:marked?"#ed782f":active?"#00685f":"white",stroke:marked?"#853800":active?"white":"#9fb5ba",
        "data-node":id});
      const title=document.createElementNS(view.namespaceURI,"title");
      title.textContent="節点 "+id+"（"+mesh.nodes[id].join(", ")+"）";
      dot.append(title);
      dot.onclick=()=>{
        if(!active){group.value="all";listNodes(id)}
        else{node.value=id;selectNode()}
      };
    }
    for(const [i,[dx,dy]] of [[c*21,s*10],[-s*21,c*10],[0,-20]].entries()){
      svg("line",{x1:30,y1:293,x2:30+dx,y2:293+dy,stroke:"#274958","stroke-width":1.5});
      svg("text",{x:30+dx*1.35,y:297+dy*1.5,"font-size":12,fill:"#274958","text-anchor":"middle"}).textContent=axes[i];
    }
    svg("text",{x:328,y:306,"font-size":12,fill:"#526a71","text-anchor":"end"}).textContent="橙の点は節点 "+chosen;
  }
  function selectNode(){
    const info=$("nodeInfo"),r=records[Number(node.value)];
    info.replaceChildren();
    add("b",info,"節点 "+r.id+"　("+mesh.nodes[r.id].join(", ")+") m");
    add("div",info,"所属　"+r.layers.map(i=>mesh.regions[i].body).join("・"));
    add("div",info,"接続する要素　"+r.elements.join(", "));
    add("div",info,"集合　"+r.sets.map(k=>setNames[k]).join("・"));
    if(!r.layers.includes(layer))layer=r.layers[0];
    material();
    draw();
  }
  function listNodes(preferred){
    const indices=mesh.node_sets[group.value].slice().sort((a,b)=>a-b);
    choice(node,indices.map(i=>[i,"節点 "+i]));
    if(indices.includes(preferred))node.value=preferred;
    const rows=indices.map(id=>{
      const r=records[id];
      return [current.id,id,...mesh.nodes[id],r.layers.map(j=>mesh.regions[j].body).join("|"),r.elements.join("|"),r.sets.join("|")].join(",");
    });
    const link=$("nodeCsv");
    link.textContent=indices.length+" 節点の CSV を保存";
    link.download=current.id+"-"+group.value.replace(":","-")+"-nodes.csv";
    link.href="data:text/csv;charset=utf-8,"+encodeURIComponent(["sample,node,x_m,y_m,z_m,bodies,elements,node_sets",...rows,""].join("\r\n"));
    selectNode();
  }
  function load(sample){
    current=sample;
    mesh=read(sample,"mesh");ground=read(sample,"ground");plan=read(sample,"stages");
    cells=mesh.tetrahedra10||mesh.tetrahedra;
    records=mesh.nodes.map((v,id)=>{
      const elements=cells.flatMap((cell,k)=>cell.includes(id)?[k]:[]);
      const layers=mesh.regions.flatMap((r,i)=>elements.some(k=>mesh.region_ids[k]===r.id)?[i]:[]);
      const sets=Object.keys(mesh.node_sets).filter(k=>mesh.node_sets[k].includes(id));
      return {id,elements,layers,sets};
    });
    $("meshCount").textContent=records.length+" 節点・"+cells.length+" 要素";
    $("meshNote").textContent="点を選ぶと接続要素の辺を強調します。"+(plan.joint_system?
      "接触面の上下を見分けるため、図だけ間隔を空けています。":"上下の層は境界の節点を共有しています。");
    const layers=$("layers");
    layers.replaceChildren();
    mesh.regions.forEach((r,j)=>{
      const button=add("button",layers,j===0?"下層の材料":"上層の材料");
      button.type="button";
      button.onclick=()=>{layer=j;material();draw()};
    });
    choice(group,["all","top","bottom","Seam:a","Seam:b","xmin","xmax","ymin","ymax"].filter(k=>k in mesh.node_sets).map(k=>[k,setNames[k]]));
    group.value="all";layer=0;angle=0;
    listNodes(0);
  }
  group.onchange=()=>listNodes(Number(node.value));
  node.onchange=selectNode;
  $("rotate").onclick=()=>{angle=(angle+1)%4;draw()};
  return (sample,index)=>{
    step=index;
    if(current!==sample)load(sample);
    condition();
  };
})();
