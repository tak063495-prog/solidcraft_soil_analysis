// Recognise the five reference runs and the 40 pressure runs without a server.
// Only use the selected file for matching. Never render values from the file.
(()=>{
  const input=$("resultFile"), status=$("resultStatus"), link=$("matchedReport");
  let revision=0;
  function say(state,note){
    status.dataset.state=state;
    status.textContent=note;
    link.hidden=true;
    link.removeAttribute("href");
  }
  input.onchange=async()=>{
    const file=input.files[0];
    if(!file)return;
    input.value="";
    const request=++revision;
    if(!window.crypto?.subtle){
      say("error","照合には Edge または Chrome を使ってください。");return;
    }
    if(file.size>32*1024*1024){
      say("error","32 MiB 以下の stage-results.json を選んでください。");return;
    }
    say("busy","照合中…");
    try{
      const raw=new TextDecoder("utf-8",{fatal:true,ignoreBOM:true}).decode(await file.arrayBuffer());
      if(request!==revision)return;
      // Same line-level rule as TrialLauncher.Fingerprint. Preserve numeric text.
      const clean=raw.replace(/^( +"elapsed_seconds": )[0-9eE.+-]+(?=,?\r?$)/gm,(_,prefix)=>prefix+"0");
      const bytes=await crypto.subtle.digest("SHA-256",new TextEncoder().encode(clean));
      if(request!==revision)return;
      const hash=Array.from(new Uint8Array(bytes),b=>b.toString(16).padStart(2,"0")).join("");
      let index=samples.findIndex(s=>s.fingerprint===hash);
      let pressure=0;
      if(index<0){
        index=pressureDigests.findIndex(row=>row.includes(hash));
        if(index<0){
          say("error","一致する結果がありません。保存先の run.txt と選んだファイルを確認してください。");return;
        }
        pressure=pressureDigests[index].indexOf(hash)+1;
      }
      const sample=samples[index];
      const condition=index<2?"　"+((pressure||4)/4).toFixed(2)+" kPa":"";
      say("match","一致　"+pad(index+1)+"　"+sample.title+condition);
      link.href=pressure?"pressure.html#"+sample.id+"/"+pressure:"#stage/"+sample.id+"/"+(sample.frames.length-1);
      link.textContent=pressure?"この載荷圧のグラフを見る →":"最終工程を見る →";
      link.hidden=false;
    }catch{
      if(request===revision)say("error","読み取れません。保存した stage-results.json を選んでください。");
    }
  };
  link.onclick=()=>{
    if(link.hash.startsWith("#stage/"))$("viewer").scrollIntoView({block:"start"});
  };
})();
