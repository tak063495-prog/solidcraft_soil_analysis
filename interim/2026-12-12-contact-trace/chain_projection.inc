function showProjection(r){
 const note=el('projectionNote');
 note.hidden=r.patch===undefined;
 note.textContent=note.hidden?'':'同じ補正変位について、部分三角形ごとの上限を節点ごとに足すと '+times(r.patch)+' 倍、試験関数の内積を使うと '+times(r.terms[1])+' 倍です。履歴誤差はこの比較に含めていません。';
}
