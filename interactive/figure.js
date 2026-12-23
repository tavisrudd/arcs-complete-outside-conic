'use strict';
// Two figures for the paper: secant counts in two small planes, and the local term of the defect identity.
// Each Reader pane owns its model, controls and current selection.
function createPlateControls($,element){
  // The witnesses at q = 5 and q = 11 of the appendix of finite-field witnesses. The holes are the conic XZ = Y^2.
  const witnesses={
    5:[[1,0,3],[2,1,2],[3,3,4],[1,4,4]],
    11:[[1,10,0],[1,9,1],[1,4,7],[1,8,5],[0,1,4],[1,1,7]]
  };
  const mod=(a,p)=>((a%p)+p)%p;
  const choose=(n,r)=>{let v=1;for(let i=1;i<=r;i++)v=v*(n-r+i)/i;return v;};
  // Points of PG(2,p) with first nonzero coordinate 1.
  function normal(v,p){
    const lead=v.map(x=>mod(x,p)).find(x=>x);
    let inverse=1;
    while(mod(lead*inverse,p)!==1)inverse++;
    return v.map(x=>mod(x*inverse,p));
  }
  function plane(p){
    const points=[];
    for(let y=0;y<p;y++)for(let z=0;z<p;z++)points.push([1,y,z]);
    for(let z=0;z<p;z++)points.push([0,1,z]);
    points.push([0,0,1]);
    const arc=witnesses[p].map(v=>normal(v,p)),arcKeys=new Set(arc.map(String));
    const lines=[];
    for(let i=0;i<arc.length;i++)for(let j=i+1;j<arc.length;j++){
      const a=arc[i],b=arc[j];
      lines.push({ends:[i+1,j+1],line:[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]].map(x=>mod(x,p))});
    }
    return {p,arc,lines,points:points.map(v=>({v,arc:arcKeys.has(String(v)),hole:mod(v[0]*v[2]-v[1]*v[1],p)===0}))};
  }
  // Index counts after the first t secants, and the two sides of the identity.
  function count(model,t){
    const {p,arc,lines,points}=model;
    const k=arc.length,m=Math.floor(k/2),N=lines.length;
    const required=Array(m+1).fill(0),holes=Array(m+1).fill(0);
    const index=points.map(point=>{
      if(point.arc)return -1;
      const r=lines.slice(0,t).filter(({line})=>mod(line[0]*point.v[0]+line[1]*point.v[1]+line[2]*point.v[2],p)===0).length;
      (point.hole?holes:required)[r]++;
      return r;
    });
    const covered=required.reduce((sum,n,r)=>sum+(r?n:0),0);
    const incidence=holes.reduce((sum,n,r)=>sum+r*n,0);
    const global=m*N*(p-1)-6*choose(k,4)-incidence-m*covered;
    const local=required.reduce((sum,n,r)=>sum+(r?n*(r-1)*(m-r):0),0)+holes.reduce((sum,n,r)=>sum+n*r*(m-r),0);
    return {k,m,N,required,holes,index,covered,incidence,global,local};
  }

  // Marks of a point by its index. Shape carries the index as well as colour.
  function mark(r,x,y,s){
    if(r<0)return `<rect class="arcs-arc" x="${x-s}" y="${y-s}" width="${2*s}" height="${2*s}"/>`;
    if(r===0)return `<circle class="arcs-r0" cx="${x}" cy="${y}" r="${s*.55}"/>`;
    if(r===1)return `<circle class="arcs-r1" cx="${x}" cy="${y}" r="${s*.6}"/>`;
    if(r===2)return `<path class="arcs-r2" d="M${x} ${y-s*1.2}L${x+s*1.2} ${y}L${x} ${y+s*1.2}L${x-s*1.2} ${y}Z"/>`;
    return `<rect class="arcs-r3" x="${x-s*.85}" y="${y-s*.85}" width="${1.7*s}" height="${1.7*s}"/>`;
  }
  const ring=(x,y,s)=>`<circle class="arcs-hole" cx="${x}" cy="${y}" r="${s*1.7}"/>`;
  const italic=text=>text.replace(/(?<![A-Za-z])([mr])(?![A-Za-z])/g,'<i>$1</i>');
  const icon=inner=>`<svg viewBox="0 0 16 16" aria-hidden="true">${inner}</svg>`;
  const marks=[['arc point',icon(mark(-1,8,8,5))],['hole on the conic',icon(ring(8,8,4))],['unhit',icon(mark(0,8,8,6))],
    ['index 1',icon(mark(1,8,8,6))],['index 2',icon(mark(2,8,8,5))],['index 3',icon(mark(3,8,8,6))]];
  // The marks that an arc with largest index m can show.
  const key=m=>marks.slice(0,m+3).map(([name,svg],i)=>`<span>${svg}${name}${i===m+2?' (largest)':''}</span>`).join('');

  function chart(model,state){
    const {p,points}=model,left=24,top=20,step=260/p,s=Math.min(6,step*.28);
    const at=([a,y,z])=>a?[left+(y+.5)*step,top+(p-1-z+.5)*step]:y?[left+p*step+26,top+(p-1-z+.5)*step]:[left+p*step+26,top+p*step+18];
    let out=`<rect class="arcs-grid" x="${left}" y="${top}" width="${p*step}" height="${p*step}"/>`+
      `<line class="arcs-grid" x1="${left+p*step+10}" y1="${top}" x2="${left+p*step+10}" y2="${top+p*step+30}"/>`;
    for(let i=0;i<p;i++){
      out+=`<text class="arcs-axis arcs-middle" x="${left+(i+.5)*step}" y="${top+p*step+15}">${i}</text>`;
      out+=`<text class="arcs-axis arcs-middle" x="${left-11}" y="${top+(p-1-i+.5)*step+4}">${i}</text>`;
    }
    out+=`<text class="arcs-axis arcs-middle" x="${left+p*step/2}" y="12">[1 : y : z]</text>`+
      `<text class="arcs-axis arcs-middle" x="${left+p*step+26}" y="12">x = 0</text>`+
      `<text class="arcs-axis arcs-middle" x="${left+p*step/2}" y="${top+p*step+32}">y across, z up</text>`;
    points.forEach((point,i)=>{
      const [x,y]=at(point.v),r=state.index[i];
      out+=`<g data-point="${point.v.join(':')}" data-index="${r}" data-hole="${point.hole}">${point.hole?ring(x,y,s):''}${mark(r,x,y,s)}</g>`;
    });
    return out;
  }

  const scenes={
    coverage:
      '<div class="figure-controls" id="fields" role="group" aria-label="Example arc">' +
      '<button type="button" data-q="5">4-arc, q = 5</button><button type="button" data-q="11">6-arc, q = 11</button></div>' +
      '<div class="figure-controls"><label for="secants">Secants drawn: <output id="drawn"></output></label>' +
      '<input id="secants" type="range" min="0" step="1"></div>' +
      '<svg id="chart" viewBox="0 0 340 320" role="img"></svg>' +
      '<div class="arcs-key" id="key"></div>' +
      '<table id="indices"><thead></thead><tbody></tbody></table>' +
      '<p id="result" class="figure-result" role="status"></p>',
    local:
      '<div class="figure-controls" id="kinds" role="group" aria-label="Kind of point">' +
      '<button type="button" data-kind="required">Required point</button><button type="button" data-kind="hole">Hole</button></div>' +
      '<div class="arcs-row" id="steps"></div>' +
      '<svg id="area" viewBox="0 0 340 190" role="img"></svg>' +
      '<p id="result" class="figure-result" role="status"></p>' +
      '<p id="note" class="arcs-note"></p>'
  };

  let current;
  function show(scene){
    if(!scene||!scenes[scene]){current=null;return;}
    const model=$('model');
    const plateNode=model.firstElementChild&&model.firstElementChild.tagName==='A'?model.firstElementChild:null;
    const plateTitle=$('figtitle')?$('figtitle').textContent:'';
    const plateKind=$('kind')?$('kind').textContent:'';
    const box=element('div','','figure-body arcs-fig');
    box.innerHTML=scenes[scene];
    // The plate comes with its own caption; each view shows the caption that belongs to it.
    const plateCaption=$('caption').innerHTML;
    let ownCaption='';
    let showingPlate=false;
    function renderMode(){
      $('caption').innerHTML=showingPlate&&plateNode?plateCaption:ownCaption;
      if(showingPlate&&plateNode){
        model.replaceChildren(plateNode);
        if($('figtitle'))$('figtitle').textContent=plateTitle;
        if($('kind'))$('kind').textContent=plateKind;
      }else{
        model.replaceChildren(box);
        if($('figtitle'))$('figtitle').textContent='Interactive figure';
        if($('kind'))$('kind').textContent='';
      }
      const toggle=$('choices')?.querySelector('button[data-plate-toggle]');
      if(toggle)toggle.textContent=showingPlate?'Use the interactive figure':'Show the printed plate';
    }
    if(plateNode&&$('choices')){
      const toggle=element('button','Show the printed plate');
      toggle.type='button';
      toggle.dataset.plateToggle='1';
      toggle.onclick=()=>{showingPlate=!showingPlate;renderMode();};
      $('choices').append(toggle);
    }
    renderMode();
    // One span, since the caption box lays out each child separately.
    ownCaption='<span>'+(scene==='coverage'
      ? 'Exact incidences in the planes of orders 5 and 11; the chart is not a Euclidean picture of the lines. The index of a point is the number of secants through it, and a required point lies outside the arc and the holes. The two sides are <i>m</i>Δ from the counting formula and from the sum of local terms; compare them once every secant is drawn.'
      : 'Each unit square is one unit of <i>m</i>Δ, where Δ is the coverage defect, <i>m</i> = ⌊<i>k</i>/2⌋ and <i>r</i> is the number of secants through the point. A required point lies outside the arc and the holes.')+'</span>';
    $('caption').innerHTML=ownCaption;
    const el=id=>box.querySelector('#'+id),result=el('result');

    if(scene==='coverage'){
      let q=5,t=choose(witnesses[5].length,2),data=plane(5);
      function draw(){
        const state=count(data,t),{m,N,required,holes}=state;
        for(const b of el('fields').children)b.setAttribute('aria-pressed',String(+b.dataset.q===q));
        el('key').innerHTML=key(m);el('secants').max=String(N);el('secants').value=String(t);
        el('drawn').textContent=`${t} of ${N}`;
        el('chart').innerHTML=chart(data,state);
        el('chart').setAttribute('aria-label',`Points of the plane of order ${q} marked by how many of the ${t} drawn secants pass through them.`);
        el('indices').querySelector('thead').innerHTML='<tr><th>Index</th>'+required.map((_,r)=>`<th>${r}</th>`).join('')+'</tr>';
        el('indices').querySelector('tbody').innerHTML=[['Required',required,'required'],['Holes',holes,'holes']].map(([name,row,id])=>
          `<tr data-row="${id}"><th>${name}</th>`+row.map(n=>`<td>${n}</td>`).join('')+'</tr>').join('');
        const through=data.lines.slice(0,t).map(l=>l.ends.join(''));
        if(t<N){
          result.className='figure-result';
          result.textContent=`${state.covered} required points hit so far`+(through.length?`, last secant ${through.at(-1)[0]}–${through.at(-1)[1]}`:'')+`. Draw all ${N} to compare the two sides.`;
        }else{
          const unhit=required[0];
          result.className='figure-result '+(state.global?'figure-warm':'figure-cool');
          result.innerHTML=`${unhit?unhit+' required points unhit':'Every required point is hit'}. Both sides give <i>m</i>Δ = ${state.global} = ${state.local}: `+
            (state.global?`${required[2]} points of index 2 each cost 1, so Δ = ${state.global/m}.`:`every hit required point has index 1 or ${m}, and no hole is hit.`);
        }
        result.dataset.global=String(state.global);result.dataset.local=String(state.local);
      }
      function field(value,drawn){q=value;data=plane(q);t=drawn??data.lines.length;draw();}
      for(const b of el('fields').children)b.onclick=()=>field(+b.dataset.q);
      el('secants').oninput=()=>{t=+el('secants').value;draw();};
      draw();
      current={
        save:()=>({scene,q,t,showingPlate}),
        restore:s=>{showingPlate=Boolean(s.showingPlate);field(s.q,s.t);renderMode();}
      };
    }else{
      let m=3,r=2,hole=false;
      const stepper=(name,label)=>`<span><i>${label}</i> = <output id="${name}"></output></span>`+
        `<button type="button" data-step="${name}" data-by="-1" aria-label="Decrease ${name}">−</button>`+
        `<button type="button" data-step="${name}" data-by="1" aria-label="Increase ${name}">+</button>`;
      el('steps').innerHTML=stepper('m','m')+stepper('r','r');
      function draw(){
        for(const b of el('kinds').children)b.setAttribute('aria-pressed',String((b.dataset.kind==='hole')===hole));
        el('m').textContent=String(m);el('r').textContent=String(r);
        const rows=hole?r:Math.max(0,r-1),columns=m-r,counted=hole||r>0,size=26,left=(340-columns*size)/2;
        let out='';
        for(let i=0;i<rows;i++)for(let j=0;j<columns;j++)out+=`<rect class="arcs-box${hole?' arcs-hole-box':''}" x="${left+j*size}" y="${30+i*size}" width="${size}" height="${size}"/>`;
        const sides=`${hole?'r':'r − 1'} = ${hole?r:r-1} by m − r = ${columns}`;
        const set=sides.replace(/(?<![A-Za-z])([mr])(?![A-Za-z])/g,'<tspan font-style="italic">$1</tspan>');
        out+=`<text class="arcs-middle" x="170" y="20">${counted?set:'not in the sum'}</text>`;
        if(counted&&!(rows&&columns))out+='<text class="arcs-middle" x="170" y="60">no squares</text>';
        el('area').innerHTML=out;
        el('area').setAttribute('aria-label',counted?`Rectangle with sides ${sides}.`:'An uncovered required point has no rectangle.');
        if(!counted){
          result.textContent='r = 0: an uncovered required point. The sum runs over covered required points only.';
        }else{
          const value=rows*columns,linear=(hole?m-1:m)*(hole?r:r-1)-r*(r-1);
          result.textContent=`${hole?'(m − 1)r':'m(r − 1)'} − r(r − 1) = ${linear} = ${value} unit${value===1?'':'s'}`+
            (value?'':hole?`: a hole costs nothing only when r = 0 or r = m`:`: a required point costs nothing only when r = 1 or r = m`)+'.';
          result.innerHTML=italic(result.textContent);
        }
        result.dataset.value=String(counted?rows*columns:'');
        el('note').innerHTML=italic(m<3?'With m = 2 the gap is small: an index-one hole costs 1.'
          :hole?`A hole with 1 ≤ r ≤ m − 1 costs at least m − 1 = ${m-1}.`:`A required point with 2 ≤ r ≤ m − 1 costs at least m − 2 = ${m-2}.`);
      }
      function set(nextM,nextR,nextHole){m=Math.min(6,Math.max(2,nextM));r=Math.min(m,Math.max(0,nextR));hole=nextHole;draw();}
      for(const b of el('kinds').children)b.onclick=()=>set(m,r,b.dataset.kind==='hole');
      for(const b of el('steps').querySelectorAll('button'))b.onclick=()=>{
        const by=+b.dataset.by;
        set(b.dataset.step==='m'?m+by:m,b.dataset.step==='r'?r+by:r,hole);
      };
      draw();
      current={
        save:()=>({scene,m,r,hole,showingPlate}),
        restore:s=>{showingPlate=Boolean(s.showingPlate);set(s.m,s.r,s.hole);renderMode();}
      };
    }
  }
  return {show,save:()=>current?.save(),restore(scene,s){if(s&&s.scene===scene)current?.restore(s);}};
}
