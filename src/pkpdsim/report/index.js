"use strict";
const table=document.querySelector('#model-table'),body=table.tBodies[0],search=document.querySelector('input'),[family,filter,priority]=document.querySelectorAll('.overview .tools select');
if(family.options.length<3) family.hidden=true;
const items=Array.from(body.querySelectorAll('tr[data-status]'),row=>{
  const detail=row.nextElementSibling,button=row.querySelector('button');
  button.onclick=()=>{detail.hidden=!detail.hidden;button.setAttribute('aria-expanded',!detail.hidden);};
  const entries = Array.from(detail.querySelectorAll("li"),node=>({node,text:node.textContent.toLowerCase()}));
  return {row,detail,button,entries,text:row.textContent.toLowerCase(),label:button.textContent};
});
function update(){
  let total=0,tasks=0;
  const q=search.value.trim().toLowerCase(), p=priority.value;
  for(const {row,detail,button,text,entries,label} of items) {
    const d=row.dataset,f=filter.value;
    const allowed=!f||f===d.status||(f==='Open tasks'&&+d.tasks>0)||(f==='DDI'&&+d.ddi>0)||(f==='Study gaps'&&+d.gap>0)
      ||(f==='PD modeled'&&['Fitted','Modeled'].includes(d.pd))||(f==='PD fitted'&&d.pd==='Fitted')
      ||(f==='Rank deficient'&&+d.rank>0)||(f==='Failed checks'&&+d.failures>0)||(f==='Polynomial chaos'&&+d.pce>0);
    const match=text.includes(q);
    let open=0, flags=0;
    for (const entry of entries){
      const node=entry.node;
      node.hidden=!!(p && node.dataset.priority!==p)||!(match||entry.text.includes(q));
      if (!node.hidden) node.dataset.priority===undefined ? flags++ : open++;
    }
    button.textContent=p||q?open+' tasks · '+flags+' flags':label;
    row.hidden=!allowed||!!(family.value&&d.family!==family.value)||(!match&&!open&&!flags)||!!(p&&!open);
    if(!row.hidden){total++;tasks+=open;}
    if(row.hidden){detail.hidden=true;button.setAttribute('aria-expanded','false');}
  }
  document.querySelector('output').textContent=total+' of '+items.length+' models · '+tasks+' tasks';
}
for(const input of [filter,family,search,priority]) input.addEventListener('input',update);
Array.from(table.tHead.rows[0].cells).forEach((th,i)=>{
  const button=document.createElement('button');button.textContent=th.textContent;th.replaceChildren(button);
  button.onclick=()=>{
    const asc=th.getAttribute('aria-sort')!=='ascending';
    table.querySelectorAll('th').forEach(t=>t.removeAttribute('aria-sort'));
    th.setAttribute('aria-sort',asc?'ascending':'descending');
    const value=r=>r.row.cells[i].dataset.sort ?? r.row.cells[i].textContent;
    items.sort((a,b)=>{
      if (i===0||i===8) return (asc?1:-1)*value(a).localeCompare(value(b));
      function numeric(r){
        const parts=value(r).split('/');
        if([6,7,11].includes(i) && parts.length===2) return parseFloat(parts[0])/parseFloat(parts[1]);
        return parseFloat(parts[0]);
      }
      const x=numeric(a),y=numeric(b);
      if(isNaN(x)||isNaN(y))return Number(isNaN(x))-Number(isNaN(y));
      return (asc?1:-1)*(x-y);
    }).forEach(r=>body.append(r.row,r.detail));
  };
});
update();
