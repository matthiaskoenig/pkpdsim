"use strict";
function searchBox(node, label, rows, url) {
  const box = document.createElement('div'), input = document.createElement('input'), count = document.createElement('output');
  box.className='tools';
  input.type='search'; input.name="filter-"+(node.id||document.querySelectorAll("input").length); input.placeholder=label; input.setAttribute('aria-label',label);
  box.append(input,count);
  if (url) {
    const link=document.createElement('a'); link.href=url; link.textContent='TSV'; link.download=''; box.append(link);
  }
  node.before(box);
  const values=rows.map(r=>r.textContent.toLowerCase());
  function filter() {
    const query=input.value.trim().toLowerCase();
    let n=0; rows.forEach((row,i)=>{row.hidden=!values[i].includes(query);if (!row.hidden) n++;});
    count.textContent=n+' of '+rows.length;
  }
  input.addEventListener('input',filter); filter();
}
for (const table of document.querySelectorAll('main section table')) {
  const wrap=document.createElement('div'); wrap.className='scroll'; table.before(wrap); wrap.append(table);
  const body=table.tBodies[0], rows=Array.from(body.rows);
  searchBox(wrap,'Filter '+table.caption.textContent,rows,'tables/'+table.id+'.tsv');
  Array.from(table.tHead.rows[0].cells).forEach((th,i)=>{
    const button=document.createElement('button'); button.textContent=th.textContent; th.replaceChildren(button);
    button.onclick=()=>{
      const asc=th.getAttribute('aria-sort')!=='ascending';
      table.querySelectorAll('th').forEach(t=>t.removeAttribute('aria-sort'));
      th.setAttribute('aria-sort',asc?'ascending':'descending');
      const value=r=>r.cells[i].textContent;
      rows.slice().sort((a,b)=>{
        const x=value(a),y=value(b),n=Number(x.replace('%','')),m=Number(y.replace('%',''));
        return (asc?1:-1)*(Number.isFinite(n)&&Number.isFinite(m)?n-m:x.localeCompare(y,undefined,{numeric:true}));
      }).forEach(r=>body.append(r));
    };
  });
}
const plots=document.querySelector('#plots h2');
if (plots) searchBox(plots.nextElementSibling,'Find a study or figure',Array.from(document.querySelectorAll('#plots figure')));
const nav=Array.from(document.querySelectorAll('nav a'));
function active(){let current=nav[0];for(const a of nav){if(document.querySelector(a.hash).getBoundingClientRect().top<=119) current=a;}for(const a of nav)a.classList.toggle('active',a===current);}
window.addEventListener('scroll',active,{passive:true});active();
