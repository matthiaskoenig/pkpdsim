"use strict";
function searchBox(node, label, rows, url, facet) {
  const box = document.createElement('div'), input = document.createElement('input'), count = document.createElement('output');
  box.className='tools';
  input.type='search'; input.name="filter-"+(node.id||document.querySelectorAll("input").length); input.placeholder=label; input.setAttribute('aria-label',label);
  box.append(input);
  if (facet) box.append(facet);
  box.append(count);
  if (url) {
    const link=document.createElement('a'); link.href=url; link.textContent='TSV'; link.download=''; box.append(link);
  }
  node.before(box);
  const values=rows.map(r=>r.cells
    ? Array.from(r.cells,c=>c.textContent+' '+(c.dataset.raw||'')).join(' ').toLowerCase()
    : r.textContent.toLowerCase());
  function filter() {
    const query=input.value.trim().toLowerCase();
    let n=0; rows.forEach((row,i)=>{row.hidden=!!(facet?.value && row.dataset.outcome!==facet.value)||!values[i].includes(query);if (!row.hidden) n++;});
    count.textContent=n+' of '+rows.length;
  }
  input.addEventListener('input',filter);
  facet?.addEventListener('change',filter);
  filter();
}
decorateComparison();
for (const table of document.querySelectorAll('main section table')) {
  const wrap=document.createElement('div'); wrap.className='scroll'; table.before(wrap); wrap.append(table);
  const body=table.tBodies[0], rows=Array.from(body.rows);
  searchBox(wrap,'Filter '+table.caption.textContent,rows,'tables/'+table.id+'.tsv',decorateTable(table,rows));
  Array.from(table.tHead.rows[0].cells).forEach((th,i)=>{
    const button=document.createElement('button'); button.textContent=th.textContent; th.replaceChildren(button);
    button.onclick=()=>{
      const asc=th.getAttribute('aria-sort')!=='ascending';
      table.querySelectorAll('th').forEach(t=>t.removeAttribute('aria-sort'));
      th.setAttribute('aria-sort',asc?'ascending':'descending');
      const value=r=>r.cells[i].dataset.raw ?? r.cells[i].textContent;
      rows.slice().sort((a,b)=>{
        const x=value(a),y=value(b),n=Number(x.replace('%','')),m=Number(y.replace('%',''));
        return (asc?1:-1)*(Number.isFinite(n)&&Number.isFinite(m)?n-m:x.localeCompare(y,undefined,{numeric:true}));
      }).forEach(r=>body.append(r));
    };
  });
}
const plots=document.querySelector('#plots h2');
if (plots) searchBox(plots.nextElementSibling,'Find a study or figure',Array.from(document.querySelectorAll('#plots figure')));
const fits=document.querySelector('#fit-plots h2');
if (fits) searchBox(fits.nextElementSibling,'Find a fit or diagnostic',Array.from(document.querySelectorAll('#fit-plots figure')));
// Grow with the local app as it changes panels. File URLs can have opaque origins.
const simulator=document.querySelector('#app iframe');
simulator?.addEventListener('load',()=>{
  const body=simulator.contentDocument?.body;
  if (!body) return;
  const resize=new ResizeObserver(()=>{
    simulator.style.height=Math.ceil(body.getBoundingClientRect().height + 2)+'px';
  });
  resize.observe(body);
});
const nav=Array.from(document.querySelectorAll('nav a'));
function active(){let current=nav[0];for(const a of nav){if(document.querySelector(a.hash).getBoundingClientRect().top<=119) current=a;}for(const a of nav)a.classList.toggle('active',a===current);}
window.addEventListener('scroll',active,{passive:true});active();

const overviewDiagrams = Array.from(document.querySelectorAll('#overview figure'));
if (overviewDiagrams.length) {
  const toolbar = document.createElement('div'), full = document.createElement('a');
  toolbar.className = 'diagram-tabs';
  toolbar.setAttribute('role','group');
  toolbar.setAttribute('aria-label','Model diagrams');
  full.textContent = 'Full size ↗';
  full.target = '_blank';
  full.rel = 'noopener';
  const controls = overviewDiagrams.map((figure,i) => {
    const img = figure.querySelector('img');
    const view = document.createElement('a');
    view.target = '_blank';
    view.rel = 'noopener';
    view.href = img.src;
    view.setAttribute('aria-label','Open full size '+figure.querySelector('figcaption').textContent);
    img.before(view);
    view.append(img);
    const button = document.createElement('button');
    button.type = 'button';
    button.textContent = overviewDiagrams.length === 2 && overviewDiagrams[0].textContent.includes('Anatomy') ? ['Anatomy','Schematic'][i] : 'Diagram '+(i+1);
    button.setAttribute('aria-controls',figure.id);
    button.onclick = () => {
      overviewDiagrams.forEach((f,j) => {
        f.hidden = j !== i;
        controls[j].setAttribute('aria-pressed',String(j === i));
      });
      full.href = img.src;
    };
    if (overviewDiagrams.length>1) toolbar.append(button);
    return button;
  });
  toolbar.append(full);
  overviewDiagrams[0].before(toolbar);
  controls[Math.max(0,overviewDiagrams.findIndex(f => '#'+f.id === location.hash))].click();
}

const sensitivityData = document.getElementById('effect-data');
const sensitivityMap = document.getElementById('sensitivity-map');
if (sensitivityData && sensitivityMap) {
  const {inputs, outputs, effects} = JSON.parse(sensitivityData.textContent);
  const parameters = new Map(inputs.map(item => [item.uid, item]));
  const panel = document.createElement('div');
  panel.className = 'effects';
  panel.innerHTML = '<div class="tools"><label for="response">Parameter effects on</label><select id="response"></select><input type="search" aria-label="Find a parameter" placeholder="Find a parameter"></div><p aria-live="polite"></p><div class="scroll"><table><thead><tr><th>Parameter</th><th>Total effect</th><th>First order</th><th>At P10</th><th>At P90</th><th>Change</th></tr></thead><tbody></tbody></table></div>';
  const select = panel.querySelector('select'), searchInput = panel.querySelector('input');
  for (const output of outputs) select.add(new Option(output.name+' ('+output.unit+')',output.uid));
  function displayEffects() {
    const rows = panel.querySelector('tbody');
    rows.replaceChildren();
    const q = searchInput.value.trim().toLowerCase();
    const chosen = outputs[select.selectedIndex];
    const format = value => String(Number(Number(value).toPrecision(4)));
    const share = v => v < .001 ? '<0.1%' : (100*v).toFixed(1)+'%';
    const current = effects.filter(r => r.output === chosen.uid).sort((a,b) => b.st-a.st);
    for (const r of current) {
      const input = parameters.get(r.parameter);
      if (!input || !(input.uid+' '+input.name).toLowerCase().includes(q)) continue;
      const row = rows.insertRow();
      const parameter = row.insertCell();
      parameter.textContent=input.uid;
      const desc=document.createElement('small');
      desc.textContent=input.name;
      parameter.append(desc);
      const total=row.insertCell();
      total.textContent=share(+r.st);
      const bar=document.createElement('meter');
      bar.max=1; bar.value=+r.st;
      bar.setAttribute('aria-label','Total Sobol effect of '+input.uid);
      total.append(bar);
      row.insertCell().textContent=share(+r.s1);
      row.insertCell().textContent=format(r.at10);
      row.insertCell().textContent=format(r.at90);
      row.insertCell().textContent=(+r.change>0?'+':'')+format(r.change);
    }
    panel.querySelector('p').textContent=rows.rows.length+' of '+inputs.length+' parameters · Q² '+Number(chosen.q2).toFixed(3)+'. Change in '+chosen.unit+' compares the mean prediction at the 90th and 10th percentiles of each input.';
  }
  if(outputs.length) {
    sensitivityMap.after(panel);
    select.addEventListener('change',displayEffects);
    searchInput.addEventListener('input',displayEffects);
    displayEffects();
  }
}

// Filter archived vector layers without recreating measurements from pixel coordinates.
const vectors=JSON.parse(document.getElementById('fit-vectors')?.textContent || '{}');
function fitControls(image,source,toolbar) {
  const vector=new DOMParser().parseFromString(source,'image/svg+xml').documentElement;
  const layers=Array.from(vector.querySelectorAll('[data-legend]'));
  const plots=Array.from(vector.querySelectorAll('svg[data-plot]'));
  const groups=[...new Set(layers.map(item=>item.dataset.legend).filter(Boolean))];
  const box=vector.getAttribute('viewBox');
  if(!box) return;
  let url;
  const redraw=()=>{
    const next=new Blob([new XMLSerializer().serializeToString(vector)],{type:'image/svg+xml'});
    if(url) URL.revokeObjectURL(url);
    url=URL.createObjectURL(next);
    image.src=url;
  };
  function choose(title,options,apply) {
    const menu=document.createElement('select');
    menu.setAttribute('aria-label',title);
    menu.add(new Option(title,''));
    options.forEach((value,i)=>menu.add(new Option(value,String(i))));
    menu.onchange=()=>{apply(menu.value===''?null:Number(menu.value));redraw();};
    toolbar.append(menu);
  }
  if(groups.length>1) {
    choose('All series',groups,index=>{
      for(const item of layers) item.style.opacity=index===null||item.dataset.legend===groups[index]?'1':'0.09';
    });
  }
  if(plots.length>1) {
    choose('All panels',plots.map((p,i)=>p.querySelector('.charton-title text')?.textContent||'Panel '+(i+1)),index=>{
      const selected=index===null?null:plots[index];
      const rect=selected?['x','y','width','height'].map(k=>Number(selected.getAttribute(k))):box.split(/ +/).map(Number);
      vector.setAttribute('viewBox',rect.join(' '));
      vector.setAttribute('width',rect[2]);
      vector.setAttribute('height',rect[3]);
      for(const p of plots) p.style.visibility=!selected||p===selected?'visible':'hidden';
    });
  }
}

// Keep the renderer's SVG and pointer handlers when enlarging the chart.
for (const figure of document.querySelectorAll('#plots figure,#fit-plots figure')) {
  const toolbar=document.createElement('div'), toggle=document.createElement('button');
  const file=document.createElement('a');
  const image=figure.querySelector('img');
  if (!image) continue;
  toolbar.className='plot-tools';
  // The renderer replaces the static image when the figure enters the viewport.
  if(figure.hasAttribute('data-figure')) {
    const observer=new MutationObserver(()=>{
      if (!figure.querySelector('svg.sbmlsim-figure')) return;
      observer.disconnect();
      figure.prepend(toolbar);
    });
    observer.observe(figure,{childList:true});
  }
  file.href=image.src;
  file.download='';
  file.textContent='Download figure';
  toggle.type='button';
  toggle.textContent='Enlarge';
  toggle.setAttribute('aria-expanded','false');
  toggle.onclick=()=>{
    const large=figure.classList.toggle('expanded');
    toggle.textContent=large?'Close (Esc)':'Enlarge';
    toggle.setAttribute('aria-expanded',String(large));
    toggle.focus({preventScroll:true});
  };
  const vector=vectors[image.src.split('/').pop()];
  if(vector) fitControls(image,vector,toolbar);
  toolbar.append(file,toggle);
  figure.prepend(toolbar);
}
document.addEventListener('keydown',event=>{
  if(event.key==='Escape') document.querySelector('figure.expanded .plot-tools button')?.click();
});
if(document.querySelector('#plots [data-figure]')) {
  const guide=document.createElement('p');
  guide.textContent='Move over a curve to read values. Select a curve to highlight it or a legend entry to hide and restore a series.';
  plots.after(guide);
}

// Resolve deep links after diagram tabs and the responsive map settle.
window.addEventListener('load',()=>{
  const target=document.getElementById(location.hash.slice(1));
  if(target) target.scrollIntoView({block:'start'});
});
