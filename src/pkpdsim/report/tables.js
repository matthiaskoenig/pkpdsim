"use strict";

// Use the question and column to interpret each answer. A comparison is not a verdict.
function tableCue(id, column, raw) {
  const value = raw.toLowerCase().replaceAll('_', ' ');
  const key = id + '.' + column;
  const outcome = {
    'verification.Status': {passed:'pass', failed:'fail', 'not applicable':'na'},
    'contexts.Verdict': {supported:'pass', 'not supported':'fail', 'not verified':'review', 'insufficient evidence':'review'},
    'criteria.Met': {yes:'pass', no:'fail'},
    'numerical-checks.Result': {pass:'pass', fail:'fail', review:'review'},
    'numerical-checks.Decision changed': {yes:'review', no:'stable'},
    'starts.Success': {true:'pass', false:'fail'},
    'interaction-context.Dose match': {true:'pass', false:'review'},
    'interaction-context.Window match': {true:'pass', false:'review'},
    'sensitivity-quality.Status': {retained:'pass', 'low q²':'review', constant:'na', excluded:'na'},
    'study-profiles.Conclusion': {bounded:'pass', open:'review', inconclusive:'review'},
    'publication-review.Progress': {'pdf needed':'review', 'verify publication':'review', 'draft awaiting review':'pending', 'pdf available':'info'},
    'pharmacodynamics.Status': {fitted:'info', modeled:'info'},
    'audit.Use': {excluded:'na', native:'info', replay:'info', ddi:'info'},
    'contexts.Risk': {low:'info', medium:'review', high:'risk'},
    'tasks.Priority': {p1:'risk', p2:'review', p3:'info'}
  }[key]?.[value];
  if (typeof outcome === 'string') return outcome;
  if (key === 'diagnostic-glucose.Profile' || (/^fit-\d+-ci$/.test(id) && column === 'Assessment')) {
    if (value === 'identifiable') return 'pass';
    if (value.startsWith('non identifiable') || value === 'structural') return 'limit';
    if (value === 'inconclusive' || value === 'not converged') return 'review';
  }
  if (key === 'pk.Status' || key === 'ddi-ratios.Status') {
    if (value === 'compared') return 'info';
    return value === 'prediction only' ? 'na' : 'review';
  }
  if (key === 'verification-findings.Findings' && Number(raw)>0) return 'fail';
  if (key === 'study-queue.Draft') return value === 'pending' ? 'pending' : 'info';
  if (key === 'local-rank.Profiles' && value === 'inconclusive') return 'review';
  if (column === 'Set' || (column === 'Use' && ['arms','recovery'].includes(id))) {
    if (value.includes('outlier')) return 'review';
    if (value.includes('candidate')) return 'pending';
    if (['training','train'].includes(value)) return 'training';
    if (['held out','validation'].includes(value)) return 'validation';
    if (value === 'related') return 'info';
  }
  if (value === 'n/a' || value === 'not assessed') return 'na';
  return null;
}

function tableLabel(column, raw) {
  if (column === 'Measure' && raw === 'within_2fold') return 'Within 2× (%)';
  if (column === 'Measure' && raw === 'within_1.5fold') return 'Within 1.5× (%)';
  if (column === 'Criterion') return raw.replace('>=','≥').replace('<=','≤');
  if (column === 'Assessment' && raw === 'structural') return 'Structurally non-identifiable';
  if (['Assessment','Profile','Check','Set','Use'].includes(column)) {
    return raw.replaceAll('_',' ').replace('non identifiable','non-identifiable').replace('held out','held-out');
  }
  return raw;
}

// Inline SVG keeps symbols independent of installed fonts, offline and in forced colors.
const cuePaths = {
  pass:'M8 1.5a6.5 6.5 0 1 0 0 13a6.5 6.5 0 0 0 0-13 M5 8l2 2 4-4',
  fail:'M8 1.5a6.5 6.5 0 1 0 0 13a6.5 6.5 0 0 0 0-13 M5.7 5.7l4.6 4.6m0-4.6l-4.6 4.6',
  review:'M8 1.5L15 14H1Z M8 6v3m0 2.5v.1',
  na:'M3 8h10',
  info:'M8 1.5a6.5 6.5 0 1 0 0 13a6.5 6.5 0 0 0 0-13 M8 7v4m0-7v.1',
  pending:'M8 1.5a6.5 6.5 0 1 0 0 13a6.5 6.5 0 0 0 0-13 M8 4v4l2.5 1.5',
  stable:'M3 6h10M3 10h10',
  risk:'M8 2l6 6-6 6-6-6Z M8 5.5v3m0 2v.1',
  limit:'M8 1.5a6.5 6.5 0 1 0 0 13a6.5 6.5 0 0 0 0-13 M3.5 12.5l9-9',
  training:'M2 14V9h2v5zM7 14V6h2v8zM12 14V2h2v12z',
  validation:'M7 2a5 5 0 1 0 0 10A5 5 0 1 0 7 2M11 11l3.5 3.5',
  inside:'M8 1.5a6.5 6.5 0 1 0 0 13a6.5 6.5 0 0 0 0-13 M8 6a2 2 0 1 0 0 4a2 2 0 0 0 0-4',
  outside:'M3 13L13 3M5 3h8v8'
};

function addCue(node, cue, description) {
  const svg = document.createElementNS('http://www.w3.org/2000/svg','svg');
  const path = document.createElementNS(svg.namespaceURI,'path');
  path.setAttribute('d',cuePaths[cue]);
  svg.setAttribute('viewBox','0 0 16 16');
  svg.setAttribute('aria-hidden','true');
  svg.append(path);
  node.prepend(svg);
  node.classList.add('cue','cue-'+cue);
  if (description) {
    node.title = description;
    const hint = document.createElement('span');
    hint.className = 'cue-hint';
    hint.textContent = ' '+description;
    node.append(hint);
  }
}

function metricCue(value) {
  return value >= 0.5 && value <= 2 ? ['inside','Within twofold'] : ['outside','Outside twofold'];
}

function decorateTable(table, rows) {
  const keys = Array.from(table.tHead.rows[0].cells, th=>th.textContent.trim());
  const id = table.id;
  const facet = ['Verdict','Met','Result','Status','Conclusion','Assessment','Profile','Success','Progress','Priority','Use','Set'].find(k=>keys.includes(k));
  const options = new Map();
  for (const row of rows) {
    const cells = Array.from(row.cells);
    for (const [i,cell] of cells.entries()) {
      if (cell.childElementCount) continue;
      const column = keys[i], raw = cell.textContent.trim();
      if (!raw) continue;
      const value = Number(raw.replace(/%$/,''));
      const label = tableLabel(column,raw);
      if (facet && column === facet) {
        row.dataset.outcome = label;
        options.set(label,(options.get(label)||0)+1);
      }
      let cue = tableCue(id,column,raw), description;
      if (Number.isFinite(value)) {
        const ratio = (column.endsWith('Ratio') && id.startsWith('pk')) || ['Model / obs.','Model / observed'].includes(column);
        if (column === 'GMFE' || column === 'Fold error' || ratio) {
          [cue, description] = metricCue(value);
        } else if (id === 'local-rank' && column === 'Rank') {
          const estimated = Number(cells[keys.indexOf('Estimated')]?.textContent);
          if (estimated>0) {
            cue = value === estimated ? 'pass' : 'review';
            description = value === estimated ? 'Full rank' : 'Rank deficit';
          }
        }
      }
      if (cue || label !== raw) {
        cell.dataset.raw = raw;
        if (cue) {
          const chip = document.createElement('span');
          chip.textContent = label;
          addCue(chip,cue,description);
          cell.replaceChildren(chip);
        } else cell.textContent = label;
      }
      let fraction;
      if (column === 'Within 2× (%)' || (column === 'Within 2×' && raw.endsWith('%'))) fraction = value/100;
      if (['S1','ST','Max ST','Q²'].includes(column) || (column === 'Within 2×' && !raw.endsWith('%'))) fraction = value;
      if (id === 'local-rank' && column === 'Profiles') {
        const [count,total] = raw.split('/').map(Number);
        if (total>0) fraction = count/total;
      }
      if (fraction>=0 && fraction<=1) {
        const track=document.createElement('span'), filled=document.createElement('span');
        track.className='track';
        track.setAttribute('aria-hidden','true');
        filled.style.width=100*fraction+'%';
        track.append(filled);
        cell.append(track);
      }
    }
  }
  if (options.size<2 || rows.length<5 || options.size>24) return;
  const select = document.createElement('select');
  select.setAttribute('aria-label','Filter by '+facet.toLowerCase()+' in '+table.caption.textContent);
  select.add(new Option('All · '+facet,''));
  for (const [label,count] of options) select.add(new Option(label+' ('+count+')',label));
  return select;
}

function decorateComparison() {
  const grid = document.getElementById('model-table');
  if (!grid) return;
  for (const node of grid.querySelectorAll('tr[data-status] .badge, tr[data-status] .ok, tr[data-status] .alert')) {
    const cell = node.closest('td');
    if (node.matches('.ok,.alert')) addCue(node,...metricCue(Number(cell.dataset.sort)));
    else if (node.matches('.fitted,.modeled')) addCue(node,'info');
    else if (node.matches('.full,.deficit')) {
      const checks = !!node.closest('a');
      const failed = node.matches('.deficit');
      const unavailable = checks && node.textContent.startsWith('0/0 ');
      const cue = unavailable ? 'na' : failed ? (checks ? 'fail' : 'review') : 'pass';
      const hint = unavailable ? 'No applicable checks' : failed ? 'Failed checks' : 'All applicable checks passed';
      addCue(node,cue,checks ? hint : null);
    }
  }
}
