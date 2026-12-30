// Deterministic load envelopes. Each point is one actual sample of one station.
import { api } from './api.js';
import { el, clear, fmt } from './util.js';

const components = ['Fx', 'Fy', 'Fz', 'Mx', 'My', 'Mz', 'Mb', 'Mt'];
const unit = k => k.startsWith('F') ? 'N' : 'N·m';
const method = m => ({fsm:'Force summation', mam:'Mode acceleration', mdm:'Mode displacement', aero:'Aerodynamic'})[m] || m;
const label = s => s.replace(/^studio_/, '');
const num = n => n == null ? '—' : fmt(n, 7);
const option = (value, text) => el('option', { value, text });
const field = (name, ctrl) => el('label.lv-field', {}, el('span', { text: name }), ctrl);
const heading = text => el('h4', { text });
const note = text => el('div.lv-note', { text });
const link = (token, kind, text, args = {}) => el('a.btn.small', { text, download: true,
  href: '/api/load_download?' + new URLSearchParams({ token, kind, ...args }) });

function plot(points, x, y, active, best, inspect, k) {
  const svg = (tag, attrs, ...children) => {
    const e = document.createElementNS('http://www.w3.org/2000/svg', tag);
    for (const [k,v] of Object.entries(attrs)) e.setAttribute(k,v);
    e.append(...children);
    return e;
  };
  const chart = svg('svg', { viewBox:'0 0 700 314', class:'lv-chart', role:'group',
    'aria-label':x + ' and ' + y + ' load envelope' });
  const scale = [];
  for (const [k, horizontal] of [[x,true],[y,false]]) {
    const a = points.reduce((v,p)=>Math.min(v,p[k]), Infinity);
    const b = points.reduce((v,p)=>Math.max(v,p[k]), -Infinity);
    const pad = (b-a || Math.abs(a) || 1)*.08;
    const lo = a-pad, hi = b+pad;
    scale.push((horizontal?552:-226)/(hi-lo));
    const pos = v => horizontal ? 98+552*(v-lo)/(hi-lo) : 259-226*(v-lo)/(hi-lo);
    for (let i=0;i<=4;i++) {
      const val = lo+(hi-lo)*i/4, c = pos(val);
      chart.append(svg('line', horizontal ? { x1:c,x2:c,y1:33,y2:259 } : { x1:98,x2:650,y1:c,y2:c }));
      chart.append(svg('text', { x:horizontal?c:87, y:horizontal?281:c+4,
        'text-anchor':horizontal?'middle':'end' }, fmt(val,4)));
    }
    if (lo<0 && hi>0) chart.append(svg('line', horizontal ?
      { class:'zero', x1:pos(0), x2:pos(0), y1:33,y2:259 } :
      { class:'zero', y1:pos(0), y2:pos(0), x1:98,x2:650 }));
    chart.append(svg('text', { x:horizontal?374:98, y:horizontal?306:18,
      'text-anchor':horizontal?'middle':'start', class:'axis' }, k+' ('+unit(k)+')'));
    for (const p of points) p[horizontal?'px':'py'] = pos(p[k]);
  }
  chart.append(svg('polygon', { points: points.map(p=>p.px+','+p.py).join(' ') }));
  // Intersect the constant-combination line with the four plot edges.
  const h=points[best], dx=-k*scale[0], dy=scale[1];
  const ends=[];
  for (const t of [(98-h.px)/dx,(650-h.px)/dx,(33-h.py)/dy,(259-h.py)/dy]) {
    const u=h.px+t*dx, v=h.py+t*dy;
    if (u>=97.999 && u<=650.001 && v>=32.999 && v<=259.001) ends.push([t,u,v]);
  }
  if (ends.length>=2) {
    ends.sort((p,q)=>p[0]-q[0]);
    const u=ends[0], v=ends[ends.length-1];
    chart.append(svg('line',{class:'support',x1:u[1],y1:u[2],x2:v[1],y2:v[2]},
      svg('title',{},'Constant load combination at the governing value')));
  }
  function marker(i, cls, r) {
    const p = points[i];
    const title = label(p.run)+' · '+num(p.t)+' s · '+x+' '+num(p[x])+' · '+y+' '+num(p[y]);
    const dot = svg('circle', { cx:p.px, cy:p.py, r, class:cls }, svg('title',{},title));
    dot.addEventListener('click', () => inspect(i));
    chart.append(dot);
  }
  points.forEach((_,i)=>marker(i,'vertex',3.6));
  marker(best,'best',7);
  if (active!==best) marker(active,'picked',6);
  return chart;
}

function combinationPanel(data, g, extreme) {
  const stations = [...new Set(data.groups.filter(v=>v.method===g.method &&
    g.runs.every(r=>v.runs.includes(r))).map(v=>v.station))];
  const rows=el('div.lv-terms');
  const result=el('div');
  let seq=0;
  const reset = ()=>{ seq++; clear(result); };
  const outUnit=el('select',{'aria-label':'Combination units',onchange:()=>{reset();units();}},
    option('N·m','N·m'),option('N','N'));
  function units(){
    for (const row of rows.children) {
      const u=unit(row.children[1].value);
      row.children[3].textContent = outUnit.value===u?'1':u==='N'?'m':'1/m';
    }
  }
  function add(c='Fz',w=1) {
    reset();
    const station=el('select',{'aria-label':'Term station',onchange:reset},stations.map(n=>option(n,n)));
    const component=el('select',{'aria-label':'Term component',onchange:()=>{reset();units();}},
      components.map(k=>option(k,k+' ('+unit(k)+')')));
    station.value=g.station;
    component.value=c;
    const coef=el('input',{type:'number','aria-label':'Term coefficient',value:w,step:'any',oninput:reset});
    const term=el('div.lv-term',{},station,component,coef,el('span'),el('button.btn.small',
      {text:'Remove',onclick:()=>{term.remove();reset();}}));
    rows.append(term);
    units();
  }
  add('Mb');
  async function solve() {
    const terms=Array.from(rows.children,r=>[r.children[0].value,r.children[1].value,r.children[2].valueAsNumber]);
    reset();
    const id=seq;
    if (!terms.length || !terms.every(t=>Number.isFinite(t[2]))) {
      result.append(note('Enter a finite coefficient for every term.'));
      return;
    }
    result.append(note('Searching simultaneous samples…'));
    try {
      const response=await api.loadView({action:'combination',token:data.token,terms,family:g.family,extreme});
      if (id!==seq || !result.isConnected) return;
      const best=response.rows[0];
      const show=async r=>{
        const request=++seq;
        const args={series:r.id,sample:r.sample};
        const links=el('div.lv-actions',{},link(data.token,'sample','Sample CSV',args));
        if (r.deck) links.append(link(data.token,'deck','Nodal deck',args));
        const selection=el('div.lv-detail',{},el('div.lv-bar',{},el('strong.lv-value',
          {text:num(r.value)+' '+outUnit.value}),links),
          note(label(r.run)+' · '+r.source+' · t '+num(r.t)+' s · sample '+r.sample));
        clear(result).append(selection);
        const table=el('table',{},el('thead',{},el('tr',{},['Run','V (m/s)','H (m)','Time (s)','Value ('+outUnit.value+')',''].map(text=>el('th',{text})))));
        for (const item of response.rows) {
          table.append(el('tr'+(item===r?'.selected':''),{},
            [label(item.run),num(item.V),num(item.H),num(item.t),num(item.value)].map(text=>el('td',{text})),
            el('td',{},el('button.btn.small',{text:item===best?'Governing':'Inspect',disabled:item===r,
              onclick:()=>show(item)}))));
        }
        result.append(el('div.lv-scroll',{},table));
        try {
          const sample=await api.loadView({action:'sample',token:data.token,...args});
          if (request!==seq) return;
          const parts=terms.map(([station,c,w])=>{
            const value=sample.rows.find(v=>v.station===station && v.method===g.method)[c];
            return station+'.'+c+' '+num(value)+' × '+num(w);
          });
          selection.append(note(parts.join('  +  ')));
        } catch(e) { selection.append(note(e.message)); }
      };
      await show(best);
    } catch (e) {
      if (id===seq) clear(result).append(el('div.lv-error',{role:'alert',text:e.message}));
    }
  }
  return el('details.lv-card.lv-combine',{},el('summary',{text:'Combine loads across stations'}),
    note(method(g.method)+' · '+(extreme==='max'?'Maximum':'Minimum')+' across all time samples. Coefficients carry the units shown at right.'),
    el('div.lv-actions',{},el('span',{text:'Result unit'}),outUnit),
    rows, el('div.lv-actions',{},el('button.btn.small',{text:'Add term',onclick:()=>add()}),
      el('button.btn.acid.small',{text:'Search histories',onclick:solve})),result);
}

export async function renderLoads(run, runs, main, ctrls) {
  const key = 'loads/' + run.name;
  let saved = {};
  try { saved = JSON.parse(sessionStorage.getItem(key) || '{}') || {}; } catch {}
  const choices = [run, ...runs.filter(r=>r.name!==run.name)];
  const boxes = choices.map((r,i)=>el('input', { type:'checkbox', value:r.name,
    checked: !i || !!saved.runs?.includes(r.name), disabled:!i }));
  const rebuild = el('button.btn.acid', { text:'Rebuild', onclick:()=>load(true) });
  const choose = (name,k) => {
    const s = el('select', {'aria-label':name}, components.map(c=>option(c,c+' ('+unit(c)+')')));
    s.value = k;
    s.onchange = () => load(false);
    return s;
  };
  const x = choose('Horizontal component', saved.x || 'Mb');
  const y = choose('Vertical component', saved.y || 'Mt');
  const group = el('select', { 'aria-label':'Station and method' });
  const weight = el('input', { type:'number', step:'any', value:String(saved.weight ?? 0),
    'aria-label':'Second coefficient' });
  const sign = el('select', { 'aria-label':'Extreme' }, option('max','Maximum'), option('min','Minimum'));
  sign.value = saved.sign==='min' ? 'min' : 'max';
  const formula = note('');
  const state = el('div.lv-note', { role:'status' });
  const exports = el('div.lv-actions');
  const wrap = el('div.lv-controls', {}, heading('Source runs'),
    el('div.lv-runs', {}, choices.map((r,i)=>el('label', {title:r.title}, boxes[i], label(r.name)))),
    rebuild, state, heading('Envelope'), field('Station · method',group),
    el('div.lv-pair',{},field('Horizontal',x),field('Vertical',y)),
    heading('Linear combination'), formula, field('Coefficient k',weight), field('Find',sign),
    heading('Export all groups'), exports);
  ctrls.append(wrap);
  const body = el('div.lv');
  main.append(body);
  let revision = 0, data, chosen, active, best, score, sampleRevision = 0;
  let snapshotRuns = [];
  const selected = () => boxes.filter(b=>b.checked).map(b=>b.value);
  const persist = () => {
    if (!chosen) return;
    saved = { runs:snapshotRuns, x:x.value, y:y.value, group:chosen.family, sign:sign.value,
      weight:weight.value, active:active==null?null:chosen.vertices[active]?.sample,
      series:active==null?null:chosen.vertices[active]?.id };
    try { sessionStorage.setItem(key,JSON.stringify(saved)); } catch {}
  };
  function dirty() {
    revision++;
    data = null;
    clear(group); clear(exports); clear(body).append(note('Choose Rebuild to combine the checked runs.'));
    state.textContent = 'Run selection changed.';
    rebuild.disabled = false;
    x.disabled = y.disabled = false;
  }
  boxes.forEach(b=>b.onchange=dirty);
  async function load(fresh) {
    const id = ++revision;
    clear(exports); clear(body); clear(group);
    const names = selected();
    if (x.value===y.value) {
      state.textContent='Select two different components.';
      body.append(note(state.textContent));
      return;
    }
    rebuild.disabled = x.disabled = y.disabled = true;
    state.textContent = 'Reading load histories…';
    body.append(note('Checking source files and calculating the envelope…'));
    try {
      const request = !fresh && data ? {token:data.token} : {runs:names};
      const result = await api.loadView({...request,pair:[x.value,y.value]});
      if (revision !== id || !main.isConnected) return;
      snapshotRuns = names;
      data = result;
      data.groups.sort((a,b)=>Number(b.runs.includes(run.name))-Number(a.runs.includes(run.name)) ||
        Number(b.station==='root')-Number(a.station==='root') || a.station.localeCompare(b.station) ||
        a.method.localeCompare(b.method));
      for (const g of data.groups) {
        const suffix = g.runs.length===names.length?'':' · '+g.runs.map(label).join(', ');
        group.append(option(g.family, g.station+' · '+g.method.toUpperCase()+suffix));
      }
      if (data.groups.some(g=>g.family===saved.group)) group.value=saved.group;
      state.textContent = data.groups.length+' groups · '+data.samples.toLocaleString('en-US')+' samples. Rebuild after a rerun.';
      exports.append(link(data.token,'csv','Vertices CSV',{x:x.value,y:y.value}),
        link(data.token,'archive','SQLite'));
      compute(true);
    } catch (e) {
      if (revision!==id) return;
      data = null; clear(group); clear(exports);
      state.textContent = 'Could not calculate loads.';
      clear(body).append(el('p.lv-error',{role:'alert',text:e.message}));
    } finally {
      if (revision===id) rebuild.disabled = x.disabled = y.disabled = false;
    }
  }
  function compute(restore=false) {
    if (!data || !group.value || data.pair[0]!==x.value || data.pair[1]!==y.value) return;
    body.querySelector(".lv-combine")?.remove();
    chosen = data.groups.find(g=>g.family===group.value);
    const k = weight.valueAsNumber, a=x.value, b=y.value;
    const ku = unit(a)===unit(b)?'dimensionless':unit(a)==='N'?'1/m':'m';
    formula.textContent = a+' + k × '+b+ (ku==='dimensionless'?'   (dimensionless k)':'   (k in '+ku+')');
    if (!Number.isFinite(k)) {
      clear(body).append(note('Enter a finite coefficient.'));
      return;
    }
    score = v => v[a] + k*v[b];
    const vs = chosen.vertices;
    if (!vs.every(p=>Number.isFinite(score(p)))) {
      clear(body).append(note('This combination exceeds the numeric range.'));
      return;
    }
    const dir = sign.value==='min'?-1:1;
    best = vs.reduce((i,p,j)=>dir*score(p)>dir*score(vs[i])?j:i,0);
    const idx = restore && chosen.family===saved.group && saved.x===a && saved.y===b ?
      vs.findIndex(p=>p.id===saved.series && p.sample===saved.active) : -1;
    inspect(idx<0?best:idx);
  }
  async function inspect(i) {
    const seq = ++sampleRevision;
    active=i;
    persist();
    const g=chosen, pts=g.vertices, v=pts[i], a=x.value, b=y.value;
    const ref=pts[best];
    const next = step=>inspect((active+step+pts.length)%pts.length);
    const metric = (caption,value,cls='')=>el('div.lv-metric'+cls,{},el('span',{text:caption}),el('strong',{text:value}));
    const nav = el('div.lv-actions',{},
      el('button.btn.small',{'aria-label':'Previous vertex',text:'←',onclick:()=>next(-1)}),
      el('label', {}, 'Vertex ',el('input.lv-index',{type:'number', min:1, max:pts.length, value:i+1,
        'aria-label':'Vertex number', onchange:e=>{
          const n=e.target.valueAsNumber;
          if (Number.isInteger(n) && n>0 && n<=pts.length) inspect(n-1);
          else e.target.value=i+1;
        }}),' / '+pts.length),
      el('button.btn.small',{'aria-label':'Next vertex',text:'→',onclick:()=>next(1)}),
      el('button.btn.small',{text:'Governing point', disabled:i===best, onclick:()=>inspect(best)}));
    const card=el('section.lv-card',{},el('div.lv-bar',{},
      el('h2',{text:g.station+' · '+method(g.method)}),
      el('span',{text:g.n.toLocaleString('en-US')+' samples · '+g.series+' histories'})),
      el('div.lv-metrics',{},
        metric(sign.options[sign.selectedIndex].text+' ('+unit(a)+')',num(score(ref)),'.governing'),
        metric(a+' ('+unit(a)+')',num(v[a])),metric(b+' ('+unit(b)+')',num(v[b])),
        metric('Time (s)',num(v.t))),
      plot(pts,a,b,active,best,inspect,weight.valueAsNumber),
      el('div.lv-bar',{},nav,
        el('span.lv-key',{text:i===best?'● Governing point':'Selected value '+num(score(v))+' '+unit(a)})),
      note('Dashed line = governing combination. Select a point to inspect its load vector.'),
      note(g.basis+' · '+g.symmetry), note('Included runs · '+g.runs.map(label).join(', ')));
    const details=el('div',{},note('Reading simultaneous loads…'));
    const row = el('div.lv-bar',{},el('h2',{text:'Simultaneous loads'}));
    const links=el('div.lv-actions',{},link(data.token,'sample','Sample CSV',{series:v.id,sample:v.sample}));
    if (v.deck) links.append(link(data.token,'deck','Nodal deck',{series:v.id,sample:v.sample}));
    row.append(links);
    const about=el('section.lv-card',{},row,
      el('div.lv-source',{text:[label(v.run),v.V==null?'':'V '+num(v.V)+' m/s',v.H==null?'':'H '+num(v.H)+' m',
        't '+num(v.t)+' s','Series '+v.id+' · sample '+v.sample].filter(Boolean).join('   /   ')}),
      details, note(v.deck?'Deck includes aerodynamic and inertia loads at this time. Do not add inertia again.':
        'No nodal deck for this sample. For discrete gusts and maneuvers enable critical_load_sets and loads_hull_sets to save Mb/Mt vertices.'),
      note(g.axes),note((g.net?'Net loads':'Aerodynamic only')+(g.load_scope?' · Excluded: '+g.load_scope:'')));
    const multi=body.querySelector('.lv-combine');
    clear(body).append(card, multi || combinationPanel(data,g,sign.value), about);
    try {
      const s=await api.loadView({token:data.token,action:'sample',series:v.id,sample:v.sample});
      if (seq!==sampleRevision || !details.isConnected) return;
      const table=el('table',{}, el('thead',{},el('tr',{},
        ['Station','Method',...components].map(c=>el('th',{text:c})))),
        el('tbody',{},s.rows.map(r=>el('tr'+(r.id===v.id?'.selected':''),{title:r.axes},
          el('td',{text:r.station}),el('td',{text:r.method.toUpperCase()}),
          components.map(c=>el('td',{text:num(r[c]),title:r[c]==null?'Unavailable':r[c]+' '+unit(c)}))))));
      clear(details).append(el('div.lv-scroll',{},table), note('Forces in N · moments in N·m · — unavailable'),
        el('details',{},el('summary',{text:'Source and configuration'}),note(s.source),
          note('SHA-256 '+s.config_sha256),note(Object.entries(s.conditions).map(([k,v])=>k+' '+v).join(' · '))));
    } catch (e) {
      clear(details).append(el('p.lv-error',{role:'alert',text:e.message}));
    }
  }
  weight.oninput=sign.onchange=group.onchange=()=>compute();
  await load(true);
}
