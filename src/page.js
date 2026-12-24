import { escape } from './charts.js';

// The shell of the report pages: cards with figures and legends, light and dark colors by CSS
// variables, and the hover script of the charts

export const legend = items => `<div class="legend">${items.map(([kind, name]) =>
    `<span><i class="key ${kind}"></i>${escape(name)}</span>`).join('')}</div>`;

export const figure = (title, subtitle, body, table = '') => `<figure class="card"><figcaption><h2>${escape(title)}</h2><p>${subtitle}</p></figcaption>${body}${table}</figure>`;

// a whole page around the body: light and dark colors, the hover script of the charts
export const page = (title, body) => `<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>${escape(title)}</title><style>${style}</style></head><body><main>${body}</main><div class="tooltip" role="status" hidden></div><script>${script}</script></body></html>`;

const style = `
:root { color-scheme: light; --page: #f9f9f7; --surface: #fcfcfb; --text: #0b0b0b; --text2: #52514e; --muted: #898781; --grid: #e1e0d9; --axis: #c3c2b7;
  --zone: #e6e5df; --border: rgba(11,11,11,0.10); --s1: #2a78d6; --s2: #eb6834; --s3: #1baf7a; --s4: #eda100; --s5: #e87ba4;
  --o1: #86b6ef; --o2: #5598e7; --o3: #2a78d6; --o4: #1c5cab; --o5: #104281; }
@media (prefers-color-scheme: dark) { :root:where(:not([data-theme="light"])) { color-scheme: dark; --page: #0d0d0d; --surface: #1a1a19; --text: #ffffff; --text2: #c3c2b7;
  --muted: #898781; --grid: #2c2c2a; --axis: #383835; --zone: #30302d; --border: rgba(255,255,255,0.10); --s1: #3987e5; --s2: #d95926; --s3: #199e70; --s4: #c98500; --s5: #d55181;
  --o1: #184f95; --o2: #256abf; --o3: #3987e5; --o4: #6da7ec; --o5: #9ec5f4; } }
:root[data-theme="dark"] { color-scheme: dark; --page: #0d0d0d; --surface: #1a1a19; --text: #ffffff; --text2: #c3c2b7; --muted: #898781; --grid: #2c2c2a; --axis: #383835;
  --zone: #30302d; --border: rgba(255,255,255,0.10); --s1: #3987e5; --s2: #d95926; --s3: #199e70; --s4: #c98500; --s5: #d55181;
  --o1: #184f95; --o2: #256abf; --o3: #3987e5; --o4: #6da7ec; --o5: #9ec5f4; }
* { box-sizing: border-box; }
body { margin: 0; background: var(--page); color: var(--text); font: 15px/1.5 system-ui, -apple-system, "Segoe UI", sans-serif; }
main { max-width: 1240px; margin: 0 auto; padding: 24px 16px 48px; }
header h1 { font-size: 26px; margin: 0 0 6px; } header p { color: var(--text2); max-width: 900px; margin: 0 0 20px; }
.card { background: var(--surface); border: 1px solid var(--border); border-radius: 12px; margin: 0 0 20px; padding: 18px 20px; }
figcaption h2 { font-size: 18px; margin: 0 0 2px; } figcaption p { color: var(--text2); margin: 0 0 10px; max-width: 900px; }
h3 { font-size: 15px; margin: 4px 0 0; } .panel p { color: var(--text2); font-size: 13px; margin: 0; }
img.view { width: 100%; max-width: 420px; height: auto; display: block; margin: 0 auto; }
img.map { width: 100%; height: auto; display: block; margin-top: 8px; } .panels.wide { grid-template-columns: repeat(auto-fill, minmax(520px, 1fr)); }
svg { width: 100%; height: auto; display: block; touch-action: none; } svg:focus { outline: 2px solid var(--s1); outline-offset: 2px; border-radius: 4px; }
.pair { display: grid; grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); gap: 16px; }
.panels { display: grid; grid-template-columns: repeat(auto-fill, minmax(300px, 1fr)); gap: 12px 20px; }
.legend { display: flex; flex-wrap: wrap; gap: 4px 18px; color: var(--text2); font-size: 13px; margin: 0 0 6px; }
.legend span { display: inline-flex; align-items: center; gap: 6px; }
.key { display: inline-block; width: 16px; } .key.line { height: 0; border-top: 2px solid var(--muted); border-radius: 1px; } .key.zone { height: 10px; background: var(--zone); border-radius: 2px; } .key.band { height: 10px; background: var(--s5); opacity: 0.5; border-radius: 2px; }
.key.dot { width: 8px; height: 8px; border-radius: 50%; background: var(--muted); margin: 0 4px; } .key.dot.s1 { background: var(--s1); } .key.dot.s2 { background: var(--s2); } .key.dot.s3 { background: var(--s3); } .key.dot.s4 { background: var(--s4); } .key.dot.s5 { background: var(--s5); }
.key.s1 { border-color: var(--s1); } .key.s2 { border-color: var(--s2); } .key.s3 { border-color: var(--s3); } .key.s4 { border-color: var(--s4); } .key.s5 { border-color: var(--s5); }
.key.o1 { border-color: var(--o1); } .key.o2 { border-color: var(--o2); } .key.o3 { border-color: var(--o3); } .key.o4 { border-color: var(--o4); } .key.o5 { border-color: var(--o5); } .key.dash { -webkit-mask: repeating-linear-gradient(90deg, #000 0 6px, transparent 6px 10px); mask: repeating-linear-gradient(90deg, #000 0 6px, transparent 6px 10px); }
.grid { stroke: var(--grid); stroke-width: 1; } .axis { stroke: var(--axis); stroke-width: 1; }
.tick { fill: var(--muted); font-size: 12px; font-variant-numeric: tabular-nums; } .axis-label { fill: var(--text2); font-size: 13px; }
.direct { fill: var(--text); font-size: 13px; } .direct.muted { fill: var(--text2); }
.zone { fill: var(--zone); } .band { fill: var(--s5); fill-opacity: 0.4; } .line { fill: none; stroke-width: 2; stroke-linejoin: round; stroke-linecap: round; }
.line.ref { stroke: var(--muted); } .line.s1 { stroke: var(--s1); } .line.s2 { stroke: var(--s2); } .line.s3 { stroke: var(--s3); } .line.s4 { stroke: var(--s4); } .line.s5 { stroke: var(--s5); }
.line.o1 { stroke: var(--o1); } .line.o2 { stroke: var(--o2); } .line.o3 { stroke: var(--o3); } .line.o4 { stroke: var(--o4); } .line.o5 { stroke: var(--o5); } .line.thin { stroke-width: 1.5; } .line.dash { stroke-dasharray: 6 4; stroke-linecap: butt; }
.dot { stroke: var(--surface); stroke-width: 2; } .dot.s1 { fill: var(--s1); } .dot.s2 { fill: var(--s2); } .dot.s3 { fill: var(--s3); } .dot.s4 { fill: var(--s4); } .dot.s5 { fill: var(--s5); } .dot.ref { fill: var(--muted); }
.crosshair { stroke: var(--text2); stroke-width: 1; } .focus { fill: none; stroke: var(--text); stroke-width: 2; }
details { margin-top: 6px; color: var(--text2); font-size: 13px; } summary { cursor: pointer; }
table { border-collapse: collapse; font-size: 13px; font-variant-numeric: tabular-nums; } .scroll { overflow-x: auto; }
th, td { padding: 4px 10px; text-align: right; border-bottom: 1px solid var(--grid); white-space: nowrap; } th { color: var(--text2); font-weight: 600; }
td.muted { color: var(--muted); } td.text, th.text { text-align: left; } td.wrap { white-space: normal; min-width: 240px; } th.wrap { white-space: normal; vertical-align: bottom; }
.tooltip { position: fixed; z-index: 10; pointer-events: none; background: var(--surface); border: 1px solid var(--border); border-radius: 8px;
  box-shadow: 0 4px 16px rgba(0,0,0,0.12); padding: 8px 10px; font-size: 13px; min-width: 140px; }
.tooltip .row { display: flex; align-items: center; gap: 8px; white-space: nowrap; } .tooltip strong { font-weight: 600; } .tooltip span.name { color: var(--text2); }
.tooltip .key { width: 12px; }`;

// hover and keyboard focus over the charts: the nearest column or point, its rows in a tooltip built by textContent
const script = `
const tip = document.querySelector('.tooltip');
const row = ([slot, value, name]) => {
  const div = document.createElement('div'), strong = document.createElement('strong'), span = document.createElement('span');
  div.className = 'row';
  if (slot !== null) { const key = document.createElement('i'); key.className = slot === 'zone' ? 'key zone' : 'key line ' + (typeof slot === 'number' ? 's' + slot : slot); div.append(key); }
  strong.textContent = value; span.textContent = name; span.className = 'name'; div.append(strong, span);
  return div;
};
for (const svg of document.querySelectorAll('svg[data-hover]')) {
  const data = JSON.parse(svg.dataset.hover), cross = svg.querySelector('.crosshair'), focus = svg.querySelector('.focus');
  let current = -1;
  const show = (i, clientX, clientY) => {
    current = i;
    const item = data.items[i];
    if (data.mode === 'columns') { cross.setAttribute('x1', item.x); cross.setAttribute('x2', item.x); cross.setAttribute('visibility', 'visible'); }
    else { focus.setAttribute('cx', item.x); focus.setAttribute('cy', item.y); focus.setAttribute('visibility', 'visible'); }
    tip.replaceChildren(...item.rows.map(row));
    tip.hidden = false;
    if (clientX === undefined) {
      const p = new DOMPoint(item.x, item.y ?? data.plot[1]).matrixTransform(svg.getScreenCTM());
      clientX = p.x, clientY = p.y;
    }
    const w = tip.offsetWidth, h = tip.offsetHeight;
    tip.style.left = Math.max(8, clientX + 16 + w > innerWidth ? clientX - 16 - w : clientX + 16) + 'px';
    tip.style.top = Math.max(8, Math.min(innerHeight - h - 8, clientY + 16)) + 'px';
  };
  const hide = () => { current = -1; tip.hidden = true; cross.setAttribute('visibility', 'hidden'); focus.setAttribute('visibility', 'hidden'); };
  svg.addEventListener('pointermove', event => {
    const p = new DOMPoint(event.clientX, event.clientY).matrixTransform(svg.getScreenCTM().inverse()), [x0, y0, x1, y1] = data.plot;
    if (p.x < x0 - 12 || p.x > x1 + 12 || p.y < y0 - 12 || p.y > y1 + 12) return hide();
    let best = -1, bestDistance = Infinity;
    data.items.forEach((item, i) => {
      const d = data.mode === 'columns' ? Math.abs(item.x - p.x) : Math.hypot(item.x - p.x, item.y - p.y);
      if (d < bestDistance) best = i, bestDistance = d;
    });
    if (data.mode === 'points' && bestDistance > 28) return hide();
    show(best, event.clientX, event.clientY);
  });
  svg.addEventListener('pointerleave', hide);
  svg.addEventListener('blur', hide);
  svg.addEventListener('focus', () => show(Math.max(current, 0)));
  svg.addEventListener('keydown', event => {
    const step = { ArrowRight: 1, ArrowUp: 1, ArrowLeft: -1, ArrowDown: -1 }[event.key];
    if (!step) return;
    event.preventDefault();
    show(Math.min(data.items.length - 1, Math.max(0, current + step)));
  });
}`;
