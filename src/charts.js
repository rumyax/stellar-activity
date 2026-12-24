// SVG charts of the report, drawn here and colored by the CSS variables of the page; data-hover carries what the hover script
// of the page shows: columns (a crosshair snaps to the nearest x) or points (the nearest within reach)

let charts = 0;

export const escape = s => String(s).replace(/[&<>"]/g, ch => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[ch]);
const superscript = n => String(n).replace(/[-0-9]/g, d => '⁻⁰¹²³⁴⁵⁶⁷⁸⁹'['-0123456789'.indexOf(d)]);
export const power = e => `10${superscript(e)}`;

// three significant digits, powers of ten beyond 0.01..99 999
export const format = (x, digits = 3) => {
    if (x === 0 || !Number.isFinite(x)) return String(x);
    const e = Math.floor(Math.log10(Math.abs(x)));
    if (e >= -2 && e < 5) return (+x.toPrecision(digits)).toLocaleString('en-US', { maximumSignificantDigits: digits });
    const mantissa = (x / 10 ** e).toFixed(digits - 1);
    return mantissa === '1.00' ? power(e) : `${mantissa}×${power(e)}`;
};

const scale = ({ min, max, log, reverse }, from, to) => {
    const f = log ? Math.log10 : x => x, a = f(min), b = f(max);
    return v => {
        const t = (f(v) - a) / (b - a);
        return from + (to - from) * (reverse ? 1 - t : t);
    };
};

const round = x => Math.round(x * 10) / 10;

// the class of a series: s1..s5 for the categorical slots, ref for a reference in gray, o1..o5 for the steps of the ordinal ramp;
// 'o3 dash' is a dashed line of step 3
export const slotClass = slot => typeof slot === 'number' ? `s${slot}` : slot;

// image: a picture (a data URI) filling the plot area, drawn first and without grid lines: maps and diagrams made of pixels;
// x and y: { min, max, log, reverse, ticks, format, label }; series: { name, slot (1..5, 'ref' or 'o1'..'o5'), points: [[x, y]], dots, dotsOnly };
// bands: { x0, x1, y0, y1, kind: 'band' | 'zone' } in data units, without y0 and y1 the whole height; labels: { x, y, text, anchor, dx, dy }; hover: { columns } or
// { points }, each column { x, rows } and point { x, y, rows }, a row [slot or null, value, name]; left: the margin for the y ticks
export const chart = ({ width = 560, height = 360, x, y, series = [], bands = [], labels = [], hover = null, label = '', left = 62, image = null }) => {
    const id = `c${++charts}`, m = { top: 14, right: 22, bottom: 48, left }, bottom = height - m.bottom, right = width - m.right;
    const X = scale(x, m.left, right), Y = scale(y, bottom, m.top), out = [];
    if (image) out.push(`<image href="${image}" x="${m.left}" y="${m.top}" width="${right - m.left}" height="${bottom - m.top}" preserveAspectRatio="none"/>`);
    for (const t of x.ticks) out.push(image ? '' : `<line class="grid" x1="${round(X(t))}" y1="${m.top}" x2="${round(X(t))}" y2="${bottom}"/>`,
        `<text class="tick" x="${round(X(t))}" y="${bottom + 18}" text-anchor="middle">${escape(x.format(t))}</text>`);
    for (const t of y.ticks) out.push(image ? '' : `<line class="grid" x1="${m.left}" y1="${round(Y(t))}" x2="${right}" y2="${round(Y(t))}"/>`,
        `<text class="tick" x="${m.left - 8}" y="${round(Y(t)) + 4}" text-anchor="end">${escape(y.format(t))}</text>`);
    out.push(`<line class="axis" x1="${m.left}" y1="${bottom}" x2="${right}" y2="${bottom}"/>`,
        `<line class="axis" x1="${m.left}" y1="${m.top}" x2="${m.left}" y2="${bottom}"/>`,
        `<text class="axis-label" x="${(m.left + right) / 2}" y="${height - 8}" text-anchor="middle">${escape(x.label)}</text>`,
        `<text class="axis-label" transform="translate(16 ${(m.top + bottom) / 2}) rotate(-90)" text-anchor="middle">${escape(y.label)}</text>`,
        `<clipPath id="${id}-plot"><rect x="${m.left}" y="${m.top}" width="${right - m.left}" height="${bottom - m.top}"/></clipPath>`,
        `<g clip-path="url(#${id}-plot)">`);
    for (const b of bands) {
        const x0 = X(b.x0), x1 = X(b.x1), y0 = b.y0 === undefined ? bottom : Y(b.y0), y1 = b.y1 === undefined ? m.top : Y(b.y1);
        out.push(`<rect class="${b.kind ?? 'band'}" x="${round(Math.min(x0, x1))}" y="${round(Math.min(y0, y1))}" width="${round(Math.abs(x1 - x0))}" height="${round(Math.abs(y1 - y0))}"/>`);
    }
    for (const s of series.filter(s => !s.dotsOnly)) {
        const d = s.points.map(([px, py], i) => `${i ? 'L' : 'M'}${round(X(px))} ${round(Y(py))}`).join('');
        out.push(`<path class="line ${slotClass(s.slot)}" d="${d}"/>`);
    }
    out.push('</g>');
    for (const s of series.filter(s => s.dots)) for (const [px, py] of s.points)
        out.push(`<circle class="dot ${slotClass(s.slot)}" cx="${round(X(px))}" cy="${round(Y(py))}" r="${s.slot === 'ref' ? 3 : 4}"/>`);
    for (const l of labels) {
        if (l.leader) out.push(`<line class="leader" x1="${round(X(l.leader[0]))}" y1="${round(Y(l.leader[1]))}" x2="${round(X(l.x) + (l.dx ?? 0))}" y2="${round(Y(l.y) + (l.dy ?? 0))}"/>`);
        out.push(`<text class="${l.kind ?? 'direct'}" x="${round(X(l.x) + (l.dx ?? 0))}" y="${round(Y(l.y) + (l.dy ?? 0))}" text-anchor="${l.anchor ?? 'start'}">${escape(l.text)}</text>`);
    }
    let data = '';
    if (hover) {
        const plot = [m.left, m.top, right, bottom];
        data = hover.columns
            ? { mode: 'columns', plot, items: hover.columns.map(c => ({ x: round(X(c.x)), rows: c.rows })) }
            : { mode: 'points', plot, items: hover.points.map(p => ({ x: round(X(p.x)), y: round(Y(p.y)), rows: p.rows })) };
        out.push(`<line class="crosshair" x1="0" y1="${m.top}" x2="0" y2="${bottom}" visibility="hidden"/>`,
            `<circle class="focus" r="7" visibility="hidden"/>`);
        data = ` tabindex="0" data-hover="${escape(JSON.stringify(data))}"`;
    }
    return `<svg viewBox="0 0 ${width} ${height}" role="img" aria-label="${escape(label)}"${data}>${out.join('')}</svg>`;
};

// ticks of a log axis at 1, 2, 5 or 1, 3 times the powers of ten within [min, max]
export const logTicks = (min, max, steps = [1]) => {
    const ticks = [];
    for (let e = Math.floor(Math.log10(min)); e <= Math.ceil(Math.log10(max)); e++)
        for (const s of steps) if (s * 10 ** e >= min * (1 - 1e-9) && s * 10 ** e <= max * (1 + 1e-9)) ticks.push(+(s * 10 ** e).toPrecision(6));
    return ticks;
};
