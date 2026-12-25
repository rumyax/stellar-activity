// The cells of a stretched axis (stage 5g), from `low` to `high`: about `cell` wide between `from` and `to` of each of the
// `zones` (its ends if left out), the narrowest where they overlap, and wider by `growth` of the way out of a zone, so that
// neighbors differ little and both ends are met exactly. Returns the widths; `symmetric`, those of an axis from −high to high,
// the zones given on the positive side
export const axis = ({ low = 0, high, zones, growth = 0.08, symmetric = false }) => {
    if (symmetric) { const half = axis({ high, zones, growth }); return [...half].reverse().concat(half); }
    const size = x => Math.min(...zones.map(({ from = low, to = high, cell }) => cell + growth * Math.max(0, from - x, x - to)));
    // the number of cells below x is ∫ dx / size, stretched a little to a whole number of them
    const points = 20000, step = (high - low) / points, below = new Float64Array(points + 1);
    for (let q = 0; q < points; q++) below[q + 1] = below[q] + step / size(low + (q + 0.5) * step);
    const n = Math.max(1, Math.round(below[points])), edges = [low];
    for (let i = 1, q = 0; i < n; i++) {
        const want = i * below[points] / n;
        while (below[q + 1] < want) q++;
        edges.push(low + (q + (want - below[q]) / (below[q + 1] - below[q])) * step);
    }
    edges.push(high);
    return edges.slice(1).map((x, i) => x - edges[i]);
};
