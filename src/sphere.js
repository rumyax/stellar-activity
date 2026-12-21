// Maps on the sphere: nTheta rows of colatitude θ from the north pole by nPhi columns of longitude φ, uniform in both. A map is
// a Float64Array or Float32Array of nTheta × nPhi values at the cell centers, row by row from the north, φ growing along a row

export const sphereGrid = (nTheta, nPhi) => {
    const dTheta = Math.PI / nTheta, dPhi = 2 * Math.PI / nPhi;
    const theta = Float64Array.from({ length: nTheta }, (_, j) => (j + 0.5) * dTheta);
    const phi = Float64Array.from({ length: nPhi }, (_, i) => (i + 0.5) * dPhi);
    const area = Float64Array.from({ length: nTheta }, (_, j) => (Math.cos(j * dTheta) - Math.cos((j + 1) * dTheta)) * dPhi); // of a cell of row j, unit sphere

    // bilinear between the four nearest centers, periodic in φ; beyond the first and the last row the rows themselves
    const sample = (map, th, ph) => {
        const y = Math.min(Math.max(th / dTheta - 0.5, 0), nTheta - 1), j = Math.min(Math.floor(y), nTheta - 2), wy = y - j;
        let x = ph / dPhi - 0.5;
        x -= nPhi * Math.floor(x / nPhi);
        const i = Math.floor(x), wx = x - i, i1 = i + 1 === nPhi ? 0 : i + 1, r0 = j * nPhi, r1 = r0 + nPhi;
        return (map[r0 + i] * (1 - wx) + map[r0 + i1] * wx) * (1 - wy) + (map[r1 + i] * (1 - wx) + map[r1 + i1] * wx) * wy;
    };

    return { nTheta, nPhi, cells: nTheta * nPhi, dTheta, dPhi, theta, phi, area, sample };
};

// the angle between two directions given by colatitude and longitude
export const separation = (th1, ph1, th2, ph2) => {
    const c = Math.cos(th1) * Math.cos(th2) + Math.sin(th1) * Math.sin(th2) * Math.cos(ph1 - ph2);
    return Math.acos(Math.min(Math.max(c, -1), 1));
};
