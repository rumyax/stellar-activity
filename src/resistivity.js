// A resistivity for sheets that thin down to what the grid can just resolve, as a setting of the MHD core (`anomalous` in mhd.js; all
// in its units): nothing until the current passes that of a sheet of the half-thickness `thickness` in the field `field`, J_c = B/δ,
// then growing with it, η = strength v_A δ (|J|/J_c − 1), up to strength v_A δ from 2 J_c on (v_A = `alfven`, the Alfvén speed beside
// the sheet). In the Sun a sheet thins to some meters, about the ions' inertial length, before the collisionless motions of electrons
// and ions reconnect it, at up to about 0.1 B v_A; no grid of ours reaches that. This stands in for them on the scale of the cells, in the
// form that Yokoyama & Shibata (1998, 2001) gave it, but with the threshold on the current and not on the drift speed |J|/ρ, so that
// sheets are held at one thickness whatever their density, and it takes nothing from a sheet a little thicker. A uniform resistivity
// would not do: it wears the wide sheet down before the flare and reconnects it several times slower
export const thinSheets = ({ thickness, strength }, { field, alfven }) => { const most = strength * alfven * thickness; return { threshold: field / thickness, coefficient: most, max: most, drift: false }; };
