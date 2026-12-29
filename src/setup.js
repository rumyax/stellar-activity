import { readFileSync } from 'node:fs';
import { heating } from './heating.js';

// The settings of a link of the chain from a file like config.json: its own block and the law that heats it, or with `published` the
// block of that name in `published` laid over its own, the setup of the paper that the link is checked against, with a heating of its
// own. Returns { config: the whole, with that block as it is used, cfg: the block, law (null in a file from before the law) }
export const setup = (file, link, published = false) => {
    const all = JSON.parse(readFileSync(file, 'utf8')), paper = all.published?.[link];
    if (!all[link]) throw new Error(`${file} has no \`${link}\``);
    if (published && !paper && !all[link].heating) throw new Error(`${file} has no published setup of \`${link}\``);
    if (!published && !all.heating && !all[link].heating) throw new Error(`${file} has no \`heating\`, neither the law nor one for \`${link}\` alone`);
    const cfg = published ? { ...all[link], ...paper } : all[link]; // (a file from before the law is as the paper has it already)
    return { config: { ...all, [link]: cfg }, cfg, law: all.heating ? heating(all.heating) : null };
};
