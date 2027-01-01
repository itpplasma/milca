import factory from "./milca_map.mjs";
import {loadMap} from "./model.mjs";
import {cases, tables} from "./tables.mjs";

const SAMPLES = 2000, PART = 100;
const maps = {};
let latest = 0;
const pause = () => new Promise((done) => setTimeout(done));

onmessage = async ({data: {id, plant, change, density, heating, axes}}) => {
  latest = id;
  await pause(); // of several waiting requests only the last is computed
  try {
    maps[plant] ??= loadMap(factory, tables, cases[plant]);
    const map = await maps[plant];
    if (id !== latest) return;
    const {node, limits, options} = map;
    if (!change) return postMessage({id, plant, node, limits, options});
    const delta = map.change(change.size, change.field);
    for (const name of ["confinement_time", "helium_time_ratio", "impurity_concentration"]) delta[node[name].at] += Math.log(change[name]);
    const states = map.states(delta, density, heating), drawn = axes ? {axes, grid: map.grid(delta, axes.density, axes.temperature)} : {};
    postMessage({id, states, ...drawn});
    await pause();
    if (id !== latest) return;
    if (axes) postMessage({id, best: map.best(delta)});
    // The errors of the laws belong to the state at the operating point.
    if (axes) map.states(delta, density, heating);
    const fusion = new Float64Array(SAMPLES);
    for (let k = 0; k < SAMPLES; k += PART) {
      await pause();
      if (id !== latest) return;
      fusion.set(map.draw(k === 0, PART, delta, density, heating), k);
      if (k + PART === 400 || k + PART === SAMPLES) postMessage({id, fusion: fusion.slice(0, k + PART), done: k + PART === SAMPLES});
    }
  } catch (error) {
    postMessage({id, error: String(error)});
  }
};
