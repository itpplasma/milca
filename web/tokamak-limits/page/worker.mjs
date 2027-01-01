import factory from "./milca_tokamak.mjs";
import {loadModel} from "./model.mjs";

const ready = loadModel(factory);
onmessage = async ({data: {id, par, ramp}}) => {
  try {
    const model = await ready;
    const limits = model.limits(par);
    const run = limits.status ? {status: limits.status, nrec: 0} : model.run(par, ramp);
    postMessage({id, limits, run});
  } catch (error) {
    postMessage({id, error: String(error)});
  }
};
