import factory from "./milca_scaling.mjs";
import {loadModel} from "./model.mjs";
import {devices, rows} from "./measurements.mjs";

const ready = loadModel(factory, rows.flat());
const waiting = [];
let running = false;
// The newest request first, so that a click never waits for the fits without one tokamak.
onmessage = ({data}) => {
  for (let k = waiting.length; k--;) if (waiting[k].what === data.what && data.what !== "hide") waiting.splice(k, 1);
  if (data.what === "hide") waiting.unshift(data); else waiting.push(data);
  if (!running) work();
};
async function work() {
  running = true;
  try {
    const model = await ready;
    while (waiting.length) {
      await new Promise((done) => setTimeout(done));
      const job = waiting.pop(), {what} = job;
      if (what === "trend") postMessage({what, input: job.input, alone: model.trends(job.input), slopes: model.slopes(job.input)});
      if (what === "held") postMessage({what, held: model.trends(0)});
      if (what === "hide") postMessage({what, device: job.device, fit: model.fit(job.device)});
      if (what === "own") {
        law ??= model.fit(0);
        if (law[5] !== 0) throw new Error("no fit");
        const predicted = model.predict(job.point);
        postMessage({what, predicted, distance: [0, 1].map((kind) => model.distance(kind, job.point, predicted[0]))});
      }
    }
  } catch (error) {
    postMessage({error: String(error)});
  }
  running = false;
}
let law;
postMessage({what: "data", devices, rows});
