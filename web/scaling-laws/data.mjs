// Writes the tokamak set for the page and for the native program:
//   node data.mjs STD5.csv OUTDIR, or with measurements.mjs of the published page in place of STD5.csv
// STD5.csv: standard set of the ITPA H-mode database, https://osf.io/drwcq, CC-BY 4.0. Current, field and loss power
// change sign with their direction, which is dropped. Devices with two walls are one device.
import {createHash} from "node:crypto";
import {readFileSync, writeFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const names = ["IP", "BT", "NEL", "PLTH", "RGEO", "DELTA1", "KAPPAA", "EPS", "MEFF", "TAUTH"];
const [source, out] = process.argv.slice(2);
const {devices, rows} = source.endsWith(".mjs") ? await published(source) : table(readFileSync(source));

async function published(file) {
  const {devices, rows: flat} = await import(pathToFileURL(resolve(file))), width = names.length + 2;
  return {devices, rows: Array.from({length: flat.length / width}, (_, k) => flat.slice(width * k, width * (k + 1)))};
}

function table(bytes) {
  if (createHash("sha256").update(bytes).digest("hex") !== "67601c2da5c51f90cf6298ff499cccc74d09ac80c2b98c7dde0d8db3ebb9ac5b")
    throw new Error("another version of STD5.csv");
  const [head, ...lines] = bytes.toString().trim().split(/\r?\n/).map((l) => l.split(","));
  const columns = names.map((c) => head.indexOf(c));
  const same = {AUGW: "AUG", JETILW: "JET"}, devices = [], shots = new Map(), rows = [];
  for (const l of lines) {
    const wall = l[head.indexOf("TOK")], device = same[wall] ?? wall, shot = wall + l[head.indexOf("SHOT")];
    if (!devices.includes(device)) devices.push(device);
    if (!shots.has(shot)) shots.set(shot, shots.size + 1);
    rows.push([devices.indexOf(device) + 1, shots.get(shot), ...columns.map((c) => Number(Math.abs(Number(l[c])).toPrecision(6)))]);
  }
  return {devices, rows};
}

writeFileSync(`${out}/measurements.mjs`, `export const devices = ${JSON.stringify(devices)};\nexport const rows = [\n${rows.map((r) => r.join()).join(",\n")}\n];\n`);
writeFileSync(`${out}/rows.txt`, `${rows.length}\n${rows.map((r) => [r[0], r[1], ...r.slice(2).map(Math.log)].join(" ")).join("\n")}\n`);
writeFileSync(`${out}/rows.csv`, `DEVICE,${names}\n${rows.map((r) => [devices[r[0] - 1], ...r.slice(2)].join()).join("\n")}\n`);
