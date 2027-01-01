// Writes the tables and examples as one JavaScript module:
//   node tables.mjs OUTPUT.mjs
// The entries are rewritten for the namelist input of LFortran, which reads lines of at most
// 255 characters, no text over two lines, and takes '46*x' inside of quotes as a repetition.
// Long texts, which the map does not use, are cut. Numbers and names stay.
import {readFileSync, writeFileSync} from "node:fs";

const top = new URL("../../", import.meta.url);
export const CASES = ["iter", "stellaris"];
const TOPICS = ["core", "mhd", "neoclassical", "transport", "edge", "sources"]; // as in map_init

export function rewrite(text) {
  let out = "", line = "", entry = "";
  const close = () => { out += `${line.trim()}\n`; line = ""; };
  const put = () => {
    if (line.length + entry.length > 240) close();
    line += entry;
    entry = "";
  };
  for (let token of text.match(/'(?:[^']|'')*'|![^\n]*|\w+\s*=|[^'!\s]+|\s+/g)) {
    if (token[0] === "!") continue;
    if (token[0] === "'") {
      token = token.replace(/\n/g, "").replace(/^'([\d.]+(?:e-?\d+)?)\*/, "'($1)*");
      if (token.length > 180) token = `${token.slice(0, 178).replace(/'+$/, "")}'`;
    } else if (/^\s+$/.test(token)) token = " ";
    if (token[0] === "&") { put(); close(); } else if (token.endsWith("=")) put(); // a new group, a new entry
    entry += token;
  }
  put();
  close();
  return out.trimStart();
}

if (process.argv[2]) {
  const read = (name) => rewrite(readFileSync(new URL(name, top), "utf8"));
  const tables = Object.fromEntries(TOPICS.map((t) => [`${t}.nml`, read(`knowledge/${t}.nml`)]));
  const cases = Object.fromEntries(CASES.map((c) => [c, read(`examples/operating-map/${c}.nml`)]));
  writeFileSync(process.argv[2], `export const tables = ${JSON.stringify(tables)};\nexport const cases = ${JSON.stringify(cases)};\n`);
}
