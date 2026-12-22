// Check the website's JavaScript model against values computed by the Python package.
// Run after `python scripts/build_site.py`:   node scripts/check_site_model.mjs
import { readFileSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";

const root = join(dirname(fileURLToPath(import.meta.url)), "..");
const model = await import(pathToFileURL(join(root, "site", "assets", "model.js")).href);
const ref = JSON.parse(readFileSync(join(root, "_site", "data", "reference.json"), "utf8"));
const params = Object.fromEntries(
  JSON.parse(readFileSync(join(root, "_site", "data", "electrolyzers.json"), "utf8"))
    .electrolyzers.map((e) => [e.id, e.params]),
);

let worst = 0;
for (const c of ref.cases) {
  const v = model.contributions(c.j, c.T, c.P, c.w, params[c.id]);
  worst = Math.max(
    worst,
    Math.abs(v.rev - c.V_rev),
    Math.abs(v.act - c.V_act),
    Math.abs(v.ohm - c.V_ohm),
    Math.abs(model.thermoneutralVoltage(c.T) - c.V_tn),
  );
}

console.log(`${ref.cases.length} cases, largest difference ${worst.toExponential(2)} V`);
if (!(worst <= ref.tolerance_V)) {
  console.error(`JavaScript model differs from Python by more than ${ref.tolerance_V} V`);
  process.exit(1);
}
