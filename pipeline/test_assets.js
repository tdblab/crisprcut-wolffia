/* Every file index.html asks for must actually be in the folder, and the logo
   must carry its own width and height so a page with no stylesheet still
   looks like a page. Run it against any CRISPRCut folder, hub or species. */
const fs = require("fs");
const path = require("path");

const DIR = process.argv[2] || ".";
let pass = 0, fail = 0;
const t = (n, ok, x) => { (ok ? pass++ : fail++);
  console.log(`${ok ? "  ok" : "FAIL"}  ${n}${x ? "   [" + x + "]" : ""}`); };

const html = fs.readFileSync(path.join(DIR, "index.html"), "utf8");

// local files referenced by href= or src=, ignoring absolute urls and anchors
const refs = [...html.matchAll(/(?:href|src)="([^"]+)"/g)]
  .map((m) => m[1])
  .filter((u) => !/^(https?:|#|\.\/$|mailto:|data:)/.test(u))
  .map((u) => u.split("?")[0])
  .filter((u) => u && u !== "./");

const missing = refs.filter((u) => !fs.existsSync(path.join(DIR, u)));
t(`every referenced file is present (${refs.length} checked)`,
  missing.length === 0, missing.join(", "));

t("the stylesheet is referenced", /rel="stylesheet" href="assets\//.test(html));
t("the logo carries its own width and height",
  /class="mark"[^>]*\swidth="\d+"[^>]*\sheight="\d+"/.test(html)
  || /class="mark"[^>]*\sheight="\d+"[^>]*\swidth="\d+"/.test(html));

const css = refs.find((u) => u.endsWith(".css"));
if (css) {
  const text = fs.readFileSync(path.join(DIR, css), "utf8");
  t("stylesheet braces balance",
    (text.match(/{/g) || []).length === (text.match(/}/g) || []).length,
    `${(text.match(/{/g) || []).length} open`);
  const used = new Set([...text.matchAll(/var\((--[a-z0-9-]+)/g)].map((m) => m[1]));
  const defined = new Set([...text.matchAll(/^\s*(--[a-z0-9-]+)\s*:/gm)].map((m) => m[1]));
  const undef = [...used].filter((v) => !defined.has(v));
  t("every colour and size the stylesheet uses is defined in it",
    undef.length === 0, undef.join(", "));
}

console.log(`\n${pass}/${pass + fail} checks passed`);
process.exit(fail ? 1 : 0);
