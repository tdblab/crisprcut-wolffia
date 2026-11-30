/* The species switcher must appear when the hub answers, list the other
   species, and stay invisible when the hub cannot be reached. */
const fs = require("fs");
const path = require("path");
const { JSDOM, VirtualConsole } = require("jsdom");

const SITE = process.argv[2] || "/home/claude/site";
let pass = 0, fail = 0;
const t = (n, ok, x) => { (ok ? pass++ : fail++);
  console.log(`${ok ? "  ok" : "FAIL"}  ${n}${x ? "   [" + x + "]" : ""}`); };

const REGISTRY = `__cc("species", [
  {"id":"bicyclus","species":"Bicyclus anynana","url":"https://x.test/bic/"},
  {"id":"zebrafish","species":"Danio rerio","url":"https://x.test/zf/"}]);`;

function run(hubReachable) {
  const html = fs.readFileSync(path.join(SITE, "index.html"), "utf8");
  const js = fs.readFileSync(path.join(SITE, "assets/app.js"), "utf8");
  const errors = [];
  const vc = new VirtualConsole();
  vc.on("jsdomError", (e) => errors.push(e.message));
  const dom = new JSDOM(html, { url: "https://example.org/",
    runScripts: "outside-only", virtualConsole: vc, pretendToBeVisual: true });
  const { window } = dom;
  const origCreate = window.document.createElement.bind(window.document);
  window.document.createElement = (tag) => {
    const el = origCreate(tag);
    if (String(tag).toLowerCase() !== "script") return el;
    let src = "";
    Object.defineProperty(el, "src", { configurable: true,
      get: () => src,
      set: (v) => {
        src = String(v);
        setTimeout(() => {
          if (src.includes("species.js")) {
            if (!hubReachable) { if (el.onerror) el.onerror(); return; }
            window.eval(REGISTRY);
            if (el.onload) el.onload();
            return;
          }
          const rel = src.replace(/^.*?\/?(data\/)/, "$1");
          const p = path.join(SITE, rel.split("?")[0]);
          if (!fs.existsSync(p)) { if (el.onerror) el.onerror(); return; }
          try { window.eval(fs.readFileSync(p, "utf8")); }
          catch (e) { errors.push(e.message); }
          if (el.onload) el.onload();
        }, 0);
      } });
    return el;
  };
  window.matchMedia = () => ({ matches: false, addListener() {}, removeListener() {} });
  window.scrollTo = () => {};
  window.eval(js);
  return { window, errors };
}

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

(async () => {
  const meta = (() => {
    const raw = fs.readFileSync(path.join(SITE, "data/meta.js"), "utf8");
    return JSON.parse(raw.slice(raw.indexOf(",") + 1, raw.lastIndexOf(");")));
  })();

  let { window, errors } = run(true);
  await sleep(900);
  const slot = window.document.querySelector("#spswitch");
  const sel = window.document.querySelector("#spsel");
  t("switcher appears when the hub answers", slot && !slot.hidden && sel != null);
  if (sel) {
    const opts = Array.from(sel.querySelectorAll("option")).map((o) => o.textContent.trim());
    t("current species is the first option", opts[0] === meta.species, opts[0]);
    t("the other species is offered",
      opts.some((o) => o !== meta.species && /Bicyclus|Danio/.test(o)),
      opts.join(" / "));
    t("all species is offered", opts.includes("All species"));
    t("current species has no link", sel.querySelector("option").value === "");
  } else { fail += 4; }
  t("no runtime errors with the hub up", errors.length === 0, errors[0] || "");
  window.close();

  ({ window, errors } = run(false));
  await sleep(900);
  const slot2 = window.document.querySelector("#spswitch");
  t("switcher stays hidden when the hub is unreachable",
    slot2 && slot2.hidden && !window.document.querySelector("#spsel"));
  t("the page still works without the hub",
    /protein-coding genes/.test(window.document.querySelector("#main").textContent));
  t("no runtime errors with the hub down", errors.length === 0, errors[0] || "");
  window.close();

  /* The hub lives at a fixed address. The project was renamed to CRISPRCut
     while the repository kept its original CRISPRCut spelling, so a blanket
     rename of the display name can silently rewrite this path and break the
     switcher on every site. Pin it. */
  const HUB_EXPECTED = "https://tirthadasbanerjee.com/CRISPRCut/";
  const appjs = fs.readFileSync(path.join(SITE, "assets/app.js"), "utf8");
  const hubLine = /const HUB = "([^"]+)"/.exec(appjs);
  t("hub address points at the live hub",
    !!hubLine && hubLine[1] === HUB_EXPECTED, hubLine ? hubLine[1] : "not found");

  console.log(`\n${pass}/${pass + fail} checks passed`);
  process.exit(fail ? 1 : 0);
})();
