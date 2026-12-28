// Renders docs/mathematics.md to one self-contained HTML page: pandoc for the Markdown, KaTeX for every
// formula, rendered here rather than in the browser so a formula KaTeX can't parse fails the build.
//   cd docs/render && npm install && node render.mjs [out.html]
import { execFileSync } from "node:child_process";
import { writeFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import path from "node:path";
import katex from "katex";

const here = path.dirname(fileURLToPath(import.meta.url));
const src = path.join(here, "..", "mathematics.md");
const out = process.argv[2] || path.join(here, "..", "..", "out", "mathematics.html");
const KATEX = "0.16.11";

let html = execFileSync("pandoc", ["-f", "gfm", "-t", "html", "--katex", "--wrap=none", src], {
  encoding: "utf8",
});

const unescape = (s) =>
  s.replace(/&lt;/g, "<").replace(/&gt;/g, ">").replace(/&quot;/g, '"').replace(/&#39;/g, "'").replace(/&amp;/g, "&");

let formulas = 0;
html = html.replace(/<span class="math (inline|display)">([\s\S]*?)<\/span>/g, (_, kind, tex) => {
  formulas++;
  const body = katex.renderToString(unescape(tex), { displayMode: kind === "display", throwOnError: true });
  return kind === "display" ? `<div class="eq">${body}</div>` : body;
});

// The page has its own title band and section links: drop the document's h1, its contents list and rule.
html = html.replace(/<h1[^>]*>[\s\S]*?<\/h1>\s*/, "");
html = html.replace(/<h2 id="contents">[\s\S]*?<\/ol>\s*(<hr \/>)?\s*/, "");
html = html.replace(/<table>/g, '<div class="scroll"><table>').replace(/<\/table>/g, "</table></div>");

const sections = [...html.matchAll(/<h2 id="([^"]+)">(\d+)\. ([^<]+)<\/h2>/g)].map(([, id, n, name]) => ({
  id,
  n,
  name: name.replace(/:.*$/, ""),
}));
const nav = sections.map((s) => `<a href="#${s.id}">${s.n} ${s.name}</a>`).join("");

const page = `<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Matching Open-Meteo: the mathematics</title>
<meta name="claude:search" content="A technical journal of the mathematics used to reproduce Open-Meteo's point weather forecasts value for value from public model data. It covers a primer on weather models, floating-point numerics, map projections, grid-cell choice, interpolation, solar geometry and unit conversion, with every formula typeset. Reads like a methods paper or an engineering notebook.">
<link rel="stylesheet" href="https://cdnjs.cloudflare.com/ajax/libs/KaTeX/${KATEX}/katex.min.css">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Source+Sans+3:ital,wght@0,400;0,600;0,700;1,400&family=Source+Serif+4:opsz,wght@8..60,600&display=swap">
<style>
:root{color-scheme:light dark;--bg:light-dark(#ffffff,#0d1720);--ink:light-dark(#17222c,#e4ecf2);--soft:light-dark(#4d5d6b,#9fb1c0);--band:light-dark(#e3eef6,#132433);--line:light-dark(#d3dee7,#24384a);--acc:light-dark(#1f6fb2,#7cc4f4);--code:light-dark(#f2f6f9,#111f2b)}
:root[data-theme=light]{color-scheme:light}:root[data-theme=dark]{color-scheme:dark}
*{box-sizing:border-box;min-width:0}
body{margin:0;background:var(--bg);color:var(--ink);font:17px/1.6 "Source Sans 3",system-ui,sans-serif;overflow-x:clip}
pre,.scroll,.eq{overflow-x:auto}code{overflow-wrap:anywhere}html{scroll-padding-top:72px}
a{color:var(--acc)}
header{background:var(--band);padding:48px 16px 40px}
.wrap{max-width:1240px;margin:0 auto}
.text{max-width:760px;margin:0 auto;padding:0 16px}
h1,h2,h3{font-family:"Source Serif 4",Georgia,serif;font-weight:600;line-height:1.15}
h1{font-size:clamp(34px,5vw,52px);line-height:1.05;margin:0 0 14px}
header p{max-width:760px;margin:0 0 8px;color:var(--soft)}
.lead{font-size:19px;color:var(--ink)}
.figs{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,210px),1fr));gap:16px;margin:32px 0 0}
.fig{border-top:3px solid var(--acc);padding-top:10px}
.fig b{display:block;font-size:30px;line-height:1.1}
.fig span{font-size:14px;color:var(--soft)}
.flow{display:flex;flex-wrap:wrap;gap:6px;margin:28px 0 0;padding:0;list-style:none}
.flow li{background:var(--bg);border:1px solid var(--line);border-radius:6px;padding:6px 10px;font-size:14px}
.flow li::after{content:"→";margin-left:10px;color:var(--soft)}.flow li:last-child::after{content:""}
nav{position:sticky;top:0;z-index:2;background:var(--bg);border-bottom:1px solid var(--line)}
nav .scroll{display:flex;gap:4px;max-width:1240px;margin:0 auto;padding:8px 16px;white-space:nowrap}
nav a{flex:none;text-decoration:none;font-size:14px;padding:6px 10px;border-radius:6px;color:var(--ink)}
nav a:hover,nav a:focus-visible{background:var(--band)}
@media(max-width:900px){nav{position:static}}
main{padding:24px 0 80px}
h2{font-size:30px;margin:56px 0 12px;padding-top:12px;border-top:1px solid var(--line)}
h3{font-size:22px;margin:32px 0 8px}
table{border-collapse:collapse;margin:16px 0;font-size:15px;width:100%}
th,td{border-bottom:1px solid var(--line);padding:6px 10px;text-align:left;vertical-align:top}
th{font-weight:700}
code{font:0.9em ui-monospace,SFMono-Regular,Menlo,monospace;background:var(--code);padding:1px 4px;border-radius:4px}
pre{background:var(--code);padding:12px;border-radius:6px}pre code{padding:0;background:none}
.eq{margin:16px 0;padding:4px 0}
.katex{font-size:1.08em}
hr{border:0;border-top:1px solid var(--line);margin:32px 0}
@media(max-width:600px){body{font-size:16px}table{font-size:13px}h2{font-size:26px}}
</style>
</head>
<body>
<header><div class="wrap">
<h1>Matching Open-Meteo: the mathematics</h1>
<p class="lead">How public weather-model data is turned into the same numbers the Open-Meteo forecast API returns, to the last digit.</p>
<p>Every formula below was checked against the API. Every comparison found zero mismatches.</p>
<div class="figs">
<div class="fig"><b>231,336</b><span>ECMWF ensemble values, 51 members, all identical</span></div>
<div class="fig"><b>100,440</b><span>NOAA GEFS ensemble values, 31 members, all identical</span></div>
<div class="fig"><b>71,352</b><span>ECMWF, GFS and GEM values per live snapshot, all identical</span></div>
<div class="fig"><b>12,096</b><span>ECMWF values with radiation per sunny week, all identical</span></div>
</div>
<ol class="flow">
<li>Model data (GRIB2, .om)</li><li>Choose the grid cell</li><li>Hourly interpolation</li><li>Elevation correction</li><li>Derived variables</li><li>Units and digits</li><li>JSON reply</li>
</ol>
</div></header>
<nav aria-label="Sections"><div class="scroll">${nav}</div></nav>
<main><div class="text">
${html}
</div></main>
</body>
</html>
`;
writeFileSync(out, page);
console.log(`${out}: ${formulas} formulas, ${sections.length} sections, ${(page.length / 1024).toFixed(0)} KB`);
