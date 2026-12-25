// Formats Tables 1-3 (main_tables.docx) and Tables S1-S4 (supplementary_tables.docx) as Word files.
// Usage: npm install docx && node 14_word_tables.js <output folder>
// Reads table1_final.csv, table1_cooccurrence.csv, table2_prevalence_by_sex.csv and table2_pvalues.csv from the
// output folder. Tables 3 and S2-S4 come from tables/tables_content.json, which holds the summaries printed by
// the model scripts (aggregate estimates only; not in the repository until the paper is published).
const path = require("path");
const OUT = process.argv[2];
if (!OUT) { console.error("Usage: node 14_word_tables.js <output folder>"); process.exit(1); }
const fs = require("fs");
const { Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, WidthType, BorderStyle,
  AlignmentType, PageOrientation, ShadingType, PageBreak } = require("docx");

const J = JSON.parse(fs.readFileSync(path.join(__dirname, "tables", "tables_content.json"), "utf8"));
function readCsv(f) {
  const rows = []; const txt = fs.readFileSync(path.join(OUT, f), "utf8");
  for (const line of txt.split(/\r?\n/)) {
    if (!line.trim()) continue;
    const out = []; let cur = "", q = false;
    for (let i = 0; i < line.length; i++) {
      const c = line[i];
      if (c === '"') { if (q && line[i + 1] === '"') { cur += '"'; i++; } else q = !q; }
      else if (c === "," && !q) { out.push(cur); cur = ""; } else cur += c;
    }
    out.push(cur); rows.push(out);
  }
  return rows;
}
const FONT = "Times New Roman";
const nc = t => String(t).replace(/(\d),(?=\d{3}(?!\d))/g, "$1");   // BMC: no commas in numbers (1596, not 1,596)
const SZ = 18, NOTE = 16; // half-points: 9 pt table text, 8 pt notes
const none = { style: BorderStyle.NONE, size: 0, color: "FFFFFF" };
const rule = { style: BorderStyle.SINGLE, size: 6, color: "000000" };
const fix = s => String(s).replace(/>=/g, "≥").replace(/kg\/m2/g, "kg/m²").replace(/(\d)-(\d)/g, "$1–$2");

function cell(text, w, o = {}) {
  return new TableCell({
    width: { size: w, type: WidthType.DXA }, columnSpan: o.span || 1,
    borders: { top: o.top ? rule : none, bottom: o.bottom ? rule : none, left: none, right: none },
    shading: undefined,   // BMC: no colour or shading in tables
    margins: { top: 20, bottom: 20, left: o.tight ? 30 : 60, right: o.tight ? 30 : 60 },
    children: [new Paragraph({ alignment: o.align || AlignmentType.LEFT, indent: o.indent ? { left: 200 } : undefined,
      children: [new TextRun({ text: nc(text), font: FONT, size: SZ, bold: !!o.bold, italics: !!o.italic, color: undefined })] })],
  });
}
function table(widths, rows) {
  return new Table({ width: { size: widths.reduce((a, b) => a + b, 0), type: WidthType.DXA }, columnWidths: widths, rows });
}
const title = (t, rest) => new Paragraph({ spacing: { before: 0, after: 120 }, keepNext: true,
  children: [new TextRun({ text: t, font: FONT, size: 20, bold: true }), new TextRun({ text: nc(rest), font: FONT, size: 20 })] });
const panel = t => new Paragraph({ spacing: { before: 160, after: 60 }, keepNext: true,
  children: [new TextRun({ text: nc(t), font: FONT, size: SZ, bold: true, italics: true })] });
const note = t => new Paragraph({ spacing: { before: 60, after: 0 }, children: [new TextRun({ text: nc(t), font: FONT, size: NOTE })] });
const C = AlignmentType.CENTER;
// header row helper: top+bottom rule
const hdr = (cols, widths, opt = {}) => new TableRow({ tableHeader: true,
  children: cols.map((c, i) => cell(c, widths[i], { bold: true, top: opt.top !== false, bottom: opt.bottom !== false, align: i ? C : undefined })) });
const lastRule = (rows) => rows; // bottom rule added by marking last row

// ---------- Table 1 ----------
function table1() {
  const r = readCsv("table1_final.csv"); const head = r[0];
  const W = [3900, 1700, 1700, 1700];
  const rows = [hdr(head.map(fix), W)];
  const body = r.slice(1).filter(x => !x[0].startsWith("Notes") && !x[0].startsWith("No significance") && !/^(Hypertension:|Diabetes:|Household religion|Fasting plasma glucose mean|Glucose values)/.test(x[0]));
  const co = readCsv("table1_cooccurrence.csv").slice(1);   // observed co-occurrence (script 10)
  if (co.length !== 8) throw new Error("co-occurrence block must have 8 rows");
  body.push(["CO-OCCURRENCE", "", "", ""], ...co.map(x => ["   " + x[0], ...x.slice(1)]));
  body.forEach((x, k) => {
    const last = k === body.length - 1; const lab = x[0];
    const isSec = lab === lab.toUpperCase() && !x[1];
    const isCat = !lab.startsWith("   ") && !x[1];
    const L = fix(lab.trim()).replace("SOCIODEMOGRAPHIC", "Sociodemographic").replace("OUTCOMES", "Outcomes").replace("CONTINUOUS MEASURES, mean (SD)", "Continuous measures, mean (SD)").replace("CO-OCCURRENCE", "Co-occurrence of overweight/obesity, hypertension and diabetes");
    rows.push(new TableRow({ children: [cell(L, W[0], { bold: isSec || isCat, italic: isSec, shade: isSec, indent: lab.startsWith("   "), bottom: last }),
      ...x.slice(1).map((v, i) => cell(v.trim(), W[i + 1], { align: C, shade: isSec, bottom: last }))] }));
  });
  return [title("Table 1. ", "Characteristics of adults aged 18 years and older with biomarker data, by sex, BDHS 2022"), table(W, rows),
    note("Values are n (%), unless stated; n is unweighted, and percentages, means and SDs are survey-weighted. Hypertension: SBP ≥140 or DBP ≥90 mmHg, or antihypertensive medication. Diabetes: fasting plasma glucose ≥7.0 mmol/L, or diabetes medication; impaired fasting glucose 6.1–6.9 mmol/L. Mean glucose excludes 7 women with no reading, all on diabetes medication. Overweight/obesity: BMI ≥23 kg/m²; co-occurrence groups are mutually exclusive. BMI, body mass index; BP, blood pressure; JNC7, Seventh Joint National Committee; SBP/DBP, systolic/diastolic BP; SD, standard deviation.")];
}
// ---------- Table 2 ----------
function table2(full) {
  const r = readCsv("table2_prevalence_by_sex.csv");
  const H = r[0];
  const ci = (sx, k) => H.indexOf(`${sx} ${k}`);
  const keys = ["Mean BMI (95% CI)", "Hypertension % (95% CI)", "Diabetes % (95% CI)"];
  const idx = ["Men", "Women"].flatMap(sx => keys.map(k => ci(sx, k)));
  if (idx.some(v => v < 0)) throw new Error("Table 2 column not found");
  const W = full ? [1900, 1290, 1290, 1290, 1290, 1290, 1288] : [2960, 1110, 1110, 1110, 1110, 1110, 1108];
  const top = new TableRow({ tableHeader: true, children: [cell("", W[0], { top: true }), cell("Men", W.slice(1, 4).reduce((a, b) => a + b), { span: 3, bold: true, top: true, align: C }),
    cell("Women", W.slice(4).reduce((a, b) => a + b), { span: 3, bold: true, top: true, align: C })] });
  const sub = full ? ["Characteristic", "Mean BMI", "Hypertension", "Diabetes", "Mean BMI", "Hypertension", "Diabetes"]
    : ["Characteristic", "BMI, kg/m²", "HTN, %", "DM, %", "BMI, kg/m²", "HTN, %", "DM, %"];
  const rows = [top, hdr(sub, W, { top: false })];
  const pp = readCsv("table2_pvalues.csv"); const ph = pp[0];
  const pcols = ["Men Mean BMI p", "Men Hypertension p", "Men Diabetes p", "Women Mean BMI p", "Women Hypertension p", "Women Diabetes p"].map(c => ph.indexOf(c));
  const P = {}; pp.slice(1).filter(x => x[ph.indexOf("block")] === "across levels, within sex").forEach(x => { P[x[0]] = pcols.map(c => x[c]); });
  const tot = pp.find(x => x[0] === "Total"); const tp = ["Men vs women, Mean BMI p", "Men vs women, Hypertension p", "Men vs women, Diabetes p"].map(c => tot[ph.indexOf(c)]);
  const fp = v => v.startsWith("<") ? "p < 0.001" : "p = " + v;
  const fq = v => v.startsWith("<") ? "<0.001" : v;   // compact: p-value without "p ="
  const pt = v => (v || "").replace(/\s*\(.*\)\s*$/, "");   // compact: point estimate only
  const iB = r.findIndex(x => x[0].startsWith("BMI category"));   // BMI is an outcome: BMI-category rows dropped
  const body = r.slice(1, iB).filter(x => !/^(Notes|Estimates based|Overweight\/obesity:|These are)/.test(x[0]));
  body.forEach((x, k) => {
    const last = k === body.length - 1; const lab = x[0]; const isCat = !lab.startsWith("   ") && !x[1];
    const pr = isCat && lab !== "Total" ? P[lab] : null;
    if (isCat && lab !== "Total" && !pr) throw new Error("no p-values for " + lab);
    rows.push(new TableRow({ cantSplit: true, children: [cell(fix(lab.trim()), W[0], { bold: isCat || lab === "Total", indent: lab.startsWith("   "), bottom: last }),
      ...idx.map((c, i) => cell(pr ? (full ? fp(pr[i]) : fq(pr[i])) : full ? (x[c] || "").replace(/(\d)-(\d)/g, "$1–$2") : pt(x[c]), W[i + 1], { align: C, bottom: last, bold: lab === "Total", italic: !!pr, tight: full, grey: !full && !!pr, shade: !full && lab === "Total" }))] }));
  });
  if (!full) return [title("Table 2. ", "Mean BMI and prevalence of hypertension and diabetes by characteristics and sex, BDHS 2022"), table(W, rows),
    note(`Survey-weighted, unadjusted estimates; 95% CIs are in Table S1 and group sizes in Table 1. Values in italics in heading rows are p-values for differences across categories within each sex (Rao–Scott F test for prevalence; design-based Wald F test for mean BMI). Men vs women overall: mean BMI ${fp(tp[0])}, hypertension ${fp(tp[1])}, diabetes ${fp(tp[2])}. Hypertension and diabetes include medication use. BMI, body mass index; CI, confidence interval; DM, diabetes; HTN, hypertension.`)];
  return [title("Table S1. ", "Mean BMI and prevalence of hypertension and diabetes with 95% CIs, by characteristics and sex"), table(W, rows),
    note(`Survey-weighted, unadjusted mean BMI (kg/m²) or prevalence (%) with 95% CI; group sizes are in Table 1. Hypertension and diabetes include medication use. p-values (heading rows) test differences across categories within each sex: Rao–Scott F test for prevalence, design-based Wald F test for mean BMI. Men vs women overall: mean BMI ${fp(tp[0])}, hypertension ${fp(tp[1])}, diabetes ${fp(tp[2])}. BMI, body mass index; CI, confidence interval.`)];
}
// ---------- Table 3 ----------
function table3() {
  const out = [title("Table 3. ", "Adjusted sex differences and residual correlations of BMI, blood pressure and glycaemic status")];
  const WA = [2400, 1950, 1060, 1800, 2150];
  out.push(panel("A. Adjusted sex difference (women minus men)"));
  const topA = new TableRow({ tableHeader: true, children: [cell("", WA[0], { top: true }), cell("Latent scale", WA[1] + WA[2], { span: 2, bold: true, top: true, align: C }),
    cell("Standardised prevalence", WA[3] + WA[4], { span: 2, bold: true, top: true, align: C })] });
  const ra = [topA, hdr(["Latent outcome | prevalence outcome", "Women − men (95% CrI)", "Pr(women > men)", "Men / women, %", "Women − men, % points (95% CrI)"], WA, { top: false })];
  J.T3A.forEach((x, k) => ra.push(new TableRow({ children: x.map((v, i) => cell(v, WA[i], { align: i ? C : undefined, italic: v === "pending", bottom: k === J.T3A.length - 1 })) })));
  out.push(table(WA, ra));
  const WB = [2300, 1900, 1900, 1900, 1360];
  out.push(panel("B. Individual-level residual correlations, by sex (men minus women)"));
  const rb = [hdr(["Pair", "Men", "Women", "Men − women (95% CrI)", "Pr(men > women)"], WB)];
  J.T3B.forEach((x, k) => rb.push(new TableRow({ children: x.map((v, i) => cell(v, WB[i], { align: i ? C : undefined, bottom: k === J.T3B.length - 1 })) })));
  out.push(table(WB, rb));
  const WC = [2300, 1900];
  out.push(panel("C. PSU-level correlations (both sexes)"));
  const rc = [hdr(["Pair", "Correlation (95% CrI)"], WC)];
  J.T3C.forEach((x, k) => rc.push(new TableRow({ children: x.map((v, i) => cell(v, WC[i], { align: i ? C : undefined, bottom: k === J.T3C.length - 1 })) })));
  out.push(table(WC, rc));
  out.push(panel("D. Share of latent variance between PSUs"));
  const rd = [hdr(["Outcome", "VPC (95% CrI)"], WC)];
  J.T3D.forEach((x, k) => rd.push(new TableRow({ children: x.map((v, i) => cell(v, WC[i], { align: i ? C : undefined, bottom: k === J.T3D.length - 1 })) })));
  out.push(table(WC, rd));
  out.push(note("Posterior medians (95% CrI) from the unweighted main model with PSU random effects (n = 13,126; 674 PSUs), adjusted for the covariates in Methods. A: latent differences are at the average age profile (SD of log BMI; probit for BP and glycaemic status); women’s BMI was 5.8% (4.8, 6.7) higher. Standardised prevalence averages predictions over all adults set to each sex, so with sex × age terms its sign can differ from the latent difference; both glycaemic intervals include zero. B: latent-scale correlations; BP–glycaemic | BMI is conditional on BMI. BMI, body mass index; BP, blood pressure; CrI, credible interval; PSU, primary sampling unit; Pr, posterior probability; VPC, variance partition coefficient."));
  return out;
}
// ---------- Table S4 (sensitivity; JSON key S1) ----------
function tableS4() {
  const W = [1900, 1900, 1900, 2000, 1938];
  const rows = [hdr(["Model and pair", "Men", "Women", "Men − women", "PSU level"], W)];
  J.S1.forEach((m, mi) => {
    rows.push(new TableRow({ cantSplit: true, children: [cell(m.header, W.reduce((a, b) => a + b), { span: 5, bold: true, shade: true })] }));
    rows.push(new TableRow({ cantSplit: true, children: [cell(m.sexdiff, W.reduce((a, b) => a + b), { span: 5, indent: true, italic: m.sexdiff.endsWith("pending") })] }));
    m.rows.forEach((x, k) => rows.push(new TableRow({ cantSplit: true,
      children: x.map((v, i) => cell(v, W[i], { align: i ? C : undefined, indent: i === 0, italic: v === "pending", bottom: mi === J.S1.length - 1 && k === m.rows.length - 1 })) })));
  });
  return [title("Table S4. ", "Sensitivity analyses: adjusted sex differences, sex-specific residual correlations and PSU-level correlations"), table(W, rows),
    note("Posterior medians (95% CrI). Women − men: adjusted sex difference on the latent scale (SD of log BMI; probit for BP and glycaemic status). Correlation contrasts are men − women. ΔELPD, PSIS-LOO expected log predictive density, model minus main (SE); positive favours the model. n.e., not estimated because BMI is a covariate. †Intervals not design-adjusted; compare point estimates only. §Conditional on individual BMI, so not comparable with the main model. CrI, credible interval; ESS, effective sample size; PSU, primary sampling unit; R̂, potential scale reduction factor.")];
}
// ---------- Table S2 ----------
function tableS2() {
  const out = [title("Table S2. ", "Convergence and posterior predictive checks, main joint model")];
  const WA = [4500, 2500];
  out.push(panel("A. Convergence and model comparison"));
  const ra = [hdr(["Check", "Result"], WA)];
  J.S2A.forEach((x, k) => ra.push(new TableRow({ children: x.map((v, i) => cell(v, WA[i], { align: i ? C : undefined, bottom: k === J.S2A.length - 1 })) })));
  out.push(table(WA, ra));
  out.push(panel("B. Observed and predicted values, by sex"));
  const W = [2500, 900, 1750, 780, 900, 1750, 780];
  const top = new TableRow({ tableHeader: true, children: [cell("", W[0], { top: true }), cell("Men", W[1] + W[2] + W[3], { span: 3, bold: true, top: true, align: C }),
    cell("Women", W[4] + W[5] + W[6], { span: 3, bold: true, top: true, align: C })] });
  const rb = [top, hdr(["Statistic", "Observed", "Predicted (95% PI)", "ppp", "Observed", "Predicted (95% PI)", "ppp"], W, { top: false })];
  const f = v => v === "0.000" ? "<0.001" : v;
  const mis = v => { const p = parseFloat(v); return p < 0.025 || p > 0.975; };
  J.S2B.forEach((x, k) => rb.push(new TableRow({ children: x.map((v, i) => cell(f(v) + ((i === 3 || i === 6) && mis(v) ? "*" : ""), W[i], { align: i ? C : undefined, bottom: k === J.S2B.length - 1 })) })));
  out.push(table(W, rb));
  out.push(note("Unweighted main model and observed values; correlations use the outcome categories. *Misfit (ppp <0.025 or >0.975): co-occurrence with diabetes is under-predicted; for hypertension with diabetes the excess is concentrated in adults on BP or diabetes medication. BP, blood pressure; E-BFMI, energy Bayesian fraction of missing information; ELPD, expected log predictive density; ESS, effective sample size; PI, posterior predictive interval; ppp, posterior predictive p-value; PSIS-LOO, Pareto-smoothed importance-sampling leave-one-out; R̂, potential scale reduction factor."));
  return out;
}
// ---------- Table S3 ----------
function tableS3() {
  const W = [3340, 2100, 2100, 2100];
  const rows = [hdr(["Covariate", "BMI (SD of log BMI)", "BP status (probit)", "Glycaemic status (probit)"], W)];
  const n = J.S3.length;
  J.S3.forEach((x, k) => {
    const last = k === n - 1;
    if (x.group) rows.push(new TableRow({ cantSplit: true, children: [cell(x.group, W.reduce((a, b) => a + b), { span: 4, bold: true })] }));
    else rows.push(new TableRow({ cantSplit: true, children: x.row.map((v, i) => cell(v, W[i], { align: i ? C : undefined, indent: i === 0, bottom: last })) }));
  });
  return [title("Table S3. ", "Adjusted covariate associations with BMI, blood pressure and glycaemic status, main joint model"), table(W, rows),
    note("Posterior medians (95% CrI), unweighted main model, BDHS 2022 (n = 13,126). Covariates are adjustment terms, not effects of interest. The sex coefficient is the difference at the average age profile. Not shown: age splines, sex × age splines and fieldwork-fortnight terms. –, not in that equation. BMI, body mass index; BP, blood pressure; CrI, credible interval; SD, standard deviation.")];
}
const portrait = { page: { size: { width: 11906, height: 16838 }, margin: { top: 1134, bottom: 1134, left: 1134, right: 1134 } } };
const landscape = { page: { size: { width: 11906, height: 16838, orientation: PageOrientation.LANDSCAPE }, margin: { top: 1000, bottom: 1000, left: 1000, right: 1000 } } };
const styles = { default: { document: { run: { font: FONT, size: 20 } } } };
const pb = () => new Paragraph({ children: [new PageBreak()] });
const main = new Document({ styles, sections: [
  { properties: portrait, children: table1() },
  { properties: portrait, children: table2(false) },
  { properties: portrait, children: table3() }] });
const supp = new Document({ styles, sections: [
  { properties: portrait, children: [...table2(true), pb(), ...tableS2(), pb(), ...tableS3(), pb(), ...tableS4()] }] });
Packer.toBuffer(main).then(b => fs.writeFileSync(path.join(OUT, "main_tables.docx"), b));
Packer.toBuffer(supp).then(b => fs.writeFileSync(path.join(OUT, "supplementary_tables.docx"), b));
