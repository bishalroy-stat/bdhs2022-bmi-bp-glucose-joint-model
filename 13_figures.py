"""Figures 1-3 and S1-S3 (600 dpi PNG) from the summary files written by the R scripts.
Usage: python 13_figures.py <output folder>      (needs numpy, pandas, matplotlib)
Figures are written to <output folder>/figures. No individual-level data are read."""
import io, re, sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch

if len(sys.argv) != 2: sys.exit("Usage: python 13_figures.py <output folder>")
OUT = Path(sys.argv[1]); FIG = OUT / "figures"; FIG.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.8, "savefig.bbox": "tight"})
CM, CW, GREY, INK = "#2b6a99", "#b5446e", "#c9c9c9", "#333333"   # men, women
num = lambda s: [float(x) for x in re.findall(r"-?\d+\.\d+", str(s))]
pairs = [("BMI - BP", "BMI–BP"), ("BMI - glycaemic", "BMI–glycaemic"), ("BP - glycaemic", "BP–glycaemic"),
         ("BP - glycaemic | BMI (partial)", "BP–glycaemic | BMI")]

def panel_letter(ax, s, dx, dy):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="left", va="bottom")

# ---- Figure 1: outcomes by age group and sex ---------------------------------------------------
t2 = pd.read_csv(OUT / "table2_prevalence_by_sex.csv", dtype=str)
i0 = t2.index[t2.Characteristic.str.startswith("Age group")][0]
ag = t2.iloc[i0 + 1:i0 + 7].copy()
def parse(s):
    m = re.match(r"\s*([\d.]+) \(([\d.]+)-([\d.]+)\)", s); return [float(x) for x in m.groups()]
cols = {"bmi": "Mean BMI (95% CI)", "htn": "Hypertension % (95% CI)", "dm": "Diabetes % (95% CI)"}
Dg = {(sx, k): np.array([parse(v) for v in ag[f"{sx} {c}"]]) for sx in ["Men", "Women"] for k, c in cols.items()}
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw={"wspace": 0.36})
x = np.arange(6); off = 0.07; labs = ["18–29", "30s", "40s", "50s", "60s", "70+"]
spec = [("bmi", "Mean BMI", "BMI (kg/m²)", (19, 26), None), ("htn", "Hypertension", "Prevalence (%)", (0, 62), range(0, 61, 10)), ("dm", "Diabetes", "Prevalence (%)", (0, 35), None)]
for j, (ax, (k, ttl, yl, lim, tk)) in enumerate(zip(axs, spec)):
    for sx, col, mk, ls, dx in [("Men", CM, "o", "-", -off), ("Women", CW, "s", "--", off)]:
        v = Dg[(sx, k)]
        ax.errorbar(x + dx, v[:, 0], yerr=[v[:, 0] - v[:, 1], v[:, 2] - v[:, 0]], color=col, marker=mk, ms=4, ls=ls, lw=1.4, elinewidth=0.9, capsize=0, label=sx)
    ax.set_xticks(x); ax.set_xticklabels(labs); ax.set_title(ttl, loc="left"); ax.set_ylabel(yl); ax.set_ylim(*lim); ax.margins(x=0.06)
    if tk is not None: ax.set_yticks(list(tk))
    panel_letter(ax, "abc"[j], dx=-0.3, dy=1.06)
axs[1].set_xlabel("Age group (years)"); axs[1].legend(loc="upper left", handlelength=2.2)
fig.savefig(FIG / "Figure1.png", dpi=600)
plt.close(fig)

# ---- Figure 2: residual correlations, sex differences, and BMI curves --------------------------
cu = pd.read_csv(OUT / "fig1_bmi_curves.csv"); cc = cu[(cu.bmi >= 16) & (cu.bmi <= 32)]
pos = {"BMI": (0.5, 0.84), "BP": (0.13, 0.18), "Glyc": (0.87, 0.18)}
names = {"BMI": "BMI", "BP": "Blood\npressure", "Glyc": "Glycaemic\nstatus"}
edges = [("BMI", "BP", "[1,2]"), ("BMI", "Glyc", "[1,3]"), ("BP", "Glyc", "[2,3]")]
handles = [Line2D([], [], color=CM, lw=1.8, ls="-", label="Men"), Line2D([], [], color=CW, lw=1.8, ls="--", label="Women")]
cr = pd.read_csv(OUT / "joint_correlations_main_full.csv").set_index("pair")
D = [(lab, num(cr.loc[p, "diff_men_minus_women"])) for p, lab in pairs]
M = {"[1,2]": (num(cr.loc["BMI - BP", "men"])[0], num(cr.loc["BMI - BP", "women"])[0]),
     "[1,3]": (num(cr.loc["BMI - glycaemic", "men"])[0], num(cr.loc["BMI - glycaemic", "women"])[0]),
     "[2,3]": (num(cr.loc["BP - glycaemic", "men"])[0], num(cr.loc["BP - glycaemic", "women"])[0])}
fig = plt.figure(figsize=(7.2, 6.1))
gs = GridSpec(2, 3, figure=fig, height_ratios=[1, 1], width_ratios=[1, 1, 1.15], hspace=0.40, wspace=0.10,
              left=0.07, right=0.98, top=0.93, bottom=0.08)
for col_i, (si, col, ttl) in enumerate([(0, CM, "Men"), (1, CW, "Women")]):
    ax = fig.add_subplot(gs[0, col_i])
    for a_, b_, k in edges:
        m = M[k][si]; (x0, y0), (x1, y1) = pos[a_], pos[b_]; focal = k == "[1,3]"
        ax.plot([x0, x1], [y0, y1], color=col if focal else GREY, lw=1.2 + 40 * m, solid_capstyle="butt", zorder=1)
        xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
        kw = dict(fontsize=8.5 if focal else 7.5, color=col if focal else "#5a5a5a", fontweight="bold" if focal else "normal")
        if k == "[1,2]": ax.text(xm - 0.08, ym + 0.03, f"{m:.3f}", ha="right", va="center", **kw)
        elif k == "[1,3]": ax.text(xm + 0.08, ym + 0.03, f"{m:.3f}", ha="left", va="center", **kw)
        else: ax.text(xm, ym - 0.08, f"{m:.3f}", ha="center", va="top", **kw)
    for k, (x, y) in pos.items():
        ax.scatter([x], [y], s=1700, color="white", edgecolor="#555555", lw=0.9, zorder=2, clip_on=False)
        ax.text(x, y, names[k], ha="center", va="center", fontsize=7, zorder=3)
    ax.set_xlim(-0.12, 1.12); ax.set_ylim(-0.02, 1.05); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(ttl, loc="center", color=col, fontweight="bold")
    if col_i == 0: axa = ax
gsd = gs[0, 2].subgridspec(1, 2, width_ratios=[0.62, 1], wspace=0.0)
axd = fig.add_subplot(gsd[0, 1])
yy = np.arange(len(D))[::-1]
axd.axvline(0, color="#8a8a8a", lw=0.8, ls="--", zorder=0)
for y, (lab, (m, lo, hi)) in zip(yy, D):
    focal = lab == "BMI–glycaemic"; c = "#7a2a52" if focal else INK
    axd.plot([lo, hi], [y, y], color=c, lw=2.0 if focal else 1.1, solid_capstyle="round")
    axd.plot(m, y, "o", color=c, ms=6 if focal else 4.5, mfc=c if focal else "white", mew=1.1)
axd.set_yticks(yy); axd.set_yticklabels([d[0] for d in D])
axd.get_yticklabels()[1].set_fontweight("bold")
axd.set_xlim(-0.16, 0.11); axd.set_xticks([-0.1, 0, 0.1]); axd.set_ylim(-1.1, len(D) - 0.5)
axd.text(-0.155, -0.85, "women\nstronger", fontsize=7, color=CW, ha="left", va="center")
axd.text(0.105, -0.85, "men\nstronger", fontsize=7, color=CM, ha="right", va="center")
axd.set_xlabel("Men − women (95% CrI)")
axd.set_title("Sex difference", loc="left")
gsb = gs[1, :].subgridspec(1, 2, wspace=0.22)
axb = []
for i, (o, ttl, top) in enumerate([("htn", "Hypertension", 50), ("dm", "Diabetes", 30)]):
    ax = fig.add_subplot(gsb[0, i]); axb.append(ax)
    for sx, col, ls in [("men", CM, "-"), ("women", CW, "--")]:
        s = cc[(cc.outcome == o) & (cc.sex == sx)]
        ax.fill_between(s.bmi, 100 * s.lo, 100 * s.hi, color=col, alpha=0.16, lw=0)
        ax.plot(s.bmi, 100 * s.med, color=col, ls=ls, lw=1.8)
    ax.axvline(23, color="#9a9a9a", lw=0.7, ls=":")
    ax.set_xlim(16, 32); ax.set_ylim(0, top); ax.set_xticks([16, 20, 24, 28, 32])
    ax.set_title(ttl, loc="left"); ax.set_xlabel("BMI (kg/m²)")
axb[0].set_ylabel("Standardised probability (%)")
axb[1].text(23.3, 29.2, "BMI 23", fontsize=7, color="#7a7a7a", va="top")
axb[0].legend(handles=handles, loc="upper left", frameon=False, handlelength=2.2)
ytop = axa.get_position().y1 + 0.03
fig.text(0.01, ytop, "a", fontsize=10, fontweight="bold", va="bottom")
fig.text(gs[0, 2].get_position(fig).x0 - 0.005, ytop, "b", fontsize=10, fontweight="bold", va="bottom")
fig.text(0.01, axb[0].get_position().y1 + 0.03, "c", fontsize=10, fontweight="bold", va="bottom")
fig.savefig(FIG / "Figure2.png", dpi=600)
plt.close(fig)

# ---- Figure 3: sensitivity analyses ------------------------------------------------------------
F = {"main": "joint_correlations_main_full.csv", "prior_wide": "joint_correlations_prior_wide_full.csv",
     "nodate": "joint_correlations_nodate_full.csv", "untreated": "joint_correlations_untreated_full.csv",
     "late": "joint_correlations_late_full.csv", "bmicov": "joint_correlations_bmicov_full.csv",
     "weighted": "joint_correlations_weighted_full.csv", "glu_mgdl": "joint_correlations_glu_mgdl_full.csv"}
C = {}
for m, f in F.items():
    d = pd.read_csv(OUT / f).set_index("pair")
    d.index = [("BP - glycaemic | BMI (partial)" if "covariate" in i else i) for i in d.index]; C[m] = d
models = list(F)
labels = ["Main model", "Wider priors", "No fieldwork-date terms", "Untreated adults only", "Fieldwork from 31 Oct only",
          "BMI as covariate", "Survey-weighted†", "Glucose from mg/dL reading"]
est = {(m, p): ((np.nan,) * 3 if (m == "bmicov" and not p.endswith("(partial)")) else tuple(num(C[m].loc[p, "diff_men_minus_women"])))
       for m in models for p, _ in pairs}
fig, axes = plt.subplots(1, 4, figsize=(7.2, 3.6), sharey=True, gridspec_kw={"wspace": 0.10})
ypos = np.arange(len(models))[::-1]
for ax, (p, title) in zip(axes, pairs):
    focal = p == "BMI - glycaemic"
    if focal: ax.axvspan(-0.16, 0.16, color="#f6eef2", zorder=-2, lw=0)
    ax.axvline(0, color="#7a7a7a", lw=0.8, ls="--", zorder=0)
    ax.axhline(len(models) - 1.5, color="#dddddd", lw=0.6, zorder=-1)
    for k, m in enumerate(models):
        d, lo, hi = est[(m, p)]
        if np.isnan(d):
            ax.text(0.08, ypos[k], "n.e.", ha="center", va="center", fontsize=7, color="#6B6B6B"); continue
        main = m == "main"; col = ("#7a2a52" if focal else "#1f1f1f") if main else ("#9c5a7a" if focal else "#555555")
        ax.plot([lo, hi], [ypos[k], ypos[k]], color=col, lw=1.8 if main else 1.0, solid_capstyle="round")
        ax.plot(d, ypos[k], "o", color=col, ms=5.5 if main else 4, mfc=col if main else "white", mew=1.0)
    ax.set_title(title, loc="left", fontweight="bold" if focal else "normal")
    ax.set_xlim(-0.16, 0.16); ax.set_xticks([-0.1, 0, 0.1]); ax.set_ylim(-1.3, len(models) - 0.4)
    ax.text(-0.15, -0.95, "← women", fontsize=7, color=CW, ha="left", va="center")
    ax.text(0.15, -0.95, "men →", fontsize=7, color=CM, ha="right", va="center")
    if ax is not axes[0]: ax.tick_params(axis="y", length=0)
axes[0].set_yticks(ypos); axes[0].set_yticklabels(labels); axes[0].get_yticklabels()[0].set_fontweight("bold")
fig.supxlabel("Men − women difference in residual correlation (median, 95% CrI)", fontsize=9, y=-0.01)
fig.savefig(FIG / "Figure3.png", dpi=600)
plt.close(fig)

# ---- Figure S1: sample flow --------------------------------------------------------------------
Fl = pd.read_csv(OUT / "step3_sample_flow.csv")
Fl["step"] = Fl.step.str.extract(r"^(\d)").astype(int); Fl = Fl.set_index("step")
E = -Fl.diff()
GREY_LINE = "#555555"
def rbox(x, y, w, h, fc="white", ec="#9a9a9a", lw=0.8):
    ax.add_patch(FancyBboxPatch((x, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.12", fc=fc, ec=ec, lw=lw))
XC, WB, HB = 0.15, 4.3, 0.95; cx = XC + WB / 2; XE, WE = 4.95, 4.9
ys = {1: 9.6, 2: 8.15, 3: 6.7}
reasons = [(4, "Pregnant"), (5, "No valid BP"), (6, "No valid glucose"), (7, "Fasted < 8 h"), (8, "No valid BMI"), (9, "Missing covariates")]
rh_, yt_top = 0.33, 5.95
ht = rh_ * (len(reasons) + 2) + 0.3; ytc = yt_top - ht / 2
colsx = [XE + 2.85, XE + 3.85, XE + WE - 0.18]
tot = Fl.loc[3] - Fl.loc[9]
ya = ytc - ht / 2 + 0.31
gap = 0.3; wb2 = (WB - gap) / 2; yb = ya - 1.15
fig, ax = plt.subplots(figsize=(6.8, 5.6)); ax.set_xlim(0, 10); ax.axis("off")
for s, lab in [(1, "Household members aged 18+"), (2, "Slept in the household the night before"), (3, "In households selected for biomarkers")]:
    y = ys[s]; rbox(XC, y, WB, HB)
    ax.text(cx, y + 0.2, lab, ha="center", va="center", fontsize=7.5)
    ax.text(cx, y - 0.2, f"n = {Fl.loc[s, 'total']:,}", ha="center", va="center", fontsize=8.5, fontweight="bold")
for s in [2, 3]:
    ax.annotate("", xy=(cx, ys[s] + HB / 2), xytext=(cx, ys[s - 1] - HB / 2), arrowprops=dict(arrowstyle="-|>", color=GREY_LINE, lw=0.9))
for s, lab in [(2, "Did not stay overnight (not de facto)"), (3, "Not in biomarker subsample")]:
    y = (ys[s - 1] + ys[s]) / 2
    ax.plot([cx, XE], [y, y], color="#9a9a9a", lw=0.8)
    rbox(XE, y, WE, 0.55, fc="#f6f6f6")
    ax.text(XE + 0.18, y, lab, ha="left", va="center", fontsize=7.5)
    ax.text(XE + WE - 0.18, y, f"{int(E.loc[s, 'total']):,}", ha="right", va="center", fontsize=7.5, fontweight="bold")
rbox(XE, ytc, WE, ht, fc="#f6f6f6")
ax.plot([cx, XE], [ytc, ytc], color="#9a9a9a", lw=0.8)
y = yt_top - 0.32
ax.text(XE + 0.18, y, "Excluded", fontsize=7.5, fontweight="bold", va="center")
for xc, h, c in zip(colsx, ["Men", "Women", "Total"], [CM, CW, "#333333"]):
    ax.text(xc, y, h, ha="right", va="center", fontsize=7, fontweight="bold", color=c)
ax.plot([XE + 0.18, XE + WE - 0.18], [y - rh_ / 2, y - rh_ / 2], color="#bbbbbb", lw=0.6)
for s, lab in reasons:
    y -= rh_; ax.text(XE + 0.18, y, lab, fontsize=7, va="center")
    for xc, k in zip(colsx, ["men", "women", "total"]): ax.text(xc, y, f"{int(E.loc[s, k]):,}", ha="right", va="center", fontsize=7)
y -= rh_
ax.plot([XE + 0.18, XE + WE - 0.18], [y + rh_ / 2, y + rh_ / 2], color="#bbbbbb", lw=0.6)
ax.text(XE + 0.18, y, "All exclusions", fontsize=7, va="center", fontweight="bold")
for xc, k in zip(colsx, ["men", "women", "total"]): ax.text(xc, y, f"{int(tot[k]):,}", ha="right", va="center", fontsize=7, fontweight="bold")
ax.annotate("", xy=(cx, ya + 0.31), xytext=(cx, ys[3] - HB / 2), arrowprops=dict(arrowstyle="-|>", color=GREY_LINE, lw=0.9))
rbox(XC, ya, WB, 0.62, fc="#eeeeee", ec="#777777")
ax.text(cx, ya, f"Analytic sample, n = {Fl.loc[9, 'total']:,}", ha="center", va="center", fontsize=8.5, fontweight="bold")
for i, (lab, k, col) in enumerate([("Men", "men", CM), ("Women", "women", CW)]):
    x0 = XC + i * (wb2 + gap); xm = x0 + wb2 / 2
    ax.annotate("", xy=(xm, yb + 0.42), xytext=(xm, ya - 0.31), arrowprops=dict(arrowstyle="-|>", color=col, lw=0.9))
    rbox(x0, yb, wb2, 0.84, fc=col, ec=col)
    ax.text(xm, yb + 0.17, lab, ha="center", va="center", fontsize=8, color="white")
    ax.text(xm, yb - 0.16, f"n = {Fl.loc[9, k]:,}", ha="center", va="center", fontsize=8.5, color="white", fontweight="bold")
ax.set_ylim(yb - 0.5, 10.15)
fig.savefig(FIG / "FigureS1.png", dpi=600)
plt.close(fig)

# ---- Figure S2: glycaemic status and BMI by fieldwork fortnight --------------------------------
t5 = (OUT / "step5a_output.txt").read_text(encoding="utf-8")
b5 = t5[t5.index("==== 4. Glucose by fieldwork fortnight"):t5.index("==== 5")]
d = pd.read_csv(io.StringIO("\n".join(b5.splitlines()[1:])), sep=r"\s+")
bm = pd.read_csv(OUT / "figS2_bmi_by_fortnight.csv")
d = d.merge(bm[["fortnight", "n", "bmi_lo", "bmi_hi"]], on=["fortnight", "n"], how="left", validate="1:1")
assert d.bmi_lo.notna().all()
d["mid"] = pd.to_datetime(d.fortnight) + pd.Timedelta(days=7)
z = 1.96
for c in ["dm", "ifg"]:
    p = d[c + "_pct"] / 100; n = d.n
    cen = (p + z**2 / (2 * n)) / (1 + z**2 / n); hw = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
    d[c + "_lo"], d[c + "_hi"] = 100 * (cen - hw), 100 * (cen + hw)
seg = (d.mid.diff().dt.days.fillna(14) > 21).cumsum()
CD, CI_, CB = "#b2182b", "#2166ac", "#4d4d4d"
fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.5, 4.8), sharex=True, gridspec_kw={"height_ratios": [2.2, 1], "hspace": 0.22})
def draw(ax, col, y, lo, hi, mk, ls, ms):
    for g in seg.unique():
        s = d[seg == g]
        if len(s) == 1:
            ax.errorbar(s.mid, s[y], yerr=[s[y] - s[lo], s[hi] - s[y]], color=col, marker=mk, ms=ms, lw=0, elinewidth=1.0)
            continue
        ax.fill_between(s.mid, s[lo], s[hi], color=col, alpha=0.15, lw=0)
        ax.plot(s.mid, s[y], color=col, ls=ls, marker=mk, ms=ms, lw=1.3)
for c, col, lab, mk, ls in [("ifg", CI_, "Impaired fasting glucose", "s", "--"), ("dm", CD, "Diabetes", "o", "-")]:
    draw(a1, col, c + "_pct", c + "_lo", c + "_hi", mk, ls, 4)
    a1.text(d.mid.iloc[-1] + pd.Timedelta(days=4), d[c + "_pct"].iloc[-1], lab, color=col, fontsize=8, va="center")
a1.set_ylabel("Prevalence (%)"); a1.set_ylim(0, 60)
draw(a2, CB, "bmi_mean", "bmi_lo", "bmi_hi", "o", "-", 3.5)
a2.set_ylabel("Mean BMI\n(kg/m²)"); a2.set_ylim(21, 25); a2.set_yticks([21, 23, 25])
cut = pd.Timestamp("2022-10-31")
for a in (a1, a2): a.axvline(cut, color="#888888", lw=0.8, ls=":")
a1.text(cut + pd.Timedelta(days=2), 58, "Late-fieldwork\nsample (from 31 Oct)", fontsize=7, color="#666666", va="top")
a2.set_xticks([pd.Timestamp(f"2022-{m:02d}-01") for m in range(7, 13)]); a2.xaxis.set_major_formatter(plt.NullFormatter())
a2.set_xticks([pd.Timestamp(f"2022-{m:02d}-15") for m in range(7, 12)], minor=True)
a2.xaxis.set_minor_formatter(mdates.DateFormatter("%b")); a2.tick_params(axis="x", which="minor", length=0)
a2.set_xlim(pd.Timestamp("2022-06-20"), pd.Timestamp("2023-01-12")); a2.set_xlabel("Glucose test date, 2022 (fortnight)")
for a in (a1, a2): a.spines["bottom"].set_bounds(mdates.date2num(pd.Timestamp("2022-06-20")), mdates.date2num(pd.Timestamp("2022-12-12")))
panel_letter(a1, "a", dx=-0.11, dy=1.03); panel_letter(a2, "b", dx=-0.11, dy=1.10)
fig.savefig(FIG / "FigureS2.png", dpi=600)
plt.close(fig)

# ---- Figure S3: trace plots, main model --------------------------------------------------------
tr = pd.read_csv(OUT / "fig_s_traces_main.csv")
labsT = {"R_men[1,2]": "BMI–BP, men", "R_men[1,3]": "BMI–glycaemic, men", "R_men[2,3]": "BP–glycaemic, men",
         "R_women[1,2]": "BMI–BP, women", "R_women[1,3]": "BMI–glycaemic, women", "R_women[2,3]": "BP–glycaemic, women",
         "female_BMI": "Women vs men, BMI", "female_BP": "Women vs men, BP status", "female_glyc": "Women vs men, glycaemic status"}
# R-hat and bulk ESS as printed by 07_figure_export.R
rh = {"R_men[1,2]": (1.00, 6328), "R_men[1,3]": (1.00, 7127), "R_men[2,3]": (1.00, 5881), "R_women[1,2]": (1.00, 6308),
      "R_women[1,3]": (1.00, 6915), "R_women[2,3]": (1.00, 6662), "female_BMI": (1.00, 8592), "female_BP": (1.00, 8209), "female_glyc": (1.00, 7658)}
chcol = ["#0072B2", "#E69F00", "#009E73", "#CC79A7"]
fig, axes = plt.subplots(3, 3, figsize=(7.2, 5.6), sharex=True)
for ax, (v, lab) in zip(axes.flat, labsT.items()):
    for c in [1, 2, 3, 4]:
        s = tr[tr.chain == c]
        ax.plot(s.iteration, s[v], color=chcol[c - 1], lw=0.3, alpha=0.55)
    r, e = rh[v]
    ax.set_title(f"{lab}\nR̂ {r:.2f}, bulk ESS {e:,}", loc="left", fontsize=8)
    ax.axhline(tr[v].median(), color="#222222", lw=0.6, ls=":")
for ax in axes[-1]: ax.set_xlabel("Post-warmup iteration")
for r_ in range(3): axes[r_, 0].set_ylabel("Correlation" if r_ < 2 else "Coefficient")
for i, c in enumerate(chcol): axes[0, 2].plot([], [], color=c, lw=1.5, label=f"Chain {i + 1}")
fig.legend(*axes[0, 2].get_legend_handles_labels(), loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.04), fontsize=7)
fig.subplots_adjust(hspace=0.75, wspace=0.35)
fig.savefig(FIG / "FigureS3.png", dpi=600)
plt.close(fig)
