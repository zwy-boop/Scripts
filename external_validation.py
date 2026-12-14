# -*- coding: utf-8 -*-

import os, glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

plt.rcParams.update({"font.size": 15, "axes.titlesize": 19, "axes.titleweight": "bold",
                     "axes.labelsize": 16, "xtick.labelsize": 13, "ytick.labelsize": 13})
BASE = '/Users/zhangwanying/PyCharmMiscProject/mycode'
REV  = os.path.join(BASE, 'results/revision/pyscenic')
GEO  = os.path.join(BASE, 'results/pyscenic/geo')
os.makedirs(REV, exist_ok=True)

ISG = ["IFI6","IFI27","IFI35","IFI44","IFI44L","IFIH1","IFIT1","IFIT2","IFIT3",
       "IFITM1","IFITM3","IRF7","ISG15","ISG20","MX1","MX2","OAS1","OAS2","OAS3",
       "OASL","RSAD2","SIGLEC1","STAT1","XAF1","EPSTI1","USP18","IFI16","TAP1"]
CD8M = ["CD8A", "CD8B"]
REMOVE = {"C1QA","C1QB","C1QC","CD68","APOE","APOC1","CD74","CST3","LGALS3",
          "AIF1","CCL18","FCER1G","MS4A1","IGKV4-1","SFTPC",
          "GAPDH","TPI1","AC025164.1","LINC02273","VCAM1"}

# ---------- 1. 基因集----------
def find_geneset(keyword):
    hits = [h for h in glob.glob(f'{BASE}/results/**/*{keyword}*', recursive=True)
            if h.lower().endswith(('.csv', '.txt', '.tsv'))]
    assert hits, f'找不到含 "{keyword}" 的基因集文件，请把 s5 输出目录的文件名发我'
    f = hits[0]
    sep = '\t' if f.endswith('.tsv') else (',' if f.endswith('.csv') else None)
    g = pd.read_csv(f, sep=sep, header=None)[0].astype(str).str.strip().tolist()
    g = [x for x in g if x and x.lower() != 'nan']
    print(f'{keyword}: {len(g)} 个基因, 来自 {f}')
    return g

locked_raw   = find_geneset('locked')
arrested_raw = find_geneset('arrest')
locked   = sorted(set(locked_raw) - REMOVE)
arrested = sorted(set(arrested_raw) - REMOVE)
print(f'清洗后: Locked {len(locked)}, Arrested {len(arrested)}')

def zscore_df(df):
    return pd.DataFrame(stats.zscore(np.log2(df + 1), axis=1), index=df.index, columns=df.columns)

def partial_spearman(x, y, z):
    rx, ry, rz = (stats.rankdata(v) for v in (x, y, z))
    def resid(a, b):
        A = np.column_stack([np.ones(len(b)), b])
        beta, *_ = np.linalg.lstsq(A, a, rcond=None)
        return a - A @ beta
    return stats.spearmanr(resid(rx, rz), resid(ry, rz))

stats_rows = []

# ---------- 2. GSE184537 主图 ----------
xl = os.path.join(GEO, "GSE184537_DiscoverySet_normalized_raw_counts.xlsx")
assert os.path.exists(xl), f'找不到 {xl}'
df = pd.read_excel(xl).set_index("gene.name").drop(columns=["gene.code"]).astype(float)

ZONES = {"H": ("Non-lesional", 0), "E": ("Granuloma-edge", 1),
         "I": ("Granuloma-inner", 2), "C": ("Granuloma-core", 3)}
ZONE_ORDER = ["Non-lesional", "Granuloma-edge", "Granuloma-inner", "Granuloma-core"]
keep = [c for c in df.columns if c[-1] in ZONES]
dropped = [c for c in df.columns if c[-1] not in ZONES]
if dropped: print('忽略列(后缀非 H/E/I/C):', dropped[:5], '...')
df = df[keep]
Z = zscore_df(df)

sc = pd.DataFrame({
    "Locked":      Z.loc[[g for g in locked   if g in Z.index]].mean(),
    "Arrested":    Z.loc[[g for g in arrested if g in Z.index]].mean(),
    "ISG":         Z.loc[[g for g in ISG      if g in Z.index]].mean(),
    "CD8":         Z.loc[[g for g in CD8M     if g in Z.index]].mean()})
sc["zone"]  = [ZONES[c[-1]][0] for c in sc.index]
sc["rank"]  = [ZONES[c[-1]][1] for c in sc.index]
sc["patient"] = [c[:-1] for c in sc.index]
sc["group"] = np.where(sc["rank"] == 0, "Non-lesional", "Granuloma")
sc["Balance"] = sc["Arrested"] - sc["Locked"]
sc.to_csv(os.path.join(REV, "gse184537_scores_revision.csv"))

rho_l, p_l = stats.spearmanr(sc["rank"], sc["Locked"])
rho_b, p_b = stats.spearmanr(sc["rank"], sc["Balance"])
print(f'zone 梯度: Locked rho={rho_l:.2f} P={p_l:.1e}; Balance rho={rho_b:.2f} P={p_b:.1e}')
stats_rows += [("Zone gradient Locked rho", rho_l, p_l),
               ("Zone gradient Balance rho", rho_b, p_b)]

# 患者级配对
p_s = sc.groupby(["patient", "group"])[["Locked", "Arrested", "Balance"]].mean().unstack()
common = p_s["Locked"]["Granuloma"].dropna().index.intersection(
         p_s["Locked"]["Non-lesional"].dropna().index)
bal = pd.DataFrame({
    "Granuloma":    p_s["Arrested"]["Granuloma"][common]    - p_s["Locked"]["Granuloma"][common],
    "Non-lesional": p_s["Arrested"]["Non-lesional"][common] - p_s["Locked"]["Non-lesional"][common]})
p_bal = stats.wilcoxon(bal["Granuloma"], bal["Non-lesional"]).pvalue
p_lck = stats.wilcoxon(p_s["Locked"]["Granuloma"][common],
                       p_s["Locked"]["Non-lesional"][common]).pvalue
print(f'配对 Wilcoxon: Locked P={p_lck:.4f}, Balance P={p_bal:.4f} (n={len(common)})')
stats_rows += [("Paired Locked Wilcoxon P", np.nan, p_lck),
               ("Paired Balance Wilcoxon P", np.nan, p_bal)]

# ---- Fig1: 四联 ----
palette = ["#4C72B0", "#8DA0CB", "#E79F9B", "#C44E52"]
fig, axes = plt.subplots(2, 2, figsize=(16, 12), constrained_layout=True)
for ax, col, ttl in [(axes[0,0], "Locked", "Locked (IFN) signature"),
                     (axes[0,1], "Balance", "Terminal-per-lock balance")]:
    for gname, xoff, c in [("Non-lesional", -0.15, "#4C72B0"), ("Granuloma", 1.15, "#C44E52")]:
        v = p_s[col][gname][common]
        ax.scatter(np.full(len(v), xoff), v, color=c, s=55, zorder=3)
    for p in common:
        ax.plot([-0.15, 1.15], [p_s[col]["Non-lesional"][p], p_s[col]["Granuloma"][p]],
                color="gray", lw=0.8, alpha=0.7)
    pv = p_lck if col == "Locked" else p_bal
    ax.set_title(f"{ttl}\npaired P = {pv:.4f}", fontsize=17)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Non-lesional", "Granuloma"])
    ax.set_ylabel("Signature score (z)" if col == "Locked" else "Balance (z)")
    ax.axhline(0, color="black", lw=0.8)
for ax, col, ttl in [(axes[1,0], "Locked", "Locked (IFN) signature"),
                     (axes[1,1], "Balance", "Terminal-per-lock balance")]:
    data = [sc.loc[sc.zone == z, col] for z in ZONE_ORDER]
    ax.boxplot(data, labels=["NL", "Edge", "Inner", "Core"], showfliers=False, widths=0.6)
    for i, (d, c) in enumerate(zip(data, palette)):
        ax.scatter(np.random.default_rng(2).normal(i + 1, 0.07, len(d)), d, s=40, color=c, alpha=0.8, zorder=3)
    for pat, sub in sc.groupby("patient"):
        sub = sub.sort_values("rank")
        if len(sub) >= 2:
            ax.plot(sub["rank"] + 1, sub[col], color="gray", lw=0.7, alpha=0.45, zorder=1)
    rho, p = stats.spearmanr(sc["rank"], sc[col])
    ax.text(0.03, 0.97, f"trend rho = {rho:.2f}\nP = {p:.1e}", transform=ax.transAxes,
            va="top", fontsize=12, bbox=dict(boxstyle="round", fc="white", ec="gray"))
    ax.set_title(ttl, fontsize=17)
    ax.set_ylabel("Signature score (z)" if col == "Locked" else "Balance (z)")
    ax.axhline(0, color="black", lw=0.8)
fig.suptitle(f"GSE184537 revision: new scFates Locked/Arrested sets "
             f"(Locked n={len(locked)}, Arrested n={len(arrested)})",
             fontsize=19, fontweight="bold")
fig.savefig(os.path.join(REV, "Fig_extval_main_revision.png"), dpi=300, bbox_inches="tight")
plt.close(fig)
print("saved Fig_extval_main_revision.png")

# ---------- 3. 特异性对照 ----------
rng = np.random.default_rng(42)

# 基因索引清洗（去掉 gene.name 里的 NaN/空格，防 'nan' 混进抽样池）
df = df[~df.index.isna()]
df.index = df.index.astype(str).str.strip().str.upper()
Z = zscore_df(df)

# A) 随机基因集零分布（表达量十分位匹配）
mean_expr = np.log2(df + 1).mean(axis=1)
locked_in = [g for g in locked if g in Z.index]
decile = pd.qcut(mean_expr, 10, labels=False, duplicates="drop")
pools = {int(d): mean_expr.index[decile == d].tolist()
         for d in sorted(decile.dropna().unique())}
def null_score():
    genes = []
    for g in locked_in:
        d = decile.get(g, np.nan)
        if pd.isna(d) or int(d) not in pools:
            genes.append(rng.choice(Z.index.tolist()))   # 兜底：查不到分位就从全基因组抽
        else:
            genes.append(rng.choice(pools[int(d)]))
    return Z.loc[genes].mean().values
null_rhos = np.empty(1000)
for i in range(1000):
    null_rhos[i], _ = stats.spearmanr(sc["rank"], null_score())
    if (i + 1) % 200 == 0:
        print(f'  random null {i+1}/1000')
p_null = (1 + np.sum(np.abs(null_rhos) >= abs(rho_l))) / 1001

# B) ISG 敏感性
rho_isg, p_isg = stats.spearmanr(sc["Locked"], sc["ISG"])
locked_noISG = [g for g in locked if g not in set(ISG)]
rho_ni, p_ni = stats.spearmanr(
    sc["rank"], Z.loc[[g for g in locked_noISG if g in Z.index]].mean())
rho_isg_zone, p_isg_zone = stats.spearmanr(sc["rank"], sc["ISG"])
print(f'随机零分布: 观察 rho={rho_l:.2f}, 经验 P={p_null:.4f}')
print(f'ISG: 与Locked相关 rho={rho_isg:.2f} (P={p_isg:.1e}); '
      f'去ISG后梯度 rho={rho_ni:.2f} (P={p_ni:.1e}); ISG单独梯度 rho={rho_isg_zone:.2f} (P={p_isg_zone:.1e})')
stats_rows += [("Random-null empirical P (Locked gradient)", rho_l, p_null),
               ("Spearman ISG vs Locked", rho_isg, p_isg),
               ("Locked-noISG gradient rho", rho_ni, p_ni)]

# C) CD8 校正
rho_cd8_zone, p_cd8_zone = stats.spearmanr(sc["rank"], sc["CD8"])
rho_adj, p_adj = partial_spearman(sc["rank"].values, sc["Locked"].values, sc["CD8"].values)
print(f'CD8 校正: raw rho={rho_l:.2f} (P={p_l:.1e}); '
      f'CD8-adjusted rho={rho_adj:.2f} (P={p_adj:.1e}); CD8-zone rho={rho_cd8_zone:.2f} (P={p_cd8_zone:.1e})')
stats_rows += [("CD8-adjusted Locked gradient rho", rho_adj, p_adj),
               ("Spearman CD8 vs zone rank", rho_cd8_zone, p_cd8_zone)]

# ---- Fig2: 特异性对照三联 ----
fig, axes = plt.subplots(1, 3, figsize=(21, 6.2), constrained_layout=True)
axes[0].hist(null_rhos, bins=40, color="#8c9aa5", edgecolor="black")
axes[0].axvline(rho_l, color="#b2182b", lw=2.5)
axes[0].set_title(f"Random gene-set null (n=1000)\nobserved rho = {rho_l:.2f}, "
                  f"empirical P = {p_null:.4f}", fontsize=15)
axes[0].set_xlabel("Spearman rho with zone rank")
axes[0].set_ylabel("Count")
for z, c in zip(ZONE_ORDER, palette):
    m = sc.zone == z
    axes[1].scatter(sc.loc[m, "ISG"], sc.loc[m, "Locked"], s=35, color=c, alpha=0.8, label=z)
axes[1].set_title(f"ISG vs Locked signature\nrho = {rho_isg:.2f} (P = {p_isg:.1e})", fontsize=15)
axes[1].set_xlabel("ISG signature (z)")
axes[1].set_ylabel("Locked (z)")
axes[1].legend(fontsize=11, loc="lower right")
vals_rho = [rho_l, rho_ni, rho_isg_zone]
colors3 = ["#b2182b", "#d73027", "#4C72B0"]
axes[2].bar(range(3), vals_rho, color=colors3, edgecolor="black", width=0.6, zorder=3)
for i, v in enumerate(vals_rho):
    axes[2].text(i, v + (0.02 if v >= 0 else -0.02), f"{v:.2f}", ha="center",
                 va="bottom" if v >= 0 else "top", fontsize=13, fontweight="bold")
axes[2].axhline(0, color="black", lw=1)
axes[2].set_xticks(range(3))
axes[2].set_xticklabels(["Locked\n(full)", "Locked\n(no ISG)", "ISG alone"])
axes[2].set_title("Zone-gradient rho:\nISG-removed sensitivity", fontsize=15)
axes[2].set_ylabel("Spearman rho")
fig.suptitle("Specificity controls (Revision 4 / Concern 6)", fontsize=19, fontweight="bold")
fig.savefig(os.path.join(REV, "Fig_extval_specificity.png"), dpi=300, bbox_inches="tight")
plt.close(fig)
print("saved Fig_extval_specificity.png")




# ---------- 4. GSE19491 血液队列（per-GSM 文件 + GPL6947 探针映射） ----------
import re, gzip
RAW = os.path.join(GEO, "gse19491_raw")
assert os.path.isdir(RAW), f'找不到 {RAW}，确认 gse19491_raw 目录位置'
GROUP = {"PTB": "PTB", "LTB": "LTB", "CON": "HC", "H": "HC"}
CELLS = {"CD8", "CD4", "Mono", "Neut"}

# ---- 4.0 探针 -> symbol 映射（读本地 GPL6947.annot.gz，解析后缓存 csv） ----
MAP_CSV = os.path.join(GEO, "GPL6947_probe2symbol.csv")
if not os.path.exists(MAP_CSV):
    local_gz = os.path.join(GEO, "GPL6947.annot.gz")
    assert os.path.exists(local_gz), \
        '本地没有 GPL6947.annot.gz，请先 curl 下载到 geo 目录（见对话）'
    print("读取本地注释:", local_gz)
    with gzip.open(local_gz, "rt", errors="replace") as fh:
        text = fh.read()
    tbl = None
    for beg, end in (("!platform_table_begin", "!platform_table_end"),
                     ("!Annotation_table_begin", "!Annotation_table_end")):
        if beg in text:
            tbl = text.split(beg)[1].split(end)[0].strip("\n")
            break
    assert tbl is not None, '找不到注释表，把 gzcat GPL6947.annot.gz | head -20 发我'
    import io
    pl = pd.read_csv(io.StringIO(tbl), sep="\t", dtype=str)
    idcol = "ID" if "ID" in pl.columns else pl.columns[0]
    symc = [c for c in pl.columns if "symbol" in c.lower()]
    assert symc, f'平台表无 symbol 列，列名: {list(pl.columns)}'
    mp = pl[[idcol, symc[0]]].dropna()
    mp.columns = ["probe", "symbol"]
    mp["symbol"] = (mp["symbol"].astype(str).str.split("///").str[0]
                    .str.strip().str.upper())
    mp = mp[(mp.symbol != "") & ~mp.symbol.str.contains("---", na=False)]
    mp.to_csv(MAP_CSV, index=False)
    print(f'映射表: {len(mp)} 条探针注释')
p2s = pd.read_csv(MAP_CSV).set_index("probe")["symbol"].to_dict()
print(f'载入探针映射: {len(p2s)} 条')

# ---- 4.1 读样本（保留基线 long_0 与无 long 标记，删 long_1/2/...） ----
series, meta = [], []
for fn in sorted(os.listdir(RAW)):
    if not fn.endswith(".txt.gz") or not fn.startswith("GSM"):
        continue
    toks = fn.replace(".txt.gz", "").split("_")
    grp = next((GROUP[t] for t in toks if t in GROUP), None)
    if grp is None:
        continue                                   # SLE/Staph 等对照病跳过
    if any(t in CELLS for t in toks):
        continue                                   # 只要全血，不要分选细胞
    mlong = re.search(r"_long_(\d+)_", fn)
    if mlong and mlong.group(1) != "0":
        continue                                   # 删随访，留基线 long_0
    m = re.match(r"(GSM\d+)", fn)
    gsm = m.group(1) if m else fn
    try:
        d = pd.read_csv(os.path.join(RAW, fn), sep="\t", compression="gzip")
    except Exception:
        continue
    vcol = [c for c in d.columns if str(c).strip().lower() == "value"]
    gcol = [c for c in d.columns
            if "id_ref" in str(c).lower() or "probe" in str(c).lower()
            or str(c).strip().lower() == "id"]
    if not vcol or not gcol:
        continue
    s = d.set_index(gcol[0])[vcol[0]]
    s.index = s.index.astype(str).str.strip()
    series.append(s.rename(gsm))
    meta.append({"gsm": gsm, "group": grp})

assert series, '一个合格样本都没读到，把 gse19491_raw 里文件名样例发我'
mat = pd.concat(series, axis=1)                     # 探针 x 样本
meta = pd.DataFrame(meta).set_index("gsm")
print(f'样本数: {mat.shape[1]}; 探针数: {mat.shape[0]}')
print(meta.group.value_counts().to_string())

# ---- 4.2 探针 -> symbol 聚合 ----
mat = mat[~mat.index.isna()]
mat.index = mat.index.astype(str).str.strip()
mat.index = pd.Index(mat.index.map(lambda p: p2s.get(p)))
mat = mat[~mat.index.isna()]
mat = mat.groupby(level=0).mean()                   # 同基因多探针取均值
print(f'映射后基因数: {mat.shape[0]}')

hit_l = len([g for g in locked if g in mat.index])
hit_a = len([g for g in arrested if g in mat.index])
print(f'基因命中: Locked {hit_l}/{len(locked)}, Arrested {hit_a}/{len(arrested)}')
assert hit_l >= 50, '映射后命中仍太低，把打印发我检查'

# ---- 4.3 分数、统计、画图 ----
mat = mat.clip(lower=0)                             # VALUE 含负的背景校正残差
Z2 = pd.DataFrame(stats.zscore(np.log2(mat + 1), axis=1),
                  index=mat.index, columns=mat.columns)
s2 = pd.DataFrame({
    "Locked":   Z2.loc[[g for g in locked   if g in Z2.index]].mean(),
    "Arrested": Z2.loc[[g for g in arrested if g in Z2.index]].mean()})
s2["Balance"] = s2["Arrested"] - s2["Locked"]
s2["group"] = meta["group"]
kw = {c: stats.kruskal(*[s2.loc[s2.group == g, c] for g in ["HC", "LTB", "PTB"]]).pvalue
      for c in ["Locked", "Balance"]}
print(f'Kruskal-Wallis: Locked P={kw["Locked"]:.2e}, Balance P={kw["Balance"]:.2e}')
stats_rows += [("GSE19491 KW Locked P", np.nan, kw["Locked"]),
               ("GSE19491 KW Balance P", np.nan, kw["Balance"])]
s2.to_csv(os.path.join(REV, "gse19491_scores_revision.csv"))

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5), constrained_layout=True)
gpalette = {"HC": "#4C72B0", "LTB": "#8DA0CB", "PTB": "#C44E52"}
for ax, col in [(axes[0], "Locked"), (axes[1], "Balance")]:
    data = [s2.loc[s2.group == g, col] for g in ["HC", "LTB", "PTB"]]
    ax.boxplot(data, labels=["HC", "LTB", "PTB"], showfliers=False, widths=0.6)
    for i, g in enumerate(["HC", "LTB", "PTB"]):
        d = s2.loc[s2.group == g, col]
        ax.scatter(np.random.default_rng(3).normal(i + 1, 0.08, len(d)), d, s=28,
                   color=gpalette[g], alpha=0.6, zorder=3)
    ax.set_title(f"{col}\nKruskal-Wallis P = {kw[col]:.1e}", fontsize=16)
    ax.set_ylabel("Signature score (z)" if col == "Locked" else "Balance (z)")
    ax.axhline(0, color="black", lw=0.8)
fig.suptitle("GSE19491 whole blood (HC/LTB/PTB), revision gene sets",
             fontsize=18, fontweight="bold")
fig.savefig(os.path.join(REV, "Fig_extval_gse19491.png"), dpi=300, bbox_inches="tight")
plt.close(fig)
print("saved Fig_extval_gse19491.png")