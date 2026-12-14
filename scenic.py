#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
revision_scenic_vis.py — pySCENIC 结果可视化 v2（只读已有输出，不重算）
====================================================================
  V1: v1_regulon_activity_heatmap.png — 差异 regulon 的 z-score 聚类热图
      行 = regulon（Tem 中 3/3 患者方向一致的差异 regulon，行间聚类），
      列 = 10 列（5 亚群 × Low/High），蓝白红 RdBu_r
  V2: v2_candidate_expression_paired.png — 四交集基因表达的配对点线图
  V3: v3_candidate_regulon_dpt_lines.png — 四 regulon 沿 DPT 的活性折线
      （细胞级分 bin 均值，无误差棒，2×2 面板）
  V4: v4_candidate_regulon_umap.png — 四 regulon AUC 的 UMAP 投影（Reds）

输入（均已存在）：pyscenic/auc_mtx.csv、s1_adata_scfates.h5ad、
                  pyscenic/s8_regulon_paired_stats.csv、CD8_meta.csv
用法：python revision_scenic_vis.py            # V1-V4 全跑
      python revision_scenic_vis.py V1 V4      # 或指定
"""

import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import sparse, stats
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import pdist
import scanpy as sc

# ------------------------------------------------------------------ 配置
DATA = "/Users/zhangwanying/Desktop/humanlung/revision_qc"
OUT = "/Users/zhangwanying/PyCharmMiscProject/mycode/results/revision"
OUT_SCENIC = os.path.join(OUT, "pyscenic")
os.makedirs(OUT, exist_ok=True)

SEED = 42
CT_ORDER = ["Naive", "Tem_1", "Tem_2", "TEMRA_like", "Trm"]
GRP_COLORS = {"Low": "#4C72B0", "High": "#DD4B4B"}
CAND4 = ["BACH1", "EOMES", "PPARG", "STAT1"]


def _load_auc_with_meta():
    auc = pd.read_csv(os.path.join(OUT_SCENIC, "auc_mtx.csv"), index_col=0)
    md = pd.read_csv(os.path.join(DATA, "CD8_meta.csv"), index_col=0)
    md.index = md.index.astype(str)
    df = auc.join(md[["celltype", "group", "Patient", "sample"]])
    df["Patient"] = df["Patient"].astype(str)
    return auc, df


def _subset_group_matrix(df, regs):
    """样本级均值 → (亚群×组, regulon) 均值矩阵，行 = ct|grp 共 10 行。"""
    smean = df.groupby(["celltype", "group", "Patient", "sample"])[regs].mean()
    mat = smean.groupby(level=[0, 1]).mean()
    mat = mat.reindex(pd.MultiIndex.from_product(
        [CT_ORDER, ["Low", "High"]], names=["celltype", "group"]))
    return mat


# ------------------------------------------------------------------ V1
def v1():
    """横版热图：行 = 10 个（亚群×组），列 = 差异 regulon（z-score，列聚类）。"""
    print("=" * 60)
    print("V1 差异 regulon 活性热图（横版 z-score）")
    print("=" * 60)
    auc, df = _load_auc_with_meta()
    regs_all = auc.columns.tolist()

    # 候选池（收紧版）= A 差异（Tem 3/3 方向一致）∪ B 富集（FDR<0.05）∪ 四候选
    stab_path = os.path.join(OUT_SCENIC, "s8_regulon_paired_stats.csv")
    pool = set()
    if os.path.exists(stab_path):
        stab = pd.read_csv(stab_path)
        t = stab[stab["subset"] == "Tem"].copy()
        a = set(t.loc[t["frac_pairs_Higher"].isin([0.0, 1.0]), "regulon"])
        pool |= a
        print(f"  A 差异（Tem 3/3 一致）: {len(a)}")
    enr_path = os.path.join(OUT_SCENIC, "s8_regulon_enrichment_in_sets.csv")
    if os.path.exists(enr_path):
        enr = pd.read_csv(enr_path)
        sig = enr[enr["FDR"] < 0.05]
        b = set(sig["TF"].astype(str) + "(+)") & set(regs_all)
        pool |= b
        print(f"  B 富集（FDR<0.05）: {len(b)}（检验过的共 {enr['TF'].nunique()} 个）")
    # 强制并入四个候选
    pool |= {f"{g}(+)" for g in CAND4 if f"{g}(+)" in regs_all}
    diff_regs = sorted(pool & set(regs_all))
    print(f"  并集后候选 regulon 总数: {len(diff_regs)}")

    mat = _subset_group_matrix(df, diff_regs)           # 10 行 × n 列
    z = (mat - mat.mean(axis=0)) / (mat.std(axis=0) + 1e-9)
    z = z.dropna(axis=1)                                # 去零方差
    order = leaves_list(linkage(pdist(z.T.values), method="average"))
    z = z.iloc[:, order]                                # 基因（列）聚类

    n_r = z.shape[1]
    x_fs = 14 if n_r <= 60 else (12 if n_r <= 100 else 10)
    fig, ax = plt.subplots(figsize=(min(max(0.38 * n_r + 4, 12), 24), 6.5))
    im = ax.imshow(z.values, aspect="auto", cmap="RdBu_r",
                   vmin=-2.5, vmax=2.5)
    row_labels = [f"{ct}|{grp}" for ct, grp in z.index]
    ax.set_yticks(range(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=20, fontweight="bold")
    names = [c.replace("(+)", "") for c in z.columns]
    ax.set_xticks(range(n_r))
    ax.set_xticklabels(names, rotation=90, fontsize=x_fs, fontweight="bold")
    for lab, n in zip(ax.get_xticklabels(), names):
        if n in CAND4:
            lab.set_color("#C0392B")
    for y in range(2, len(row_labels), 2):
        ax.axhline(y - 0.5, color="white", lw=2)
    cb = fig.colorbar(im, ax=ax, pad=0.015, shrink=0.85)
    cb.set_label("Z-scored regulon AUC", fontsize=11)
    ax.set_title(f"Regulon activity across subsets and lesion groups "
                 f"(n = {n_r})", fontsize=13)
    fig.tight_layout()
    out = os.path.join(OUT, "v1_regulon_activity_heatmap.png")
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    z.round(2).to_csv(os.path.join(OUT, "v1_regulon_activity_zscores.csv"))
    print(" ", out)
    return z


# ------------------------------------------------------------------ V2
def v2():
    """四交集基因表达：细胞级箱线 + 患者级配对连线（同正文图1样式）。"""
    print("=" * 60)
    print("V2 候选基因表达箱线 + 患者配对连线（Tem 细胞）")
    print("=" * 60)
    a = sc.read_h5ad(os.path.join(OUT, "s1_adata_scfates.h5ad"))
    sub = a[a.obs["celltype"].isin(["Tem_1", "Tem_2"])].copy()

    df = sub.obs[["Patient", "group"]].copy()
    genes = [g for g in CAND4 if g in sub.var_names]
    for g in genes:
        j = sub.var_names.get_loc(g)
        c = sub.X[:, j]
        df[g] = c.toarray().ravel() if sparse.issparse(c) else np.asarray(c).ravel()
    df["Patient"] = df["Patient"].astype(str)

    fig, axes = plt.subplots(1, len(genes),
                             figsize=(3.6 * len(genes), 4.6))
    axes = np.atleast_1d(axes)
    rows = []
    for ax, g in zip(axes, genes):
        data = [df.loc[df["group"] == grp, g].dropna() for grp in ["Low", "High"]]
        ax.boxplot(data, positions=[0, 1], widths=0.5, showfliers=False,
                   medianprops=dict(color="black"))
        piv = df.groupby(["Patient", "group"])[g].median().unstack()
        piv = piv.dropna(subset=["High", "Low"])
        try:
            p = stats.wilcoxon(piv["High"], piv["Low"]).pvalue
        except ValueError:
            p = np.nan
        fc = np.log2((piv["High"].mean() + 1e-4) / (piv["Low"].mean() + 1e-4))
        for _, r in piv.iterrows():
            ax.plot([0, 1], [r["Low"], r["High"]], color="#999999", lw=1.4)
        for xpos, grp in enumerate(["Low", "High"]):
            vals = piv[grp].dropna()
            ax.scatter([xpos] * len(vals), vals, s=75,
                       facecolor=GRP_COLORS[grp], edgecolor="black", zorder=5)
        ax.set_title(f"{g}\npaired p={p:.2f}, log2FC={fc:.2f}", fontsize=13)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["Low", "High"], fontsize=12)
        ax.tick_params(axis="y", labelsize=10)
        rows.append({"gene": g, "n_pairs": len(piv),
                     "median_Low": piv["Low"].median(),
                     "median_High": piv["High"].median(),
                     "log2FC": fc, "paired_p": p})
    axes[0].set_ylabel("Log-normalized expression", fontsize=12)
    fig.suptitle("Candidate TF expression in Tem cells "
                 "(cells: boxes; patients: paired lines)", fontsize=13)
    fig.tight_layout()
    out = os.path.join(OUT, "v2_candidate_expression_paired.png")
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    pd.DataFrame(rows).to_csv(
        os.path.join(OUT, "v2_candidate_expression_paired_stats.csv"),
        index=False)
    print(" ", out)
    print(pd.DataFrame(rows).to_string(index=False))


# ------------------------------------------------------------------ V3
def v3():
    """四 regulon 沿 DPT 的活性折线（细胞级 bin 均值，无误差棒）。"""
    print("=" * 60)
    print("V3 候选 regulon 沿 DPT 活性折线")
    print("=" * 60)
    a = sc.read_h5ad(os.path.join(OUT, "s1_adata_scfates.h5ad"))
    auc = pd.read_csv(os.path.join(OUT_SCENIC, "auc_mtx.csv"), index_col=0)

    regs = [f"{t}(+)" for t in CAND4 if f"{t}(+)" in auc.columns]
    if not regs:
        print("  候选 regulon 不在 auc_mtx 中，跳过 V3")
        return

    keep = (a.obs["celltype"] != "Naive").values & ~a.obs["dpt"].isna().values
    sub = a[keep]
    common = sub.obs_names.intersection(auc.index)
    sub = sub[common]
    auc_sub = auc.loc[common]

    meta = sub.obs[["group", "dpt"]].copy()
    meta["bin"] = pd.qcut(meta["dpt"], 20, labels=False,
                          duplicates="drop").values
    x_center = meta.groupby("bin")["dpt"].mean()

    fig, axes = plt.subplots(2, 2, figsize=(10, 7.5))
    axes = axes.ravel()
    for ax, reg in zip(axes, regs):
        df = meta.copy()
        df["auc"] = auc_sub[reg].values
        gmean = df.groupby(["group", "bin"])["auc"].mean().unstack("group")
        for grp in ["Low", "High"]:
            m = gmean[grp].dropna()
            ax.plot(x_center.reindex(m.index), m.values, lw=2.2,
                    color=GRP_COLORS[grp], label=grp)
        tf = reg.replace("(+)", "")
        ax.set_title(tf, fontsize=14)
        ax.set_xlabel("DPT", fontsize=11)
        ax.set_ylabel("Regulon AUC", fontsize=11)
        ax.tick_params(labelsize=10)
        ax.legend(frameon=False, fontsize=10)
    for k in range(len(regs), len(axes)):
        axes[k].axis("off")
    fig.suptitle("Regulon activity along differentiation trajectory",
                 fontsize=14)
    fig.tight_layout()
    out = os.path.join(OUT, "v3_candidate_regulon_dpt_lines.png")
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(" ", out)


# ------------------------------------------------------------------ V4
def v4():
    """四 regulon AUC 在 UMAP 上的投影（Reds 单色系）。"""
    print("=" * 60)
    print("V4 候选 regulon UMAP 投影")
    print("=" * 60)
    a = sc.read_h5ad(os.path.join(OUT, "s1_adata_scfates.h5ad"))
    auc = pd.read_csv(os.path.join(OUT_SCENIC, "auc_mtx.csv"), index_col=0)

    regs = [f"{t}(+)" for t in CAND4 if f"{t}(+)" in auc.columns]
    if not regs:
        print("  候选 regulon 不在 auc_mtx 中，跳过 V4")
        return
    common = a.obs_names.intersection(auc.index)
    xy = a.obsm["X_umap"]

    fig, axes = plt.subplots(1, len(regs),
                             figsize=(4.6 * len(regs), 4.6))
    axes = np.atleast_1d(axes)
    for ax, reg in zip(axes, regs):
        v = auc.loc[common, reg].reindex(a.obs_names)
        v = v.fillna(0).values
        scb = ax.scatter(xy[:, 0], xy[:, 1], c=v, cmap="Reds",
                         s=5, alpha=0.85, linewidths=0)
        cb = fig.colorbar(scb, ax=ax, pad=0.01, shrink=0.8)
        cb.set_label("Regulon AUC", fontsize=10)
        ax.set_title(reg, fontsize=14)
        ax.set_xlabel("UMAP1", fontsize=11)
        ax.set_ylabel("UMAP2", fontsize=11)
        ax.set_xticks([]); ax.set_yticks([])
        ax.tick_params(labelsize=9)
    fig.tight_layout()
    out = os.path.join(OUT, "v4_candidate_regulon_umap.png")
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(" ", out)


# ------------------------------------------------------------------ main
STEPS = {"V1": v1, "V2": v2, "V3": v3, "V4": v4}

if __name__ == "__main__":
    todo = [s.upper() for s in sys.argv[1:]] or ["V1", "V2", "V3", "V4"]
    for s in todo:
        if s not in STEPS:
            print(f"未知步骤 {s}，可用：{sorted(STEPS)}")
            continue
        STEPS[s]()

