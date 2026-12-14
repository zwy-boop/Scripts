#!/usr/bin/env python3


import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc
from scipy import stats

# ------------------------------------------------------------------ 配置
DATA = "/Users/zhangwanying/Desktop/humanlung/revision_qc"
OUT = "/Users/zhangwanying/PyCharmMiscProject/mycode/results/revision"
os.makedirs(OUT, exist_ok=True)

SEED = 42
CT_ORDER = ["Naive", "Tem_1", "Tem_2", "TEMRA_like", "Trm"]
CT_COLORS = {"Naive": "#66C2A5", "TEMRA_like": "#FC8D62", "Tem_1": "#8DA0CB",
             "Tem_2": "#E78AC3", "Trm": "#A6D854"}
GRP_COLORS = {"Low": "#4C72B0", "High": "#DD4B4B"}

SIG_CYTO = ["PRF1", "GZMB", "GNLY", "NKG7", "GZMA"]
SIG_TERMEFF = ["KLRG1", "CX3CR1", "FGFBP2", "FCGR3A"]

_H5AD_CACHE = os.path.join(OUT, "s0_cd8_lognorm.h5ad")


# ------------------------------------------------------------------ S0
def load_adata(force_reload=False):
    """读取 R 端导出的 lognorm 矩阵 + meta，构建 AnnData（含 UMAP）。"""
    if os.path.exists(_H5AD_CACHE) and not force_reload:
        return sc.read_h5ad(_H5AD_CACHE)
    md = pd.read_csv(os.path.join(DATA, "CD8_meta.csv"), index_col=0)
    md.index = md.index.astype(str)
    ex = pd.read_csv(os.path.join(DATA, "CD8_lognorm.csv"), index_col=0)
    ex = ex.loc[:, md.index]
    adata = sc.AnnData(ex.T.astype(np.float32))
    del ex
    adata.obs = md[["sample", "Patient", "group", "celltype",
                    "nFeature_RNA", "nCount_RNA", "mitoRatio", "RiboRatio"]].copy()
    adata.obsm["X_umap"] = md[["UMAP_1", "UMAP_2"]].values
    adata.obs["Patient"] = adata.obs["Patient"].astype(str)
    adata.write(_H5AD_CACHE)
    print(f"  已缓存 AnnData → {_H5AD_CACHE}")
    return adata


def s0(adata=None):
    adata = load_adata()
    print("=" * 60)
    print("S0 数据校验")
    print("=" * 60)
    print("细胞 × 基因:", adata.shape)
    print("\ncelltype 分布:\n", adata.obs["celltype"].value_counts())
    print("\nsample × group:\n", pd.crosstab(adata.obs["sample"], adata.obs["group"]))
    print("\nPatient:", sorted(adata.obs["Patient"].unique()))
    return adata


# ------------------------------------------------------------------ S1
def fit_scfates_clean(a, seed=SEED, nodes=50, use_rep="X_pca",
                      root_mode="naive", max_rounds=5):
    """拟合 scFates 树（迭代剔除软分配全零的离群细胞）→ 选根 → pseudotime。"""
    import scFates as scf

    excluded = []
    for _ in range(max_rounds):
        scf.tl.tree(a, method="ppt", Nodes=nodes, use_rep=use_rep,
                    ndims_rep=30, seed=seed)
        rs = np.asarray(a.obsm["X_R"]).sum(axis=1)
        bad = (rs == 0) | np.isnan(rs)
        if not bad.any():
            break
        excluded.extend(a.obs_names[bad].tolist())
        a = a[~bad].copy()

    B = a.uns["graph"]["B"]
    B = B.toarray() if hasattr(B, "toarray") else np.asarray(B)
    R = np.asarray(a.obsm["X_R"])
    tips = np.where((B > 0).sum(axis=1) == 1)[0]
    if root_mode == "naive":
        is_naive = (a.obs["celltype"] == "Naive").astype(float).values
        score = (R.T @ is_naive) / np.maximum(R.sum(axis=0), 1e-9)
        root_tip = int(tips[np.argmax(score[tips])])
    else:
        rng = np.random.default_rng(seed)
        root_tip = int(rng.choice(tips))
    scf.tl.root(a, root=root_tip)
    scf.tl.pseudotime(a, n_jobs=4)
    pt_col = "t" if "t" in a.obs else "pseudotime"
    return a, a.obs[pt_col].astype(float), root_tip, excluded


def build_rep(adata, exclude_genes=None, hvg=False, harmony=False):
  
    a = adata.copy()
    if exclude_genes:
        drop = [g for g in exclude_genes if g in a.var_names]
        a = a[:, [g not in drop for g in a.var_names]].copy()
        print(f"  剔除 {len(drop)} 个签名基因后剩 {a.n_vars} 个基因")
    if hvg:
        sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor="seurat")
    sc.pp.filter_genes(a, min_cells=3)
    var = np.asarray(a.X.var(axis=0)).ravel()
    if (var == 0).any():
        a = a[:, var > 0].copy()
        print(f"  剔除零方差基因后剩 {a.n_vars} 个基因")
    sc.pp.scale(a, max_value=10)
    sc.tl.pca(a, n_comps=30, mask_var="highly_variable" if hvg else None,
              random_state=SEED)
    if harmony:
        import harmonypy as hm
        ho = hm.run_harmony(a.obsm["X_pca"], a.obs, "sample",
                            verbose=False, random_state=SEED)
        a.obsm["X_harmony"] = np.asarray(ho.Z_corr)
    return a


def paired_pt_table(adata, pt_col="pseudotime"):
    """每患者每亚群中位 pseudotime → 3 对患者的配对 Wilcoxon。"""
    df = adata.obs[["sample", "Patient", "group", "celltype", pt_col]].copy()
    rows = []
    for ct in CT_ORDER:
        sub = df[df["celltype"] == ct]
        piv = sub.groupby(["Patient", "group"])[pt_col].median().unstack()
        piv = piv.dropna(subset=["High", "Low"])
        x, y = piv["High"], piv["Low"]
        try:
            p = stats.wilcoxon(x, y).pvalue if len(x) >= 2 else np.nan
        except ValueError:
            p = np.nan
        rows.append({"celltype": ct, "n_pairs": len(x),
                     "median_pt_Low": y.mean(), "median_pt_High": x.mean(),
                     "ratio_H_over_L": x.mean() / max(y.mean(), 1e-9),
                     "p_paired_wilcoxon": p})
    return pd.DataFrame(rows)


def s1(adata=None):
    print("=" * 60)
    print("S1 scFates 主轨迹 + 配对统计")
    print("=" * 60)
    if adata is None:
        adata = load_adata()
    print(pd.crosstab(adata.obs["celltype"], adata.obs["group"]))

    a = build_rep(adata, hvg=False, harmony=False)
    n0 = a.n_obs
    a, pt, root_tip, excluded = fit_scfates_clean(a, seed=SEED, nodes=50,
                                                  use_rep="X_pca")
    if excluded:
        pd.DataFrame({"barcode": excluded}).to_csv(
            os.path.join(OUT, "s1_trajectory_excluded_cells.csv"), index=False)
        print(f"  剔除软分配全零的离群细胞 {len(excluded)} 个"
              f"（{100*len(excluded)/n0:.2f}%）")
    a.obs["pseudotime"] = pt.values
    a.obs["pt_norm"] = ((pt - pt.min()) / (pt.max() - pt.min())).values
    print(f"root tip = {root_tip}")

    # scanpy DPT（与论文 headline 数字同口径的第二种实现）
    sc.pp.neighbors(a, n_neighbors=15, n_pcs=30)
    sc.tl.diffmap(a)
    a.uns["iroot"] = int(np.flatnonzero(a.obs["celltype"].values == "Naive")[0])
    sc.tl.dpt(a)
    a.obs["dpt"] = a.obs["dpt_pseudotime"].astype(float)
    a.obs["dpt"] = a.obs["dpt"].replace([np.inf, -np.inf], np.nan)

    tab_t = paired_pt_table(a, pt_col="pt_norm")
    tab_t.insert(0, "metric", "scFates_t_norm")
    tab_d = paired_pt_table(a, pt_col="dpt")
    tab_d.insert(0, "metric", "scanpy_DPT")
    tab = pd.concat([tab_t, tab_d], ignore_index=True)
    tab.to_csv(os.path.join(OUT, "s1_pseudotime_paired_stats.csv"), index=False)
    print("\n配对 Wilcoxon（患者级中位数）:")
    print(tab.to_string(index=False))

    df = a.obs
    for ct in CT_ORDER:
        sub = df[df["celltype"] == ct]
        hi = sub.loc[sub["group"] == "High", "dpt"].dropna()
        lo = sub.loc[sub["group"] == "Low", "dpt"].dropna()
        if len(hi) and len(lo):
            print(f"  {ct:10s} DPT cell-level median: High={hi.median():.3f} "
                  f"Low={lo.median():.3f} (ratio={lo.median()/max(hi.median(),1e-9):.2f}x)")

    a.obs[["sample", "Patient", "group", "celltype", "pseudotime", "pt_norm",
           "dpt"]].to_csv(os.path.join(OUT, "s1_scfates_pseudotime.csv"))
    a.write(os.path.join(OUT, "s1_adata_scfates.h5ad"))

    plot_tree(a, tag="s1")
    plot_pseudotime_umap(a, tag="s1")
    plot_paired_box(a, tab[tab["metric"] == "scanpy_DPT"], pt_col="dpt", tag="s1")
    plot_paired_box(a, tab[tab["metric"] == "scFates_t_norm"], pt_col="pt_norm",
                    tag="s1_ptnorm")
    print("S1 完成，输出在", OUT)
    return a


# ------------------------------------------------------------------ 图函数
def _tree_geometry(a):
    B = a.uns["graph"]["B"]
    B = B.toarray() if hasattr(B, "toarray") else np.asarray(B)
    R = np.asarray(a.obsm["X_R"])
    node_xy = (R.T @ a.obsm["X_umap"]) / np.maximum(R.sum(axis=0), 1e-9)[:, None]
    pp_time = a.uns["graph"]["pp_info"].sort_index()["time"].values
    return B, node_xy, pp_time


def plot_tree(a, tag):
    B, node_xy, pp_time = _tree_geometry(a)
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.2))
    for ct in CT_ORDER:
        m = a.obs["celltype"].values == ct
        axes[0].scatter(a.obsm["X_umap"][m, 0], a.obsm["X_umap"][m, 1],
                        s=2, color=CT_COLORS[ct], alpha=0.35, label=ct)
    for grp, col in GRP_COLORS.items():
        m = a.obs["group"].values == grp
        axes[1].scatter(a.obsm["X_umap"][m, 0], a.obsm["X_umap"][m, 1],
                        s=2, color=col, alpha=0.25, label=grp)
    for ax in axes:
        for i in range(B.shape[0]):
            for j in range(i + 1, B.shape[1]):
                if B[i, j] > 0:
                    ax.plot([node_xy[i, 0], node_xy[j, 0]],
                            [node_xy[i, 1], node_xy[j, 1]],
                            color="black", lw=1.0, alpha=0.55, zorder=3)
        sc_cb = ax.scatter(node_xy[:, 0], node_xy[:, 1], c=pp_time, cmap="viridis",
                           s=45, edgecolor="white", linewidth=0.5, zorder=4)
        plt.colorbar(sc_cb, ax=ax, label="Distance from root")
        ax.set_xticks([]); ax.set_yticks([])
        ax.legend(markerscale=7, frameon=False, fontsize=13, loc="upper left")
    axes[0].set_title("scFates tree - celltype", fontsize=15)
    axes[1].set_title("scFates tree - group", fontsize=15)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"{tag}_scfates_tree.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)


def plot_pseudotime_umap(a, tag):
    fig, ax = plt.subplots(figsize=(8, 5.4))
    scb = ax.scatter(a.obsm["X_umap"][:, 0], a.obsm["X_umap"][:, 1],
                     c=a.obs["pt_norm"], cmap="viridis", s=3, alpha=0.6)
    plt.colorbar(scb, ax=ax, label="Pseudotime (normalized)")
    ax.set_title("scFates pseudotime on UMAP", fontsize=14)
    ax.set_xticks([]); ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"{tag}_pseudotime_umap.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)


def plot_paired_box(a, tab, tag, pt_col="pseudotime"):
    """每亚群：细胞级箱线（背景）+ 患者级配对连线（前景）"""
    df = a.obs[a.obs["celltype"].isin(CT_ORDER)]
    fig, axes = plt.subplots(1, len(CT_ORDER), figsize=(16, 4.3), sharey=False)
    for ax, ct in zip(axes, CT_ORDER):
        sub = df[df["celltype"] == ct]
        data = [sub.loc[sub["group"] == g, pt_col].dropna() for g in ["Low", "High"]]
        ax.boxplot(data, positions=[0, 1], widths=0.5, showfliers=False,
                   medianprops=dict(color="black"))
        piv = sub.groupby(["Patient", "group"])[pt_col].median().unstack()
        for _, r in piv.dropna().iterrows():
            ax.plot([0, 1], [r["Low"], r["High"]], color="#999999", lw=1.4)
        for xpos, g in enumerate(["Low", "High"]):
            vals = piv[g].dropna()
            ax.scatter([xpos] * len(vals), vals, s=70, facecolor=GRP_COLORS[g],
                       edgecolor="black", zorder=5)
        p = tab.loc[tab["celltype"] == ct, "p_paired_wilcoxon"]
        title = f"{ct}\npaired p={p.values[0]:.3f}" if len(p) else ct
        ax.set_title(title, fontsize=14)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["Low", "High"], fontsize=12)
        ax.tick_params(axis="y", labelsize=11)
        if ax is axes[0]:
            ax.set_ylabel("Pseudotime", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"{tag}_pseudotime_paired_box.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ 共用
def _temra_paired_logratio(df, pt_col):
    """TEMRA_like 的患者级 log(High/Low) 伪时间比值（各患者中位数取均值）。"""
    sub = df[df["celltype"] == "TEMRA_like"]
    piv = sub.groupby(["Patient", "group"])[pt_col].median().unstack().dropna()
    if len(piv) < 2 or not {"High", "Low"} <= set(piv.columns):
        return np.nan
    return float(np.log(piv["High"] / piv["Low"]).mean())


# ------------------------------------------------------------------ S2
def s2(adata=None):
    """敏感性：seed × Nodes × 空间 × root。
    主图 = 各配置 TEMRA 患者级 log-ratio（方向一致性）；
    辅图 = 细胞级 pseudotime Spearman 相关矩阵（vmin=0）。"""
    print("=" * 60)
    print("S2 敏感性分析（seed / Nodes / 空间 / root）")
    print("=" * 60)
    if adata is None:
        adata = load_adata()
    configs = [
        ("main_s42_N50",  dict(seed=42,  nodes=50, rep="X_pca",     root="naive")),
        ("seed7_N50",     dict(seed=7,   nodes=50, rep="X_pca",     root="naive")),
        ("seed123_N50",   dict(seed=123, nodes=50, rep="X_pca",     root="naive")),
        ("s42_N30",       dict(seed=42,  nodes=30, rep="X_pca",     root="naive")),
        ("s42_N70",       dict(seed=42,  nodes=70, rep="X_pca",     root="naive")),
        ("harmony_space", dict(seed=42,  nodes=50, rep="X_harmony", root="naive")),
        ("random_root",   dict(seed=42,  nodes=50, rep="X_pca",     root="random_tip")),
    ]
    a_base = build_rep(adata, harmony=True)
    base_obs = adata.obs[["Patient", "group", "celltype"]].copy()

    pts, rows = {}, []
    for name, cfg in configs:
        try:
            a_run, pt, root_tip, excl = fit_scfates_clean(
                a_base.copy(), seed=cfg["seed"], nodes=cfg["nodes"],
                use_rep=cfg["rep"], root_mode=cfg["root"])
            pts[name] = pt
            df = base_obs.copy()
            df["pt"] = pt.reindex(df.index)
            lr = _temra_paired_logratio(df, "pt")
            rows.append({"config": name, "root_tip": root_tip, "status": "ok",
                         "n_excluded": len(excl), "temra_logratio_HL": lr})
            print(f"  {name:15s} root={root_tip:3d}  excl={len(excl)}  "
                  f"TEMRA log-ratio(H/L)={lr:.3f}")
        except Exception as e:
            rows.append({"config": name, "root_tip": np.nan,
                         "status": f"failed: {type(e).__name__}",
                         "n_excluded": np.nan, "temra_logratio_HL": np.nan})
            print(f"  {name:15s} 失败（{type(e).__name__}），已记录")
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(OUT, "s2_config_summary.csv"), index=False)

    # ---- 主图：各配置 TEMRA log-ratio（不含 random_root —— 根对照归 S3b） ----
    r = res[(res["config"] != "random_root")].dropna(
        subset=["temra_logratio_HL"]).iloc[::-1]
    fig, ax = plt.subplots(figsize=(8, 3.8))
    colors = ["#DD4B4B" if c == "main_s42_N50" else "#4C72B0" for c in r["config"]]
    ax.barh(r["config"], r["temra_logratio_HL"], color=colors)
    for y, v in enumerate(r["temra_logratio_HL"]):
        ax.text(v - 0.01, y, f"{v:.2f}", va="center", ha="right", fontsize=11)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlim(-0.6, 0.1)
    ax.set_xlabel("TEMRA pseudotime log-ratio (High/Low)", fontsize=12)
    ax.set_title("TEMRA deficit is consistent across trajectory settings",
                 fontsize=13)
    ax.tick_params(labelsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "s2_temra_logratio_configs.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)

    # ---- 辅图：相关矩阵（0 起步） ----
    if pts:
        pt_df = pd.DataFrame(pts)
        pt_df.to_csv(os.path.join(OUT, "s2_pseudotime_all_configs.csv"))
        corr = pt_df.corr(method="spearman", min_periods=2000)
        corr.to_csv(os.path.join(OUT, "s2_pt_spearman_matrix.csv"))
        fig, ax = plt.subplots(figsize=(7, 6))
        im = ax.imshow(corr.values, vmin=0, vmax=1, cmap="RdBu_r")
        ax.set_xticks(range(len(corr))); ax.set_yticks(range(len(corr)))
        ax.set_xticklabels(corr.columns, rotation=45, ha="right", fontsize=10)
        ax.set_yticklabels(corr.columns, fontsize=10)
        for i in range(len(corr)):
            for j in range(len(corr)):
                v = corr.values[i, j]
                ax.text(j, i, f"{v:.2f}", ha="center", va="center",
                        fontsize=8, color="white" if (v > 0.88 or v < 0.12)
                        else "black")
        fig.colorbar(im, label="Spearman rho")
        ax.set_title("Pseudotime correlation across settings", fontsize=13)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, "s2_pt_correlation_heatmap.png"), dpi=300,
                    bbox_inches="tight")
        plt.close(fig)
    print("S2 完成")
    return res


# ------------------------------------------------------------------ S3
def s3(adata=None):
    """阴性对照。
    S3a：患者内细胞级标签置换 ×1000（保留患者结构，只打乱该患者 TEMRA
          细胞的 H/L 标签）→ 组间差异应消失，观测值应在尾部；
    S3b：随机根 ×20，标注 Naive 根在零分布中的秩次。"""
    print("=" * 60)
    print("S3 阴性对照（患者内置换 + 随机根）")
    print("=" * 60)
    s1_path = os.path.join(OUT, "s1_adata_scfates.h5ad")
    if not os.path.exists(s1_path):
        raise RuntimeError("先跑 S1 生成 s1_adata_scfates.h5ad")
    a1 = sc.read_h5ad(s1_path)
    df = a1.obs[["Patient", "group", "celltype", "pseudotime", "dpt"]].copy()

    # ---- S3a 患者内细胞级置换 ×1000 ----
    pats = sorted(df["Patient"].unique())
    obs = _temra_paired_logratio(df, "dpt")
    sub = df[df["celltype"] == "TEMRA_like"].copy()
    rng = np.random.default_rng(42)
    null = []
    for b in range(1000):
        df2 = sub.copy()
        for pat in pats:
            m = df2["Patient"] == pat
            df2.loc[m, "group"] = rng.permutation(df2.loc[m, "group"].values)
        piv = df2.groupby(["Patient", "group"])["dpt"].median().unstack().dropna()
        if len(piv) >= 2 and {"High", "Low"} <= set(piv.columns):
            null.append(float(np.log(piv["High"] / piv["Low"]).mean()))
    null = np.array(null)
    p_emp = float((np.abs(null) >= abs(obs)).mean())
    print(f"S3a 观测 = {obs:.3f}；置换零分布 n={len(null)}: "
          f"mean={null.mean():.3f}, sd={null.std():.3f}, 经验双侧 p={p_emp:.4f}")
    pd.DataFrame({"logratio": null}).to_csv(
        os.path.join(OUT, "s3a_permutation_null.csv"), index=False)

    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.hist(null, bins=40, color="#999999", edgecolor="black")
    ax.axvline(obs, color="#DD4B4B", lw=2, label=f"observed = {obs:.2f}")
    ax.set_xlabel("TEMRA DPT log-ratio (High/Low)", fontsize=12)
    ax.set_ylabel("count (of 1000 permutations)", fontsize=12)
    ax.legend(frameon=False, fontsize=11)
    ax.set_title(f"S3a within-patient label permutation, p = {p_emp:.3f}",
                 fontsize=13)
    ax.tick_params(labelsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "s3a_permutation_null.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)

    # ---- S3b 随机根 ×20 ----
    if adata is None:
        adata = load_adata()
    a_base = build_rep(adata)
    rand_lr, rand_seeds, n_fail = [], [], 0
    for seed in range(20):
        try:
            a_run, pt, _, _ = fit_scfates_clean(a_base.copy(), seed=seed,
                                                nodes=50, use_rep="X_pca",
                                                root_mode="random_tip")
            df3 = a_run.obs[["Patient", "group", "celltype"]].copy()
            df3["pt"] = pt.values
            rand_lr.append(_temra_paired_logratio(df3, "pt"))
            rand_seeds.append(seed)
        except Exception:
            n_fail += 1
    main_lr = _temra_paired_logratio(df.rename(columns={"pseudotime": "pt"}), "pt")
    rand_lr = np.array(rand_lr)
    n_le = int((rand_lr <= main_lr).sum())
    print(f"S3b 主根 = {main_lr:.3f}；随机根 {len(rand_lr)} 个中 {n_le} 个 ≤ 主根"
          f"（经验秩次 p ≈ {n_le/len(rand_lr):.2f}）")
    pd.DataFrame({"seed": rand_seeds, "logratio": rand_lr}).to_csv(
        os.path.join(OUT, "s3b_random_root_null.csv"), index=False)

    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.hist(np.clip(rand_lr, -2.5, 2.5), bins=12, color="#999999",
            edgecolor="black")
    ax.axvline(main_lr, color="#DD4B4B", lw=2, label=f"naive root = {main_lr:.2f}")
    n_out = int((np.abs(rand_lr) > 2.5).sum())
    if n_out:
        ax.text(0.02, 0.92, f"{n_out} degenerate root(s) beyond ±2.5 not shown",
                transform=ax.transAxes, fontsize=10, color="#555555")
    ax.set_xlabel("TEMRA pseudotime log-ratio (High/Low)", fontsize=12)
    ax.set_ylabel("count", fontsize=12)
    ax.legend(frameon=False, fontsize=11)
    ax.set_title(f"S3b random roots (n={len(rand_lr)}), "
                 f"naive root rank {n_le}/{len(rand_lr)}", fontsize=13)
    ax.tick_params(labelsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "s3b_random_root_null.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)
    print("S3 完成")
    return {"obs_dpt_logratio": obs, "perm_null": null, "p_emp": p_emp,
            "main_root_lr": main_lr, "random_root_lr": rand_lr}


# ------------------------------------------------------------------ S4
def s4(adata=None):
    """循环论证检验：剔除 9 个签名基因 / 剔除整个细胞毒相关模块后重建轨迹，
    看 TEMRA 组间差异方向是否保持。"""
    print("=" * 60)
    print("S4 循环论证检验（剔除签名基因/模块后重建轨迹）")
    print("=" * 60)
    if adata is None:
        adata = load_adata()

    genes = adata.var_names
    cyto = [g for g in SIG_CYTO if g in genes]
    X = adata.X
    score = X[:, [genes.get_loc(g) for g in cyto]].mean(axis=1)
    Xc = X - X.mean(axis=0)
    sc_c = score - score.mean()
    denom = np.sqrt((Xc ** 2).sum(axis=0)) * np.sqrt((sc_c ** 2).sum())
    r = (Xc * sc_c[:, None]).sum(axis=0) / np.maximum(denom, 1e-12)
    module = sorted(set(SIG_CYTO + SIG_TERMEFF) |
                    set(genes[np.abs(r) > 0.25].tolist()))
    print(f"  细胞毒相关基因（|r|>0.25）: {int((np.abs(r) > 0.25).sum())} 个；"
          f"模块总大小 {len(module)} 个基因")
    pd.DataFrame({"gene": module, "r_with_cytotoxicity": r[
        [genes.get_loc(g) for g in module]]}).to_csv(
        os.path.join(OUT, "s4_excluded_signature_module.csv"), index=False)

    rows = []
    for tag, excl in [("all_genes", None),
                      ("exclude_9sig", SIG_CYTO + SIG_TERMEFF),
                      ("exclude_module", module)]:
        try:
            a = build_rep(adata, exclude_genes=excl)
            a, pt, _, _ = fit_scfates_clean(a, seed=SEED, nodes=50,
                                            use_rep="X_pca")
            sc.pp.neighbors(a, n_neighbors=15, n_pcs=30)
            sc.tl.diffmap(a)
            a.uns["iroot"] = int(np.flatnonzero(
                a.obs["celltype"].values == "Naive")[0])
            sc.tl.dpt(a)
            a.obs["dpt"] = (a.obs["dpt_pseudotime"].astype(float)
                            .replace([np.inf, -np.inf], np.nan))
            df = a.obs[["Patient", "group", "celltype"]].copy()
            df["t"] = pt.values
            df["dpt"] = a.obs["dpt"].values
            for metric, col in [("scFates_t", "t"), ("scanpy_DPT", "dpt")]:
                lr = _temra_paired_logratio(df, col)
                rows.append({"setting": tag, "metric": metric,
                             "temra_logratio_HL": lr})
                print(f"  {tag:16s} {metric:12s} TEMRA log-ratio(H/L) = {lr:.3f}")
        except Exception as e:
            for metric in ["scFates_t", "scanpy_DPT"]:
                rows.append({"setting": tag, "metric": metric,
                             "temra_logratio_HL": np.nan})
            print(f"  {tag:16s} 失败（{type(e).__name__}），已记录并跳过")
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(OUT, "s4_circularity_check.csv"), index=False)

    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    wide = res.pivot(index="setting", columns="metric",
                     values="temra_logratio_HL").loc[
        ["all_genes", "exclude_9sig", "exclude_module"]]
    wide.plot(kind="bar", ax=ax, color=["#4C72B0", "#DD4B4B"])
    ax.axhline(0, color="black", lw=0.8)
    ax.set_ylabel("TEMRA log-ratio (High/Low)", fontsize=12)
    ax.set_title("S4 TEMRA group difference after signature removal", fontsize=13)
    ax.tick_params(labelsize=11)
    plt.xticks(rotation=0)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "s4_circularity_check.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)
    print("S4 完成")
    return res


# ------------------------------------------------------------------ S5
def _spearman_r_with_dpt(expr_df, dpt):
    """向量化 Spearman：expr_df (cells×genes) 每列与 dpt 的相关。"""
    ok = ~dpt.isna().values
    Xr = expr_df[ok].rank(axis=0).values
    tr = pd.Series(dpt[ok]).rank().values
    Xc = Xr - Xr.mean(axis=0)
    tc = tr - tr.mean()
    denom = np.sqrt((Xc ** 2).sum(axis=0)) * np.sqrt((tc ** 2).sum())
    r = (Xc * tc[:, None]).sum(axis=0) / np.maximum(denom, 1e-12)
    return pd.Series(r, index=expr_df.columns)


def s5(adata=None):
    """maturation-arrested / High-locking 基因集 + 阈值网格敏感性 + Jaccard 热图。"""
    print("=" * 60)
    print("S5 arrested/locked 基因集 + 阈值敏感性")
    print("=" * 60)
    s1_path = os.path.join(OUT, "s1_adata_scfates.h5ad")
    if not os.path.exists(s1_path):
        raise RuntimeError("先跑 S1 生成 s1_adata_scfates.h5ad")
    a = sc.read_h5ad(s1_path)

    keep = (a.obs["celltype"] != "Naive").values & ~a.obs["dpt"].isna().values
    expr = pd.DataFrame(a.X[keep], index=a.obs_names[keep],
                        columns=a.var_names)
    dpt = a.obs["dpt"][keep]
    grp = a.obs["group"][keep].astype(str)
    print(f"  非 Naive 细胞: Low {(grp == 'Low').sum()}, High {(grp == 'High').sum()}")

    r_low = _spearman_r_with_dpt(expr[(grp == "Low").values], dpt[(grp == "Low").values])
    r_high = _spearman_r_with_dpt(expr[(grp == "High").values], dpt[(grp == "High").values])
    mean_diff = expr[(grp == "High").values].mean() - expr[(grp == "Low").values].mean()

    rtab = pd.DataFrame({"r_Low": r_low, "r_High": r_high,
                         "mean_diff_HL": mean_diff}).dropna()
    rtab.to_csv(os.path.join(OUT, "s5_gene_dpt_correlations.csv"))

    R_TH, D_TH = 0.15, 0.10
    arrested = rtab[(rtab["r_Low"] > R_TH) &
                    (rtab["r_Low"] - rtab["r_High"] > R_TH)]
    locked = rtab[(rtab["r_Low"].abs() < R_TH) &
                  (rtab["mean_diff_HL"] > D_TH)]
    locked = locked.drop(index=arrested.index, errors="ignore")
    arr_genes = arrested.sort_values("r_Low", ascending=False).index.tolist()
    lock_genes = locked.sort_values("mean_diff_HL", ascending=False).index.tolist()
    pd.DataFrame({"gene": arr_genes, "set": "arrested"}).to_csv(
        os.path.join(OUT, "s5_arrested_genes.csv"), index=False)
    pd.DataFrame({"gene": lock_genes, "set": "locked"}).to_csv(
        os.path.join(OUT, "s5_locked_genes.csv"), index=False)
    print(f"  arrested: {len(arr_genes)} 个基因；locked: {len(lock_genes)} 个基因")

    rows = []
    for rt in [0.10, 0.15, 0.20, 0.25]:
        for dt in [0.05, 0.10, 0.20]:
            a2 = set(rtab[(rtab["r_Low"] > rt) &
                          (rtab["r_Low"] - rtab["r_High"] > rt)].index)
            l2 = set(rtab[(rtab["r_Low"].abs() < rt) &
                          (rtab["mean_diff_HL"] > dt)].index) - a2
            jac_a = len(a2 & set(arr_genes)) / max(len(a2 | set(arr_genes)), 1)
            jac_l = len(l2 & set(lock_genes)) / max(len(l2 | set(lock_genes)), 1)
            rows.append({"r_threshold": rt, "diff_threshold": dt,
                         "n_arrested": len(a2), "n_locked": len(l2),
                         "jaccard_arrested_vs_main": round(jac_a, 3),
                         "jaccard_locked_vs_main": round(jac_l, 3)})
    grid = pd.DataFrame(rows)
    grid.to_csv(os.path.join(OUT, "s5_threshold_grid.csv"), index=False)
    print("\n阈值网格敏感性:")
    print(grid.to_string(index=False))

    # ---- 阈值 Jaccard 热图 ----
    for gene_set, col in [("arrested", "jaccard_arrested_vs_main"),
                          ("locked", "jaccard_locked_vs_main")]:
        piv = grid.pivot(index="r_threshold", columns="diff_threshold", values=col)
        fig, ax = plt.subplots(figsize=(2.5, 4.2))
        im = ax.imshow(piv.values, vmin=0, vmax=1, cmap="RdBu_r")
        ax.set_xticks(range(len(piv.columns)))
        ax.set_xticklabels(piv.columns, fontsize=11)
        ax.set_yticks(range(len(piv.index)))
        ax.set_yticklabels(piv.index, fontsize=11)
        for i in range(piv.shape[0]):
            for j in range(piv.shape[1]):
                val = piv.values[i, j]
                text_color = "white" if (val > 0.8 or val < 0.2) else "black"
                ax.text(j, i, f"{val:.2f}", ha="center",
                        va="center", fontsize=9, color=text_color)
        ax.set_xlabel("mean-difference threshold", fontsize=12)
        ax.set_ylabel("r threshold", fontsize=12)
        ax.set_title(f"Threshold robustness: {gene_set} set", fontsize=13)
        fig.colorbar(im, label="Jaccard vs main set")
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, f"s5_threshold_heatmap_{gene_set}.png"),
                    dpi=300, bbox_inches="tight")
        plt.close(fig)
    print("S5 完成")
    return {"arrested": arr_genes, "locked": lock_genes, "rtab": rtab}


# ------------------------------------------------------------------ S6
def s6(adata=None):
    """Fig 3 面板（全部扁版大字）：3B DPT-UMAP、3C 配对箱线、
    3D 组成堆叠、3E 横版热图（基因名只在底部出现一次）。"""
    print("=" * 60)
    print("S6 Fig 3 面板（3B/3C/3D/3E）")
    print("=" * 60)
    s1_path = os.path.join(OUT, "s1_adata_scfates.h5ad")
    if not os.path.exists(s1_path):
        raise RuntimeError("先跑 S1")
    a = sc.read_h5ad(s1_path)
    dpt = a.obs[["Patient", "group", "celltype", "dpt"]].copy()

    # ---- 3B: DPT UMAP + Naive root 星标 ----
    fig, ax = plt.subplots(figsize=(8, 5.4))
    scb = ax.scatter(a.obsm["X_umap"][:, 0], a.obsm["X_umap"][:, 1],
                     c=a.obs["dpt"], cmap="viridis", s=5)
    naive_c = a.obsm["X_umap"][a.obs["celltype"].values == "Naive"].mean(axis=0)
    ax.scatter(*naive_c, marker="*", s=600, c="red", edgecolor="white",
               label="Naive root", zorder=3)
    cb = plt.colorbar(scb, ax=ax)
    cb.set_label("Diffusion pseudotime (DPT)", fontsize=11)
    ax.legend(frameon=False, fontsize=11, loc="upper right")
    ax.set_title("Differentiation potential (DPT)", fontsize=14)
    ax.set_xticks([]); ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "f3b_dpt_umap.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)
    print("  f3b_dpt_umap.png")

    # ---- 3C: 配对箱线 ----
    tab = paired_pt_table(a, pt_col="dpt")
    fig, ax = plt.subplots(figsize=(14, 4.8))
    import seaborn as sns
    dpt2 = dpt.dropna(subset=["dpt"])
    sns.boxplot(data=dpt2, x="celltype", y="dpt", hue="group",
                order=CT_ORDER, palette=GRP_COLORS, fliersize=0, ax=ax)
    for i, ct in enumerate(CT_ORDER):
        sub = dpt2[dpt2["celltype"] == ct]
        piv = sub.groupby(["Patient", "group"])["dpt"].median().unstack()
        for _, r in piv.dropna().iterrows():
            ax.plot([i - 0.2, i + 0.2], [r["Low"], r["High"]],
                    color="#333333", lw=1.3, zorder=5)
        for xoff, g in [(-0.2, "Low"), (0.2, "High")]:
            vals = piv[g].dropna()
            ax.scatter([i + xoff] * len(vals), vals, s=65,
                       facecolor=GRP_COLORS[g], edgecolor="black", zorder=6)
        p = tab.loc[tab["celltype"] == ct, "p_paired_wilcoxon"]
        if len(p):
            ax.text(i, sub["dpt"].max() + 0.02, f"paired p={p.values[0]:.2f}",
                    ha="center", fontsize=12)
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[:2], ["Low", "High"], frameon=False, fontsize=11,
              loc="upper left")
    ax.set_xlabel(""); ax.set_ylabel("DPT", fontsize=12)
    ax.set_title("Terminal maturation deficit in the High group "
                 "(cells: boxes; patients: paired lines)", fontsize=13)
    ax.tick_params(labelsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "f3c_dpt_paired_box.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)
    print("  f3c_dpt_paired_box.png")

    # ---- 3D: DPT 十分箱组成堆叠（扁版） ----
    dpt_bin = dpt2.copy()
    dpt_bin["bin"] = pd.qcut(dpt_bin["dpt"], 10, labels=False)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), sharey=True)
    for ax, grp in zip(axes, ["Low", "High"]):
        sub = dpt_bin[dpt_bin["group"] == grp]
        comp = (sub.groupby("bin")["celltype"].value_counts(normalize=True)
                .unstack().reindex(columns=CT_ORDER).fillna(0))
        bottom = np.zeros(len(comp))
        for ct in CT_ORDER:
            ax.bar(comp.index, comp[ct], bottom=bottom, color=CT_COLORS[ct],
                   width=0.9, label=ct if grp == "Low" else None)
            bottom += comp[ct].values
        ax.set_title(f"{grp} (n={len(sub)})", fontsize=13)
        ax.set_xlabel("DPT bin (early → late)", fontsize=11)
        ax.tick_params(labelsize=11)
    axes[0].set_ylabel("Proportion", fontsize=12)
    axes[0].legend(frameon=False, fontsize=10, loc="upper left")
    fig.suptitle("CD8 subset composition along differentiation (DPT)", fontsize=13)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "f3d_dpt_composition.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)
    print("  f3d_dpt_composition.png")

    # ---- 3E: 横版热图（sharex，基因名只在底部出现一次） ----
    arr_path = os.path.join(OUT, "s5_arrested_genes.csv")
    lock_path = os.path.join(OUT, "s5_locked_genes.csv")
    if not (os.path.exists(arr_path) and os.path.exists(lock_path)):
        print("  （S5 未跑，跳过 3E 热图）")
        return

    def plot_f3e_horizontal(a, out_name="f3e_maturity_heatmap_horizontal.png"):
        """横版 maturity 热图（逐细胞，细胞按 DPT 排序）。"""
        arr_genes = pd.read_csv(arr_path)["gene"].tolist()
        lock_all = [g for g in pd.read_csv(lock_path)["gene"].tolist()
                    if g not in set(arr_genes)]
        lock_genes = lock_all[:30]   # locked 按 mean_diff 降序存储，取前 30
        plot_genes = [g for g in arr_genes + lock_genes if g in a.var_names]
        n_arr = len([g for g in arr_genes if g in a.var_names])
        n = len(plot_genes)
        print(f"  3E 横版热图: arrested {n_arr}, top locked {n - n_arr}, total {n}")

        keep = (a.obs["celltype"] != "Naive").values & ~a.obs["dpt"].isna().values
        expr = pd.DataFrame(a.X[keep], index=a.obs_names[keep],
                            columns=a.var_names)
        meta2 = a.obs[["group", "dpt"]][keep]
        m_low = (meta2["group"] == "Low").values
        mu = expr.loc[m_low, plot_genes].mean()
        sd = expr.loc[m_low, plot_genes].std() + 1e-9
        z = (expr[plot_genes] - mu) / sd
        low_cells = meta2[m_low].sort_values("dpt").index
        high_cells = meta2[~m_low].sort_values("dpt").index

        fig, axes = plt.subplots(
            2, 1, figsize=(max(0.34 * n + 2, 10), 8), sharex=True,
            gridspec_kw={"height_ratios": [len(low_cells), len(high_cells)],
                         "hspace": 0.06})
        for ax, cells, ttl in [(axes[0], low_cells, "Low"),
                               (axes[1], high_cells, "High")]:
            mat = np.clip(z.loc[cells, plot_genes].values, -2, 2)
            im = ax.imshow(mat, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
            ax.set_ylabel(f"{ttl}\n({len(cells)} cells)", rotation=0,
                          labelpad=55, va="center", fontsize=13)
            ax.set_yticks([])
            ax.axvline(n_arr - 0.5, color="black", lw=1.5)
            ax.set_xticks(range(n))
            ax.tick_params(labelsize=10)
            ax.label_outer()          # 顶部 panel 不显示 x 标签
        ax_high = axes[1]
        ax_high.set_xticklabels(plot_genes, rotation=90, fontsize=10.5)
        for lab, g in zip(ax_high.get_xticklabels(), plot_genes):
            lab.set_color("#C44E52" if g in set(arr_genes) else "#4C72B0")
        cb = fig.colorbar(im, ax=axes, shrink=0.5, pad=0.01)
        cb.set_label("Expression (Low-group z-scale)", fontsize=11)
        fig.suptitle("Maturity-arrested (red, n=%d) and top-30 High-locked "
                     "(blue) genes along DPT" % n_arr, fontsize=13, y=0.98)
        fig.savefig(os.path.join(OUT, out_name), dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(" ", out_name)

    plot_f3e_horizontal(a)
    print("S6 完成")


# ------------------------------------------------------------------ main
STEPS = {"S0": s0, "S1": s1, "S2": s2, "S3": s3, "S4": s4, "S5": s5, "S6": s6}

if __name__ == "__main__":
    todo = [s.upper() for s in sys.argv[1:]] or ["S0"]
    if todo == ["SCFATES"]:
        todo = ["S0", "S1", "S2", "S3", "S4", "S5", "S6"]
    for s in todo:
        if s not in STEPS:
            print(f"未知步骤 {s}，可用：{sorted(STEPS)} 或 SCFATES")
            continue
        STEPS[s]()