#!/usr/bin/env python3
# -*- coding: utf-8 -*-


import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc
import celloracle as co
from scipy import stats as _stats

plt.rcParams.update({
    "font.size": 14, "axes.titlesize": 16, "axes.labelsize": 14,
    "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12,
    "axes.titleweight": "bold",
})

BASE = "/Users/zhangwanying/PyCharmMiscProject/mycode"
OUTDIR = os.path.join(BASE, "results/revision/pyscenic")
OUT = os.path.join(OUTDIR, "celloracle_revision")
os.makedirs(OUT, exist_ok=True)
META = "/Users/zhangwanying/Desktop/humanlung/revision_qc/CD8_meta.csv"
S1H5AD = os.path.join(BASE, "results/revision/s1_adata_scfates.h5ad")

RUN_SHUFFLE = "--no-shuffle" not in sys.argv

CT_ORDER = ["Naive", "Tem_1", "Tem_2", "TEMRA_like", "Trm"]
CT_COLORS = {"Naive": "#66C2A5", "TEMRA_like": "#FC8D62", "Tem_1": "#8DA0CB",
             "Tem_2": "#E78AC3", "Trm": "#A6D854"}
TEMRA_LABEL = "TEMRA_like"
CORE = ["STAT1", "EOMES", "BACH1", "PPARG"]   # 四路维恩交集候选
SEED = 42

# IFN/候选排除清单（随机 TF 对照不许抽到候选或干扰素模块成员）
EXCLUDE_TFS = {"STAT1", "STAT2", "STAT3", "STAT4", "STAT5A", "STAT5B",
               "STAT6", "IRF1", "IRF2", "IRF3", "IRF4", "IRF5", "IRF6",
               "IRF7", "IRF8", "IRF9", "EOMES", "TBX21", "NFATC2",
               "SATB1", "NFKB1", "NFKB2", "RELA", "RELB", "JUN", "JUNB",
               "FOS", "FOSL2", "CEBPA", "CEBPB",
               "BACH1", "PPARG"}

summary_rows = []          # 每条件每亚群一行
patient_rows = []          # 患者级 Tem_1 PS


# ------------------------------------------------------------------ 工具
def build_adata():
    ex = pd.read_csv(os.path.join(OUTDIR, "filtered_expression.csv"),
                     index_col=0)
    adata = sc.AnnData(ex.astype(np.float32))
    md = pd.read_csv(META, index_col=0)
    md.index = md.index.astype(str)
    obs = md.loc[adata.obs_names, ["celltype", "group", "sample", "Patient"]]
    obs = obs.rename(columns={"celltype": "annotation"})
    adata.obs = obs
    adata.obsm["X_umap"] = md.loc[adata.obs_names, ["UMAP_1", "UMAP_2"]].values
    print("adata:", adata.shape, "(revision QC 数据)")
    return adata


def build_base_grn():
    reg = pd.read_csv(os.path.join(OUTDIR, "regulons.csv"))
    reg["TF"] = reg["regulon"].str.replace(r"\(\+\)$", "", regex=True)
    tf_mat = pd.crosstab(reg["target_gene"], reg["TF"]).clip(upper=1)
    tf_mat = tf_mat.astype(int).reset_index()
    tf_mat = tf_mat.rename(columns={"target_gene": "gene_short_name"})
    tf_mat.insert(1, "peak_id", ["p" + str(i) for i in range(len(tf_mat))])
    print("base GRN:", tf_mat.shape[1] - 2, "TFs x", len(tf_mat), "targets")
    return tf_mat


def make_oracle(adata, tf_mat):
    oracle = co.Oracle()
    oracle.import_anndata_as_raw_count(adata=adata,
                                       cluster_column_name="annotation",
                                       embedding_name="X_umap")
    oracle.import_TF_data(TF_info_matrix=tf_mat)
    oracle.perform_PCA()
    oracle.knn_imputation(n_pca_dims=30, k=25, balanced=True,
                          b_sight=30, b_maxl=15, n_jobs=4)
    return oracle


def get_or_fit_links(oracle, links_path):
    if os.path.exists(links_path):
        links = co.load_hdf5(file_path=links_path)
        print("links loaded:", links_path)
    else:
        links = oracle.get_links(cluster_name_for_GRN_unit="annotation",
                                 alpha=10)
        links.filter_links(p=0.001, weight="coef_abs", threshold_number=2000)
        links.to_hdf5(file_path=links_path)
        print("links fitted and saved:", links_path)
    oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
    oracle.fit_GRN_for_simulation(alpha=10, GRN_unit="cluster")
    return oracle


def compute_ps(oracle):
    delta = np.asarray(oracle.delta_embedding)
    emb = np.asarray(oracle.embedding)
    ann = oracle.adata.obs["annotation"].values
    temra_center = emb[ann == TEMRA_LABEL].mean(axis=0)
    direction = temra_center[None, :] - emb
    unit = direction / (np.linalg.norm(direction, axis=1, keepdims=True) + 1e-9)
    ps = (delta * unit).sum(axis=1)
    return ps, delta, emb, ann, temra_center


def perm_p(delta, unit, mask, obs, n_perm=1000, seed=SEED):
    """旋转置换：把 mask 内位移向量随机旋转，重算 PS 均值的经验 p。"""
    rng = np.random.default_rng(seed)
    d, u = delta[mask], unit[mask]
    perm = np.empty(n_perm)
    for i in range(n_perm):
        ang = rng.uniform(0, 2 * np.pi, size=mask.sum())
        rot = np.column_stack(
            [d[:, 0] * np.cos(ang) - d[:, 1] * np.sin(ang),
             d[:, 0] * np.sin(ang) + d[:, 1] * np.cos(ang)])
        perm[i] = (rot * u).sum(axis=1).mean()
    return float((perm >= obs).mean() if obs >= 0 else (perm <= obs).mean())


def run_condition(oracle, tag, cond, kind="core", make_figs=True):
    print(f"\n===== {tag} ({kind}) =====")
    oracle.simulate_shift(perturb_condition=cond, n_propagation=3)
    oracle.estimate_transition_prob(n_neighbors=200, knn_random=True,
                                    sampled_fraction=1)
    oracle.calculate_embedding_shift(sigma_corr=0.05)

    ps, delta, emb, ann, temra_center = compute_ps(oracle)
    obs_df = oracle.adata.obs
    ps_df = pd.DataFrame({"barcode": oracle.adata.obs_names,
                          "annotation": ann,
                          "group": obs_df["group"].values,
                          "sample": obs_df["sample"].values,
                          "Patient": obs_df["Patient"].astype(str).values,
                          "PS": ps})
    ps_df.to_csv(os.path.join(OUT, f"{tag}_PS_per_cell.csv"), index=False)

    # 每亚群均值 + 置换 p（全部 5 个亚群，回应 "Naive 朝 TEMRA 移动"）
    for ct in CT_ORDER:
        m = ann == ct
        if m.sum() < 50:
            continue
        mean_ps = float(ps[m].mean())
        p = perm_p(delta, compute_unit(emb, ann, temra_center), m, mean_ps)
        summary_rows.append({"condition": tag, "kind": kind,
                             "subset": ct, "n_cells": int(m.sum()),
                             "mean_PS": round(mean_ps, 6),
                             "perm_p": round(p, 4)})
        if ct == "Tem_1":
            print(f"  Tem_1 mean PS = {mean_ps:.4f}, perm p = {p:.3f}")
            # 患者级聚合（每患者 Tem_1 均值，High/Low 分开）
            sub = ps_df[m]
            for (pat, grp), g in sub.groupby(["Patient", "group"]):
                patient_rows.append({"condition": tag, "kind": kind,
                                     "Patient": pat, "group": grp,
                                     "n_cells": len(g),
                                     "Tem_1_mean_PS": round(g["PS"].mean(), 6)})

    # 基因位移导出（同原分析，供 Fig 5I 类图表使用）
    try:
        X_sim = np.asarray(oracle.adata.layers["simulated_count"])
        X_orig = np.asarray(oracle.adata.X)
        if X_sim.shape != X_orig.shape:
            X_sim = X_sim.T
        shift = pd.DataFrame(X_sim - X_orig,
                             index=oracle.adata.obs_names,
                             columns=oracle.adata.var_names)
        m_tem = obs_df["annotation"].isin(["Tem_1", "Tem_2"])
        shift.loc[m_tem.index[m_tem]].mean(axis=0).sort_values().to_csv(
            os.path.join(OUT, f"{tag}_gene_shift_Tem.csv"),
            header=["mean_shift"])
    except KeyError:
        print("  WARNING: simulated_count layer missing; shift skipped")

    if make_figs:
        plot_vector_field(tag, ps, delta, emb, ann, temra_center)
        plot_ps_box(tag, ps_df)
    return ps_df


def compute_unit(emb, ann, temra_center):
    direction = temra_center[None, :] - emb
    return direction / (np.linalg.norm(direction, axis=1, keepdims=True) + 1e-9)


def plot_vector_field(tag, ps, delta, emb, ann, temra_center):
    n_grid = 40
    x_min, x_max = emb[:, 0].min(), emb[:, 0].max()
    y_min, y_max = emb[:, 1].min(), emb[:, 1].max()
    tx = np.linspace(x_min, x_max, n_grid)
    ty = np.linspace(y_min, y_max, n_grid)
    ix = np.clip(np.digitize(emb[:, 0], tx) - 1, 0, n_grid - 1)
    iy = np.clip(np.digitize(emb[:, 1], ty) - 1, 0, n_grid - 1)
    flat = iy * n_grid + ix
    cnt = np.bincount(flat, minlength=n_grid * n_grid).reshape(n_grid, n_grid)
    dsum = np.zeros((n_grid * n_grid, 2))
    dsum[:, 0] = np.bincount(flat, weights=delta[:, 0],
                             minlength=n_grid * n_grid)
    dsum[:, 1] = np.bincount(flat, weights=delta[:, 1],
                             minlength=n_grid * n_grid)
    dmean = dsum.reshape(n_grid, n_grid, 2) / np.maximum(cnt[..., None], 1)
    psum = np.bincount(flat, weights=ps,
                       minlength=n_grid * n_grid).reshape(n_grid, n_grid)
    pmean = psum / np.maximum(cnt, 1)
    GX, GY = np.meshgrid(tx, ty)
    mask = cnt >= 5
    ux, uy = dmean[..., 0][mask], dmean[..., 1][mask]
    norm = np.sqrt(ux ** 2 + uy ** 2) + 1e-12
    L = (x_max - x_min) / n_grid * 0.75
    ux, uy = ux / norm * L, uy / norm * L

    fig, axes = plt.subplots(1, 2, figsize=(14, 6.5))
    for ct in CT_ORDER:
        mm = ann == ct
        axes[0].scatter(emb[mm, 0], emb[mm, 1], s=4, color=CT_COLORS[ct],
                        alpha=0.6, label=ct)
    axes[0].quiver(GX[mask], GY[mask], ux, uy, color="black",
                   angles="xy", scale_units="xy", scale=1,
                   width=0.002, alpha=0.8)
    axes[0].legend(markerscale=4, frameon=False, fontsize=13)
    axes[0].set_title(f"{tag}: simulated shift")
    axes[1].scatter(emb[:, 0], emb[:, 1], s=3, c="lightgray")
    colors = np.where(pmean[mask] >= 0, "#C44E52", "#4C72B0")
    axes[1].quiver(GX[mask], GY[mask], ux, uy, color=colors,
                   angles="xy", scale_units="xy", scale=1,
                   width=0.003, alpha=0.85)
    axes[1].scatter(temra_center[0], temra_center[1], marker="*", s=350,
                    c="gold", edgecolor="black", label="TEMRA center", zorder=3)
    axes[1].legend(frameon=False, fontsize=13)
    axes[1].set_title(f"{tag}: red = toward TEMRA, blue = away")
    for ax in axes:
        ax.set_xticks([]); ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"10_celloracle_{tag}.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)


def plot_ps_box(tag, ps_df):
    fig, ax = plt.subplots(figsize=(8, 5))
    data = [ps_df.loc[ps_df["annotation"] == ct, "PS"] for ct in CT_ORDER]
    ax.boxplot(data, labels=CT_ORDER, showfliers=False)
    ax.axhline(0, color="gray", ls="--", lw=0.8)
    ax.set_ylabel("PS (shift toward TEMRA)", fontsize=14)
    ax.set_title(f"{tag}", fontsize=16)
    ax.tick_params(labelsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"10_celloracle_{tag}_PS.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)


# ---------------- Fig 6A 柱图 / Fig 6B 热图 ----------------
def plot_summary_bars(summ):
    """Fig 6A v2：8 个单扰动的 Tem_1/Tem_2 柱图，标注 PS + 置换 p。"""
    order = [f"{tag}_{g}" for g in CORE for tag in ("KO", "OE")]
    LABELS = [f"{g}\n{tag}" for g in CORE for tag in ("KO", "OE")]
    p_map = summ[(summ["kind"] == "core") & (summ["subset"] == "Tem_1")] \
        .set_index("condition")["perm_p"].to_dict()

    def p_txt(c):
        p = p_map.get(c, np.nan)
        return "P<0.001" if p <= 0.001 else f"P={p:.3f}"

    rows_data = {}
    for subset in ["Tem_1", "Tem_2"]:
        d = summ[(summ["kind"] == "core") & (summ["subset"] == subset)] \
            .set_index("condition")["mean_PS"]
        rows_data[subset] = [float(d.get(c, np.nan)) for c in order]

    colors = ["#E8A09A" if c.startswith("KO") else "#8DA0CB" for c in order]
    fig, axes = plt.subplots(2, 1, figsize=(13, 11), sharey=True)
    for ax, (subset, values) in zip(axes, rows_data.items()):
        bars = ax.bar(LABELS, values, color=colors, width=0.55,
                      edgecolor="black", linewidth=0.6)
        for b, v, c in zip(bars, values, order):
            ax.text(b.get_x() + b.get_width() / 2,
                    v + (0.008 if v >= 0 else -0.024),
                    f"{v:.3f}\n{p_txt(c)}", ha="center",
                    fontsize=13, fontweight="bold",
                    color="#C44E52" if v >= 0 else "#4C72B0")
        ax.axhline(0, color="black", lw=1)
        ax.set_ylabel(f"{subset}\nMean PS", fontsize=18, fontweight="bold")
        ax.tick_params(axis="x", labelsize=15)
        ax.set_ylim(-0.16, 0.16)
    axes[0].set_title("Single-perturbation effects on TEMRA-ward shift")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "11_PS_summary_singles.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)
    print("  11_PS_summary_singles.png")


def plot_subset_heatmap(summ):
    """Fig 6B：5 亚群 × 8 条件的 mean PS 注释热图。"""
    order = [f"{tag}_{g}" for g in CORE for tag in ("KO", "OE")]
    LABELS = [f"{g} {tag}" for g in CORE for tag in ("KO", "OE")]
    sub = summ[summ["kind"] == "core"]
    mat = pd.DataFrame(index=CT_ORDER, columns=order, dtype=float)
    for c in order:
        mat[c] = sub[sub["condition"] == c] \
            .set_index("subset")["mean_PS"].reindex(CT_ORDER)
    mat.columns = LABELS
    mat.to_csv(os.path.join(OUT, "PS_mean_by_subset_condition.csv"))

    vals = mat.values.astype(float)
    lim = float(np.nanpercentile(np.abs(vals), 99))
    fig, ax = plt.subplots(figsize=(12, 5.5))
    im = ax.imshow(vals, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    ax.set_xticks(range(len(LABELS)))
    ax.set_xticklabels(LABELS, fontsize=12)
    ax.set_yticks(range(len(CT_ORDER)))
    ax.set_yticklabels(CT_ORDER, fontsize=15)
    for i in range(vals.shape[0]):
        for j in range(vals.shape[1]):
            v = vals[i, j]
            if not np.isnan(v):
                ax.text(j, i, f"{v:.3f}", ha="center", va="center",
                        fontsize=11, fontweight="bold",
                        color="black" if abs(v) < 0.6 * lim else "white")
    cb = fig.colorbar(im, ax=ax, pad=0.015, shrink=0.9)
    cb.set_label("Mean PS toward TEMRA", fontsize=13)
    ax.set_title("Perturbation response across CD8 subsets (mean PS)")
    ax.add_patch(plt.Rectangle((-0.5, 1.5), len(LABELS), 1, fill=False,
                               edgecolor="black", lw=2.5))
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "11b_PS_subset_heatmap.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)
    print("  11b_PS_subset_heatmap.png")


# ----------------  per-cell 图 ----------------
def plot_ps_umap_grid():
    """12_PS_umap_grid.png：2 行(KO/OE) x 4 列(候选) 的 per-cell PS UMAP 网格。"""
    md = pd.read_csv(META, index_col=0)
    md.index = md.index.astype(str)
    conds = [f"{t}_{g}" for g in CORE for t in ("KO", "OE")]
    ps_map, lim = {}, 0.0
    for c in conds:
        d = pd.read_csv(os.path.join(OUT, f"{c}_PS_per_cell.csv"))
        d = d.set_index("barcode")
        ps_map[c] = d
        lim = max(lim, float(np.percentile(np.abs(d["PS"].values), 99)))
    lim *= 1.1
    fig, axes = plt.subplots(2, len(CORE), figsize=(4.2 * len(CORE), 9.5))
    im = None
    for j, g in enumerate(CORE):
        for i, t in enumerate(["KO", "OE"]):
            ax = axes[i, j]
            d = ps_map[f"{t}_{g}"]
            xy = md.loc[d.index, ["UMAP_1", "UMAP_2"]].values
            im = ax.scatter(xy[:, 0], xy[:, 1], c=d["PS"].values,
                            cmap="RdBu_r", vmin=-lim, vmax=lim, s=3,
                            linewidths=0)
            if i == 0:
                ax.set_title(g, fontsize=16, fontweight="bold")
            if j == 0:
                ax.set_ylabel("Knockout" if t == "KO" else "Overexpression",
                              fontsize=14)
            ax.set_xticks([]); ax.set_yticks([])
    cb = fig.colorbar(im, ax=axes, shrink=0.55, pad=0.01)
    cb.set_label("PS (shift toward TEMRA)", fontsize=12)
    fig.suptitle("Per-cell perturbation scores on UMAP", fontsize=16)
    fig.savefig(os.path.join(OUT, "12_PS_umap_grid.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)
    print("  12_PS_umap_grid.png")


def plot_gene_shift_grid(top_n=10):
    """13_gene_shift_grid.png：2 行 x 4 列的 Tem 细胞基因表达位移条形图。"""
    fig, axes = plt.subplots(2, len(CORE), figsize=(4.2 * len(CORE), 9.5))
    for j, g in enumerate(CORE):
        for i, t in enumerate(["KO", "OE"]):
            ax = axes[i, j]
            c = f"{t}_{g}"
            try:
                s = pd.read_csv(os.path.join(OUT, f"{c}_gene_shift_Tem.csv"),
                                index_col=0).iloc[:, 0]
            except FileNotFoundError:
                ax.axis("off")
                continue
            up = s.sort_values().head(top_n)          # 最负（下调）
            down = s.sort_values(ascending=False).head(top_n)  # 最正（上调）
            sel = pd.concat([up, down]).sort_values()
            colors = ["#4C72B0" if v < 0 else "#C44E52" for v in sel.values]
            ax.barh(range(len(sel)), sel.values, color=colors, height=0.7)
            ax.set_yticks(range(len(sel)))
            ax.set_yticklabels(sel.index, fontsize=6)
            ax.axvline(0, color="black", lw=0.8)
            if i == 0:
                ax.set_title(g, fontsize=16, fontweight="bold")
            if j == 0:
                ax.set_ylabel("Knockout" if t == "KO" else "Overexpression",
                              fontsize=14)
            ax.set_xlabel("Mean shift", fontsize=10)
    fig.suptitle("Simulated gene-expression shifts in Tem cells", fontsize=16)
    fig.savefig(os.path.join(OUT, "13_gene_shift_grid.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)
    print("  13_gene_shift_grid.png")


# ------------------------------------------------------------------ 主流程
def main():
    adata = build_adata()
    tf_mat = build_base_grn()

    # ---- 四候选两两靶基因重叠度（base GRN 层面；回应 "overlapping programs"） ----
    tfs_in_grn = [c for c in tf_mat.columns
                  if c not in ("gene_short_name", "peak_id")]
    ov_rows = []
    for i, a in enumerate(CORE):
        if a not in tfs_in_grn:
            print(f"[overlap] {a} 不在 base GRN 中，跳过")
            continue
        ta = set(tf_mat.loc[tf_mat[a] == 1, "gene_short_name"])
        for b in CORE[i + 1:]:
            if b not in tfs_in_grn:
                continue
            tb = set(tf_mat.loc[tf_mat[b] == 1, "gene_short_name"])
            ov_rows.append({"TF1": a, "TF2": b,
                            "n_shared": len(ta & tb),
                            "jaccard": round(len(ta & tb) /
                                             max(len(ta | tb), 1), 4)})
    ovd = pd.DataFrame(ov_rows)
    ovd.to_csv(os.path.join(OUT, "candidate_tf_overlap.csv"), index=False)
    print("\n[四候选两两靶基因重叠]：")
    print(ovd.to_string(index=False))

    # ---- 拟合核心网络（缓存复用） ----
    oracle = make_oracle(adata, tf_mat)
    oracle = get_or_fit_links(
        oracle, os.path.join(OUTDIR, "celloracle_links.celloracle.links"))

    oe_dict = {}
    for g in CORE:
        expr = np.asarray(oracle.adata[:, g].X).ravel()
        oe_dict[g] = float(np.percentile(expr, 95))

    # ---- 核心 8 单扰动（KO/OE × 四候选） ----
    for g in CORE:
        run_condition(oracle, f"KO_{g}", {g: 0.0}, kind="core")
        run_condition(oracle, f"OE_{g}", {g: oe_dict[g]}, kind="core")

    # ---- IRF7 无出边对照（未通过 cisTarget → base GRN 无 IRF7 边 → 预期零效应） ----
    try:
        expr = np.asarray(oracle.adata[:, "IRF7"].X).ravel()
        oe_irf7 = float(np.percentile(expr, 95)) if expr.max() > 0 else 0.0
        run_condition(oracle, "KO_IRF7", {"IRF7": 0.0}, kind="no_edge",
                      make_figs=False)
        run_condition(oracle, "OE_IRF7", {"IRF7": oe_irf7}, kind="no_edge",
                      make_figs=False)
    except Exception as e:
        print(f"IRF7 no-edge control skipped: {type(e).__name__} {e}")

    # ---- R1 随机 TF 对照：表达量最接近候选、剔除 IFN 家族 ----
    med = {t: float(np.median(np.asarray(oracle.adata[:, t].X).ravel()))
           for t in tfs_in_grn
           if t in oracle.adata.var_names and t not in EXCLUDE_TFS}
    cand_med = np.median([np.median(np.asarray(oracle.adata[:, g].X).ravel())
                          for g in CORE])
    rand_tfs = sorted(med, key=lambda t: abs(med[t] - cand_med))[:3]
    print(f"\n[NegCtrl R1] 随机 TF: {rand_tfs} "
          f"(候选中位表达 {cand_med:.3f})")
    pd.Series(rand_tfs, name="random_TF").to_csv(
        os.path.join(OUT, "random_tfs.csv"), index=False)
    for t in rand_tfs:
        expr = np.asarray(oracle.adata[:, t].X).ravel()
        run_condition(oracle, f"KO_RND_{t}", {t: 0.0}, kind="random_TF",
                      make_figs=False)
        run_condition(oracle, f"OE_RND_{t}",
                      {t: float(np.percentile(expr, 95))},
                      kind="random_TF", make_figs=False)

    # ---- R2 打乱 GRN 对照（保持各 TF 出度，重排靶基因；重拟合） ----
    if RUN_SHUFFLE:
        rng = np.random.default_rng(7)
        tf_sh = tf_mat.copy()
        genes = tf_sh["gene_short_name"].values
        for t in [c for c in tf_sh.columns
                  if c not in ("gene_short_name", "peak_id")]:
            idx = np.where(tf_sh[t].values == 1)[0]
            if len(idx) == 0:
                continue
            new_idx = rng.choice(len(genes), size=len(idx), replace=False)
            col = np.zeros(len(genes), dtype=int)
            col[new_idx] = 1
            tf_sh[t] = col
        oracle_sh = make_oracle(adata, tf_sh)
        oracle_sh = get_or_fit_links(
            oracle_sh,
            os.path.join(OUTDIR, "celloracle_links_shuffled.celloracle.links"))
        for g in CORE:
            run_condition(oracle_sh, f"KO_SHUF_{g}", {g: 0.0},
                          kind="shuffled_GRN", make_figs=False)
            run_condition(oracle_sh, f"OE_SHUF_{g}", {g: oe_dict[g]},
                          kind="shuffled_GRN", make_figs=False)

    # ---- Concern 5.4：EOMES AUC vs 靶基因表达沿 DPT 解耦 ----
    try:
        a1 = sc.read_h5ad(S1H5AD)
        common = a1.obs_names.intersection(adata.obs_names)
        dpt = a1.obs.loc[common, "dpt"]
        grp = adata.obs.loc[common, "group"]
        eomes_targets = set(reg.loc[reg["TF"] == "EOMES", "target_gene"]) & \
            set(adata.var_names)
        auc_all = pd.read_csv(os.path.join(OUTDIR, "auc_mtx.csv"),
                              index_col=0)
        dec = []
        for gname in ["Low", "High"]:
            m = (grp == gname).values & ~dpt.isna().values
            if m.sum() < 100:
                continue
            d = dpt[m]
            auc_e = auc_all.loc[common[m], "EOMES(+)"].values \
                if "EOMES(+)" in auc_all.columns else None
            tgt_expr = np.asarray(
                adata[common[m], list(eomes_targets)].X.mean(axis=1)).ravel()
            if auc_e is not None:
                dec.append({"group": gname, "metric": "EOMES_AUC_vs_DPT",
                            "spearman_r": round(_stats.spearmanr(d, auc_e)[0], 4),
                            "p": round(_stats.spearmanr(d, auc_e)[1], 6)})
            dec.append({"group": gname,
                        "metric": "EOMES_target_expr_vs_DPT",
                        "spearman_r": round(_stats.spearmanr(d, tgt_expr)[0], 4),
                        "p": round(_stats.spearmanr(d, tgt_expr)[1], 6)})
        pd.DataFrame(dec).to_csv(os.path.join(OUT, "eomes_decoupling.csv"),
                                 index=False)
        print("\n[Concern 5.4] EOMES decoupling:")
        print(pd.DataFrame(dec).to_string(index=False))
    except Exception as e:
        print(f"eomes decoupling skipped: {type(e).__name__} {e}")

    # ---- 汇总 ----
    summ = pd.DataFrame(summary_rows)
    summ.to_csv(os.path.join(OUT, "revision_singles_summary.csv"),
                index=False)
    pd.DataFrame(patient_rows).to_csv(
        os.path.join(OUT, "revision_singles_PS_by_patient.csv"), index=False)

    plot_summary_bars(summ)
    plot_subset_heatmap(summ)

    try:
        plot_ps_umap_grid()
        plot_gene_shift_grid()
    except Exception as e:
        print(f"grid plots skipped: {type(e).__name__} {e}")

    # 阴性对照总览图（Tem_1 特写 + 全亚群 5 面板），含 ±0.012 特异性阈值线
    KIND_COLORS = {"core": "#C0392B", "no_edge": "#8E44AD",
                   "random_TF": "#7F8C8D", "shuffled_GRN": "#BDC3C7"}
    cond_order = ([f"{t}_{g}" for g in CORE for t in ("KO", "OE")]
                  + ["KO_IRF7", "OE_IRF7"]
                  + [f"{t}_RND_{x}" for x in rand_tfs for t in ("KO", "OE")])
    if RUN_SHUFFLE:
        cond_order += [f"{t}_SHUF_{g}" for g in CORE for t in ("KO", "OE")]
    ck = summ.drop_duplicates("condition").set_index("condition")["kind"]

    def _cond_color(c):
        return KIND_COLORS.get(ck.get(c, ""), "#CCCCCC")

    def _short(c):
        return (c.replace("KO_RND_", "RND KO\n").replace("OE_RND_", "RND OE\n")
                 .replace("_SHUF_", " SHUF\n").replace("_", "\n"))

    # --- Tem_1 特写 ---
    t1 = summ[summ["subset"] == "Tem_1"].set_index("condition")["mean_PS"] \
        .reindex(cond_order)
    fig, ax = plt.subplots(figsize=(max(10, 0.5 * len(cond_order)), 5.5))
    ax.bar(range(len(cond_order)), t1.values,
           color=[_cond_color(c) for c in cond_order],
           edgecolor="black", lw=0.6)
    ax.axhline(0, color="black", lw=1)
    for thr in (0.012, -0.012):
        ax.axhline(thr, color="#C0392B", ls=":", lw=1)
    ax.text(len(cond_order) - 0.5, 0.016,
            "specificity threshold (10x max |random TF|)",
            fontsize=8, color="#C0392B", ha="right")
    ax.set_ylabel("Tem_1 mean PS (toward TEMRA)", fontsize=13)
    ax.set_title("Candidate perturbations vs negative controls (Tem_1)",
                 fontsize=15)
    ax.set_xticks(range(len(cond_order)))
    ax.set_xticklabels([_short(c) for c in cond_order], rotation=0, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "neg_controls_summary_tem1.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)

    # --- 全亚群 5 面板 ---
    fig, axes = plt.subplots(5, 1, figsize=(max(12, 0.5 * len(cond_order)), 15),
                             sharey=True)
    for ax, ct in zip(axes, CT_ORDER):
        d = summ[summ["subset"] == ct].set_index("condition")["mean_PS"] \
            .reindex(cond_order)
        ax.bar(range(len(cond_order)), d.values,
               color=[_cond_color(c) for c in cond_order],
               edgecolor="black", lw=0.6)
        ax.axhline(0, color="black", lw=0.8)
        for thr in (0.012, -0.012):
            ax.axhline(thr, color="#C0392B", ls=":", lw=0.8)
        ax.set_ylabel(f"{ct}\nmean PS", fontsize=11)
        ax.set_xticks(range(len(cond_order)))
        if ct == CT_ORDER[-1]:
            ax.set_xticklabels([_short(c) for c in cond_order],
                               rotation=0, fontsize=8)
        else:
            ax.set_xticklabels([])
    axes[0].set_title(
        "Candidate perturbations vs negative controls (all subsets)",
        fontsize=15)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "neg_controls_summary.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)

    print("\nsaved: revision_singles_summary.csv / "
          "revision_singles_PS_by_patient.csv / neg_controls_summary.png")
    print(summ[summ["subset"] == "Tem_1"]
               [["condition", "kind", "mean_PS", "perm_p"]]
               .round(4).to_string(index=False))
    print("\nALL DONE.")


if __name__ == "__main__":
    main()
