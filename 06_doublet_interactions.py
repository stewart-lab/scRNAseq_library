#!/usr/bin/env python3
"""
06 -- cell-type pairing in human+pig doublets: do some human / pig cell-type
pairs end up in the same droplet more often than random co-encapsulation
predicts?  (Idea after CIcADA, Schiebout et al. 2023, Bioinformatics Advances
vbad120, and PIC-seq / Neighbor-seq; adapted to a two-species library.)

Why a chimera makes this easier than in those papers
----------------------------------------------------
In a one-species library a doublet's two cells must be guessed from a blended
expression profile.  Here every gene is either GRCh38_ or Sscrofa11_, so a
human+pig doublet splits exactly into its human half and its pig half.  Each
half is then annotated on its own against that species' singletons.

Steps (each is labelled STEP n in the code)
-------------------------------------------
 1  Load 03's calls: barcodes called "doublet" (impure AND ~2 cells' worth of
    UMIs) are the doublets; purity-called human / pig cells are the singletons
    (reporter overrides and nuclear doublets left out).
 2  Read their counts from the combined-reference matrix (the same matrix 03
    used), and split every barcode into its human-gene and pig-gene halves.
 3  Cell-type labels for the singletons: from --human-labels / --pig-labels
    (e.g. Seurat clusters of the mapped2humanonly / mapped2pigonly runs), or,
    if a file is not given, by Leiden clustering of that species' singletons.
 4  Build a reference per species from the labelled singletons (normalise,
    log, highly variable genes, scale, PCA) and annotate each doublet half by
    k-nearest-neighbour vote in that PCA space.  Halves whose vote is weaker
    than --min-conf are "uncertain" and left out of the tests.
 5  Null model by simulation: pair random human and random pig singletons,
    sum their counts (an artificial doublet), push them through 03's own
    rules (min UMI, purity cuts, doublet UMI cut) and through the same
    annotation as the real doublets.  This captures (a) cell-type
    frequencies, (b) which pairs 03 can detect at all -- a doublet whose
    smaller cell has < 10-20% of the UMIs is called a singleton, so small
    cells paired with big ones are under-detected -- and (c) annotation
    errors.  The detected simulated pairs give the expected pair table.
 6  Tests per human-type x pig-type pair:
      vs random   O vs E_random (binomial, BH).  "More pairs than random
                  co-encapsulation"; includes types that are generally
                  over-represented in doublets (sticky / clumping cells).
      specific    O vs E_cond (binomial, BH).  E_cond = the simulated table
                  rescaled (iterative proportional fitting) to the OBSERVED
                  row and column totals, so each type's overall doublet
                  propensity is factored out.  "This human type pairs with
                  THIS pig type more than its partners in general."
    plus per-type marginals (each human / pig type in doublets vs random) and
    a global goodness-of-fit test (Monte Carlo).
 7  Write tables, plots and h5ad files of singletons + doublet halves (for a
    later contact-gene DE: doublet half vs singletons of the same type).

Caveats
-------
* Cells that stay attached through dissociation show adjacency / adhesion,
  not necessarily signalling.  Dying or sticky cells also clump: check
  enriched pairs for stress / low-quality markers.
* About 175 doublets: only strong enrichments are detectable.  Merge
  fine clusters into broader cell types (labels file) for more power.
* Real doublets hold fewer UMIs than the sum of two singletons (two cells
  share one bead's capture; ~17% less in ChimeraTLS), and simulated ones
  carry two droplets' ambient RNA instead of one.  Simulated counts are
  therefore binomially thinned to the observed doublets' median UMI total
  (--sim-scale auto).  Compare the panels in qc_observed_vs_simulated.png.
* Singleton labels from Seurat cover only cells that passed its QC
  (scDblFinder-removed pig-pig doublets drop out too); doublet halves are
  not QC-filtered.
* Labels come from the single-species runs but expression is read from the
  combined matrix for both references and halves, so they are counted the
  same way.

Label files: CSV/TSV, a barcode column and a label column (default: first two
columns, or --barcode-col / --label-col).  Barcodes are matched on their
longest ACGTN run, so Seurat names like "SAMPLE_AAAC...-1" are fine.  From R:
  write.csv(data.frame(barcode = colnames(obj), label = obj$seurat_clusters),
            "human_clusters.csv", row.names = FALSE)

usage
-----
  python3 06_doublet_interactions.py \
      --solo-dir   .../ChimeraTLS_20H80P_3pext/Solo.out/GeneFull_Ex50pAS/raw \
      --assignment-dir .../ChimeraTLS_20H80P_3pext/classified_cells_<...> \
      [--human-labels human_clusters.csv] [--pig-labels pig_clusters.csv] \
      --outdir .../ChimeraTLS_20H80P_3pext/doublet_interactions
"""
import argparse, gzip, json, os, re, sys
import numpy as np
import pandas as pd
from scipy import sparse, stats


# =============================================================== helpers
def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def _find(d, stem):
    for c in (f"{stem}.gz", stem):
        p = os.path.join(d, c)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(f"{stem}[.gz] not found in {d}")


def norm_bc(b):
    """Reduce a cell name to its barcode: the longest run of ACGTN (>= 8)."""
    runs = re.findall(r"[ACGTN]{8,}", str(b))
    return max(runs, key=len) if runs else str(b)


def bh(p):
    """Benjamini-Hochberg q-values; NaN-aware."""
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.any():
        pv = p[ok]
        o = np.argsort(pv)
        r = pv[o] * len(pv) / np.arange(1, len(pv) + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        out = np.empty_like(pv)
        out[o] = np.minimum(r, 1)
        q[ok] = out
    return q


# ======================================================= STEP 2: counts
def read_cells(solo_dir, keep_cb, chunksize=5_000_000):
    """Read only the wanted barcodes' columns from a STARsolo raw matrix.

    The raw matrix has millions of barcodes (mostly empty droplets), so the
    .mtx file is streamed in chunks and only entries whose barcode is in
    keep_cb are kept.  Returns (cells x genes CSR, features, barcodes in row
    order)."""
    feats = pd.read_csv(_find(solo_dir, "features.tsv"), sep="\t", header=None,
                        usecols=[0, 1], names=["gene_id", "gene_name"])
    bcs = pd.read_csv(_find(solo_dir, "barcodes.tsv"), sep="\t", header=None)[0].values
    # row index of each raw-matrix barcode in the output, or -1 if not wanted
    want = pd.Index(keep_cb)
    pos = want.get_indexer(bcs)
    if (pos >= 0).sum() != len(want):
        sys.exit(f"{len(want) - (pos >= 0).sum()} called barcodes are missing from "
                 f"{solo_dir}/barcodes.tsv -- is this the matrix 03 was run on?")
    mtx = _find(solo_dir, "matrix.mtx")
    n_head = 0  # comment lines + the dimension line, all skipped below
    with _open(mtx) as fh:
        for line in fh:
            n_head += 1
            if not line.startswith("%"):
                ngene, nbc, _ = (int(x) for x in line.split())
                break
    if ngene != len(feats) or nbc != len(bcs):
        sys.exit("matrix header does not match features/barcodes length")
    rows, cols, vals = [], [], []
    for ch in pd.read_csv(mtx, sep=r"\s+", skiprows=n_head, header=None,
                          names=["g", "c", "v"], dtype=np.int64,
                          chunksize=chunksize, engine="c"):
        r = pos[ch["c"].values - 1]          # output row of each entry's barcode
        sel = r >= 0                          # keep wanted barcodes only
        rows.append(r[sel].astype(np.int32))
        cols.append((ch["g"].values[sel] - 1).astype(np.int32))
        vals.append(ch["v"].values[sel].astype(np.float32))
    X = sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(len(want), ngene))
    X.sum_duplicates()
    return X, feats, np.asarray(want)


# ======================================================= STEP 3: labels
def load_labels(path, bc_col, label_col, bc_filter):
    """Barcode -> label from a CSV/TSV (e.g. exported Seurat clusters)."""
    t = pd.read_csv(path, sep=None, engine="python")
    b = bc_col if bc_col else t.columns[0]
    c = label_col if (label_col and label_col in t.columns) else t.columns[1]
    if b not in t.columns:
        sys.exit(f"{path}: barcode column '{b}' not found ({list(t.columns)})")
    t = t[[b, c]].rename(columns={b: "raw", c: "label"})
    if bc_filter:  # e.g. keep one sample's cells from a multi-sample object
        t = t[t["raw"].astype(str).str.contains(bc_filter, regex=True)]
    t["cb"] = t["raw"].map(norm_bc)
    t["label"] = t["label"].astype(str)
    dup = t["cb"].duplicated(keep=False)
    if dup.any():
        sys.stderr.write(f"warning: {path}: {dup.sum()} rows share a barcode after "
                         "normalisation (several samples/lanes? use --barcode-filter); dropped\n")
        t = t[~dup]
    return t.set_index("cb")["label"]


# ===================================================== STEP 4: reference
class SpeciesReference:
    """PCA space built from one species' labelled singletons, used to
    annotate query profiles (doublet halves, simulated halves) by kNN."""

    def __init__(self, X, n_hvg, n_pcs, seed):
        # X: singletons x this species' genes (raw UMI counts)
        import anndata as ad
        import scanpy as sc
        from sklearn.decomposition import PCA
        a = ad.AnnData(X.astype(np.float32).tocsr())
        # library-size normalise to 10,000 UMIs and log1p -- standard scRNA-seq
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
        # highly variable genes carry the cell-type signal; the rest is noise
        sc.pp.highly_variable_genes(a, n_top_genes=min(n_hvg, X.shape[1] - 1), flavor="seurat")
        self.hv = np.where(a.var["highly_variable"].values)[0]
        L = a.X[:, self.hv].toarray()
        # z-score each gene (mean/sd kept to scale queries identically), clip outliers
        self.mu = L.mean(0)
        self.sd = L.std(0) + 1e-8
        Z = np.clip((L - self.mu) / self.sd, -10, 10)
        self.pca = PCA(n_components=min(n_pcs, Z.shape[1] - 1), random_state=seed).fit(Z)
        self.emb = self.pca.transform(Z)      # singleton coordinates

    def project(self, Xq):
        """Put query counts (cells x this species' genes) into the same PCA
        space: same normalisation, genes, scaling and rotation."""
        Xq = sparse.csr_matrix(Xq, dtype=np.float32)
        tot = np.asarray(Xq.sum(1)).ravel()
        tot[tot == 0] = 1
        L = sparse.diags(1e4 / tot) @ Xq          # normalise to 10,000
        L = np.log1p(L[:, self.hv].toarray())     # log1p, HVGs only
        Z = np.clip((L - self.mu) / self.sd, -10, 10)
        return self.pca.transform(Z)

    def leiden(self, resolution, seed, k=15):
        """Cluster the singletons themselves (used when no label file).
        kNN graph in PCA space (scikit-learn) + Leiden (leidenalg) directly;
        scanpy's neighbors() is avoided because it imports umap/tensorflow,
        which can be broken in shared conda environments."""
        import igraph as ig
        import leidenalg
        from sklearn.neighbors import NearestNeighbors
        _, idx = NearestNeighbors(n_neighbors=k + 1).fit(self.emb).kneighbors(self.emb)
        # undirected edges cell -> each of its k neighbours (column 0 is itself)
        src = np.repeat(np.arange(len(idx)), k)
        edges = np.unique(np.sort(np.c_[src, idx[:, 1:].ravel()], axis=1), axis=0)
        g = ig.Graph(n=len(idx), edges=edges.tolist())
        part = leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition,
                                        resolution_parameter=resolution, seed=seed)
        return np.array([f"c{m}" for m in part.membership])


def knn_vote(ref_emb, ref_codes, q_emb, k, n_labels, exclude=None):
    """Label each query by majority vote of its k nearest singletons.

    exclude[i] = index of a singleton that must not vote for query i (a
    simulated doublet must not be annotated by the very cell it was built
    from -- that would make simulated annotation unrealistically accurate).
    Returns (winning label code, vote fraction = confidence)."""
    from sklearn.neighbors import NearestNeighbors
    nn = NearestNeighbors(n_neighbors=k + 1).fit(ref_emb)
    _, idx = nn.kneighbors(q_emb)                     # k+1 neighbours each
    if exclude is None:
        idx = idx[:, :k]                              # drop the spare
    else:
        out = np.empty((len(idx), k), dtype=idx.dtype)
        for i, row in enumerate(idx):
            row = row[row != exclude[i]]              # remove the source cell
            out[i] = row[:k]                          # (or the spare if absent)
        idx = out
    votes = np.zeros((len(idx), n_labels))
    np.add.at(votes, (np.repeat(np.arange(len(idx)), k), ref_codes[idx].ravel()), 1)
    return votes.argmax(1), votes.max(1) / k


# ================================================ STEP 6: test helpers
def ipf(seed_table, row_tot, col_tot, iters=200):
    """Iterative proportional fitting: rescale a table to given row and
    column totals while keeping its odds ratios (its pairing structure)."""
    T = seed_table.astype(float).copy()
    for _ in range(iters):
        rs = T.sum(1)
        T *= np.divide(row_tot, rs, out=np.zeros_like(rs), where=rs > 0)[:, None]
        cs = T.sum(0)
        T *= np.divide(col_tot, cs, out=np.zeros_like(cs), where=cs > 0)[None, :]
    return T


def gstat(O, E):
    """G (likelihood-ratio) statistic of observed vs expected counts."""
    m = O > 0
    return 2 * float((O[m] * np.log(O[m] / E[m])).sum())


def binom_tests(O, N, p):
    """One-sided binomial p-values for O out of N against probability p."""
    p_up = stats.binom.sf(O - 1, N, p)    # P(X >= O): more than expected
    p_dn = stats.binom.cdf(O, N, p)       # P(X <= O): fewer than expected
    return p_up, p_dn


# ================================================================ plots
def make_plots(outdir, pairs, marg, obs_d, sim_d, hlabs, plabs, fdr):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
                         "legend.fontsize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "figure.dpi": 300, "savefig.bbox": "tight"})

    # --- heatmaps: log2 observed/expected per pair, vs random and specific
    for tag, ecol, qu, qd, title in (
            ("random", "E_random", "q_up_random", "q_down_random",
             "Pairs vs random co-encapsulation"),
            ("specific", "E_cond", "q_up_specific", "q_down_specific",
             "Pair preference beyond each type's doublet rate")):
        O = pairs.pivot(index="human_label", columns="pig_label", values="O").loc[hlabs, plabs]
        E = pairs.pivot(index="human_label", columns="pig_label", values=ecol).loc[hlabs, plabs]
        Q = np.minimum(pairs.pivot(index="human_label", columns="pig_label", values=qu),
                       pairs.pivot(index="human_label", columns="pig_label", values=qd)
                       ).loc[hlabs, plabs]
        lr = np.log2((O + 0.5) / (E + 0.5)).values
        vmax = max(1.0, np.nanmax(np.abs(lr)))
        fig, ax = plt.subplots(figsize=(0.45 * len(plabs) + 2.2, 0.35 * len(hlabs) + 1.6))
        im = ax.imshow(lr, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
        for i in range(len(hlabs)):
            for j in range(len(plabs)):
                star = "*" if Q.values[i, j] < fdr else ""
                ax.text(j, i, f"{int(O.values[i, j])}{star}\n{E.values[i, j]:.1f}",
                        ha="center", va="center", fontsize=4.5,
                        color="white" if abs(lr[i, j]) > 0.6 * vmax else "black")
        ax.set_xticks(range(len(plabs)), plabs, rotation=90)
        ax.set_yticks(range(len(hlabs)), hlabs)
        ax.set_xlabel("pig cell type (pig half of doublet)")
        ax.set_ylabel("human cell type (human half)")
        ax.set_title(title)
        cb = fig.colorbar(im, ax=ax, shrink=0.7)
        cb.set_label("log2 (observed + 0.5) / (expected + 0.5)")
        fig.text(0.01, -0.08, f"cell text: observed count (* = BH q < {fdr}) / expected",
                 fontsize=6, color="0.35")
        fig.savefig(os.path.join(outdir, f"pair_enrichment_{tag}.png"))
        plt.close(fig)

    # --- marginals: is a cell type generally over/under-represented in doublets?
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 0.22 * max(len(hlabs), len(plabs)) + 1.4))
    for ax, sp, col in ((axes[0], "human", "#2166ac"), (axes[1], "pig", "#b2182b")):
        m = marg[marg["species"] == sp].iloc[::-1]
        lr = np.log2((m["O"] + 0.5) / (m["E_random"] + 0.5))
        sig = np.minimum(m["q_up"], m["q_down"]) < fdr
        ax.barh(m["label"].astype(str), lr, color=[col if s else "0.75" for s in sig])
        ax.axvline(0, lw=0.6, c="0.3")
        ax.set_xlabel("log2 observed / expected in doublets")
        ax.set_title(f"{sp} cell types (coloured: q < {fdr})")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "marginal_enrichment.png"))
    plt.close(fig)

    # --- QC: do detected simulated doublets look like the real ones?
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.8))
    b1 = np.linspace(np.log10(min(obs_d["total"].min(), sim_d["total"].min())),
                     np.log10(max(obs_d["total"].max(), sim_d["total"].max())), 40)
    b2 = np.linspace(0, 1, 41)
    for d, lab, c in ((sim_d, "simulated (detected)", "0.5"), (obs_d, "observed doublets", "#762a83")):
        w = np.full(len(d), 1 / max(len(d), 1))
        a1.hist(np.log10(d["total"]), bins=b1, weights=w, histtype="step", lw=1, color=c,
                label=f"{lab} (n={len(d)})")
        a2.hist(d["frac_human"], bins=b2, weights=w, histtype="step", lw=1, color=c)
    a1.set_xlabel("log10 UMIs per doublet"); a1.set_ylabel("fraction of doublets")
    a2.set_xlabel("fraction of UMIs that are human")
    a1.set_title("UMI totals"); a2.set_title("Species mix")
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    h, l = a1.get_legend_handles_labels()
    fig.legend(h, l, frameon=False, loc="lower center", ncol=2)
    fig.savefig(os.path.join(outdir, "qc_observed_vs_simulated.png"))
    plt.close(fig)


# ================================================================= main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--solo-dir", required=True,
                    help="combined-reference raw matrix 03 was run on (.../GeneFull_Ex50pAS/raw)")
    ap.add_argument("--assignment-dir", required=True,
                    help="03 output folder (species_assignment.csv.gz + summary.json)")
    ap.add_argument("--human-labels", default=None, help="barcode,label file for human cells")
    ap.add_argument("--pig-labels", default=None, help="barcode,label file for pig cells")
    ap.add_argument("--barcode-col", default=None, help="label files: barcode column (default 1st)")
    ap.add_argument("--label-col", default=None, help="label files: label column (default 2nd)")
    ap.add_argument("--barcode-filter", default=None,
                    help="regex: keep only label rows whose cell name matches")
    ap.add_argument("--human-prefix", default="GRCh38")
    ap.add_argument("--pig-prefix", default="Sscrofa11")
    ap.add_argument("--resolution", type=float, default=0.5,
                    help="Leiden resolution when a species has no label file")
    ap.add_argument("--n-hvg", type=int, default=2000)
    ap.add_argument("--n-pcs", type=int, default=30)
    ap.add_argument("--k", type=int, default=15, help="neighbours in the kNN vote")
    ap.add_argument("--min-conf", type=float, default=0.6,
                    help="min kNN vote fraction for a confident half label")
    ap.add_argument("--min-label-cells", type=int, default=10,
                    help="singleton labels with fewer cells are merged into 'other'")
    ap.add_argument("--n-sim", type=int, default=20000, help="simulated random doublets")
    ap.add_argument("--sim-scale", default="auto",
                    help="fraction of summed counts kept in simulated doublets (binomial "
                         "thinning); 'auto' matches the observed doublets' median UMIs; 1 = none")
    ap.add_argument("--n-mc", type=int, default=10000, help="Monte Carlo draws, global test")
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-h5ad", action="store_true", help="skip writing the h5ad files")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    log = lambda s: sys.stderr.write(s + "\n")

    # ------------------------------------------------------------ STEP 1
    # 03's per-barcode calls and the exact thresholds it used: the simulated
    # doublets in STEP 5 must be judged by the same rules as the real ones.
    asg = pd.read_csv(os.path.join(a.assignment_dir, "species_assignment.csv.gz"))
    s03 = json.load(open(os.path.join(a.assignment_dir, "summary.json")))
    if "doublet_min_umi" not in s03 or "doublet" not in set(asg["call"]):
        sys.exit("03 output has no 'doublet' calls -- re-run 03_classify_species.py "
                 "(the version with --doublet-min-umi)")
    min_umi, hp, pp, dcut = (s03["min_umi"], s03["human_purity"],
                             s03["pig_purity"], s03["doublet_min_umi"])
    # singletons: called by purity alone, not flipped by a reporter, not
    # nuclear doublets (call == human/pig already excludes nuclear doublets)
    sing_h = asg[(asg["call"] == "human") & ~asg["reporter_override"]]["cb"].values
    sing_p = asg[(asg["call"] == "pig") & ~asg["reporter_override"]]["cb"].values
    dbl = asg[asg["call"] == "doublet"]["cb"].values
    log(f"STEP 1  03 calls: {len(sing_h)} human, {len(sing_p)} pig singletons, "
        f"{len(dbl)} doublets (cuts: min_umi {min_umi}, human >= {hp}, "
        f"pig >= {pp}, doublet >= {dcut} UMIs)")

    # ------------------------------------------------------------ STEP 2
    # Read the counts of these barcodes only, then build gene masks that split
    # every profile into its human-gene half and pig-gene half.
    keep = np.concatenate([sing_h, sing_p, dbl])
    log(f"STEP 2  reading {len(keep)} barcodes from {a.solo_dir} (streams the whole matrix)")
    X, feats, rows = read_cells(a.solo_dir, keep)
    gid = feats["gene_id"].astype(str).values
    is_h = np.char.startswith(gid.astype(str), a.human_prefix + "_")
    is_p = np.char.startswith(gid.astype(str), a.pig_prefix + "_")
    row_of = pd.Series(np.arange(len(rows)), index=rows)
    XH_all = X[row_of[sing_h].values]   # human singletons, all genes
    XP_all = X[row_of[sing_p].values]   # pig singletons, all genes
    XD_all = X[row_of[dbl].values]      # doublets, all genes

    # ------------------------------------------------------------ STEP 3
    # Labels per species.  With a label file, singletons without a label
    # (filtered by Seurat QC) are dropped from the reference and from the
    # simulation.  Without one, the species' singletons are clustered here.
    refs, labels, keep_idx, label_source = {}, {}, {}, {}
    for sp, cbs, Xs, gm, lf in (("human", sing_h, XH_all, is_h, a.human_labels),
                                ("pig", sing_p, XP_all, is_p, a.pig_labels)):
        if lf:
            lab = load_labels(lf, a.barcode_col, a.label_col, a.barcode_filter)
            m = pd.Index(cbs).isin(lab.index)
            log(f"STEP 3  {sp}: {m.sum()}/{len(cbs)} singletons have a label in {lf}")
            if m.sum() < 50:
                sys.exit(f"{sp}: too few singletons matched the label file -- barcode format?")
            idx = np.where(m)[0]
            lv = lab.loc[cbs[idx]].values
            label_source[sp] = lf
        else:
            idx = np.arange(len(cbs))
            lv = None
            label_source[sp] = f"leiden (resolution {a.resolution}) on singletons"
        # ---------------------------------------------------- STEP 4 (build)
        # reference PCA from this species' genes of its labelled singletons
        ref = SpeciesReference(Xs[idx][:, gm], a.n_hvg, a.n_pcs, a.seed)
        if lv is None:
            lv = ref.leiden(a.resolution, a.seed)
            log(f"STEP 3  {sp}: no label file, Leiden gave {len(set(lv))} clusters")
        # tiny labels cannot be annotated reliably by a kNN vote: pool them
        vc = pd.Series(lv).value_counts()
        small = set(vc[vc < a.min_label_cells].index)
        if small:
            log(f"        {sp}: {len(small)} label(s) with < {a.min_label_cells} cells -> 'other'")
            lv = np.array(["other" if x in small else x for x in lv])
        refs[sp], labels[sp], keep_idx[sp] = ref, lv, idx

    # integer codes for the kNN vote
    names = {sp: np.array(sorted(set(labels[sp]), key=lambda x: (len(x), x))) for sp in labels}
    codes = {sp: pd.Index(names[sp]).get_indexer(labels[sp]) for sp in labels}

    def annotate(sp, Xq_all, exclude=None):
        """Annotate the sp-gene half of each query profile (STEP 4)."""
        gm = is_h if sp == "human" else is_p
        emb = refs[sp].project(Xq_all[:, gm])
        c, conf = knn_vote(refs[sp].emb, codes[sp], emb, a.k, len(names[sp]), exclude)
        lab = names[sp][c].astype(object)
        lab[conf < a.min_conf] = "uncertain"
        return lab, conf

    def species_totals(Xq_all):
        h = np.asarray(Xq_all[:, is_h].sum(1)).ravel()
        p = np.asarray(Xq_all[:, is_p].sum(1)).ravel()
        return h, p

    # ---------------------------------------------------- STEP 4 (annotate)
    # Real doublets: annotate the human half against human singletons and the
    # pig half against pig singletons.
    dh, dp = species_totals(XD_all)
    d_hl, d_hc = annotate("human", XD_all)
    d_pl, d_pc = annotate("pig", XD_all)
    obs = pd.DataFrame({"cb": dbl, "total": dh + dp, "human_umi": dh, "pig_umi": dp,
                        "frac_human": dh / (dh + dp),
                        "human_label": d_hl, "human_conf": d_hc.round(3),
                        "pig_label": d_pl, "pig_conf": d_pc.round(3)})
    obs["confident"] = (obs["human_label"] != "uncertain") & (obs["pig_label"] != "uncertain")
    log(f"STEP 4  doublets with both halves confidently labelled: "
        f"{obs['confident'].sum()}/{len(obs)}")

    # ------------------------------------------------------------ STEP 5
    # Random doublets: draw a labelled human and a labelled pig singleton,
    # add their full count vectors, and keep the pairs 03 would call
    # "doublet".  The halves are re-annotated without letting their source
    # cell vote.
    XHr = XH_all[keep_idx["human"]]       # rows aligned with the human reference
    XPr = XP_all[keep_idx["pig"]]
    hi = rng.integers(0, XHr.shape[0], a.n_sim)
    pj = rng.integers(0, XPr.shape[0], a.n_sim)
    XS = (XHr[hi] + XPr[pj]).tocsr()      # artificial doublets, all genes
    sh, sp_ = species_totals(XS)
    tot = sh + sp_
    # Real doublets capture less than the sum of two cells (two cells share
    # one bead's capture / RT; in ChimeraTLS ~17% less), and the simulated
    # ones also carry two droplets' ambient RNA.  Thin the simulated counts
    # binomially so their median UMI total matches the observed doublets'
    # (compared among simulated pairs that pass the purity cuts).
    if a.sim_scale == "auto":
        pur = (fh0 := sh / np.maximum(tot, 1)) < hp
        pur &= fh0 > 1 - pp
        scale = min(1.0, float(np.median(dh + dp) / np.median(tot[pur])))
    else:
        scale = float(a.sim_scale)
    if scale < 1:
        XS.data = rng.binomial(XS.data.astype(np.int64), scale).astype(np.float32)
        XS.eliminate_zeros()
        sh, sp_ = species_totals(XS)
        tot = sh + sp_
    log(f"STEP 5  simulated doublets thinned to {scale:.1%} of the summed counts")
    fh = sh / np.maximum(tot, 1)
    # 03's rules: enough UMIs, fails both purity cuts, >= doublet UMI cut
    det = (tot >= min_umi) & (fh < hp) & (fh > 1 - pp) & (tot >= dcut)
    log(f"STEP 5  {det.sum()}/{a.n_sim} random human+pig pairs pass 03's doublet rules "
        f"(detection {det.mean():.1%})")
    s_hl, _ = annotate("human", XS[det], exclude=hi[det])
    s_pl, _ = annotate("pig", XS[det], exclude=pj[det])
    sim = pd.DataFrame({"total": tot[det], "frac_human": fh[det],
                        "true_human_label": labels["human"][hi[det]],
                        "true_pig_label": labels["pig"][pj[det]],
                        "human_label": s_hl, "pig_label": s_pl})
    sim["confident"] = (sim["human_label"] != "uncertain") & (sim["pig_label"] != "uncertain")
    # how often the kNN gets a simulated half right = expected annotation accuracy
    acc_h = float((sim.loc[sim["human_label"] != "uncertain", "human_label"]
                   == sim.loc[sim["human_label"] != "uncertain", "true_human_label"]).mean())
    acc_p = float((sim.loc[sim["pig_label"] != "uncertain", "pig_label"]
                   == sim.loc[sim["pig_label"] != "uncertain", "true_pig_label"]).mean())
    log(f"        annotation accuracy on simulated halves: human {acc_h:.1%}, pig {acc_p:.1%}")

    # ------------------------------------------------------------ STEP 6
    # Pair tables over confidently labelled doublets: O (observed) and S
    # (simulated, detected).  Rows = human types, columns = pig types.
    hl, pl = names["human"], names["pig"]
    def table(d):
        d = d[d["confident"]]
        t = pd.crosstab(d["human_label"], d["pig_label"]).reindex(index=hl, columns=pl, fill_value=0)
        return t.values.astype(float)
    O, S = table(obs), table(sim)
    N = O.sum()
    if N == 0:
        sys.exit("no confidently labelled doublets -- lower --min-conf?")
    # expected pair probabilities under random pairing (+0.5 pseudocount so a
    # pair never seen in the simulation does not get probability 0)
    P = (S + 0.5) / (S + 0.5).sum()
    E_rand = N * P
    # specific pairing: the simulated table rescaled to the observed row and
    # column totals -- removes each type's overall doublet propensity
    E_cond = ipf(S + 0.5, O.sum(1), O.sum(0))
    pu_r, pd_r = binom_tests(O, N, P)
    pu_c, pd_c = binom_tests(O, N, np.clip(E_cond / N, 1e-12, 1))
    pairs = pd.DataFrame({
        "human_label": np.repeat(hl, len(pl)), "pig_label": np.tile(pl, len(hl)),
        "O": O.ravel().astype(int), "S_sim": S.ravel().astype(int),
        "E_random": E_rand.ravel().round(3), "E_cond": E_cond.ravel().round(3),
        "log2_enrich_random": np.log2((O + 0.5) / (E_rand + 0.5)).ravel().round(3),
        "log2_enrich_specific": np.log2((O + 0.5) / (E_cond + 0.5)).ravel().round(3),
        "p_up_random": pu_r.ravel(), "p_down_random": pd_r.ravel(),
        "p_up_specific": pu_c.ravel(), "p_down_specific": pd_c.ravel()})
    for c in ("up_random", "down_random", "up_specific", "down_specific"):
        pairs[f"q_{c}"] = bh(pairs[f"p_{c}"].values)
    pairs = pairs.sort_values("p_up_random")

    # per-type marginals: each human / pig type's share of doublets vs random
    mrows = []
    for sp, lab_, axis in (("human", hl, 1), ("pig", pl, 0)):
        o, p = O.sum(axis), P.sum(axis)
        pu, pdn = binom_tests(o, N, p)
        n_sing = pd.Series(labels[sp]).value_counts().reindex(lab_, fill_value=0).values
        mrows.append(pd.DataFrame({"species": sp, "label": lab_, "n_singletons": n_sing,
                                   "O": o.astype(int), "E_random": (N * p).round(3),
                                   "log2_enrich": np.log2((o + 0.5) / (N * p + 0.5)).round(3),
                                   "p_up": pu, "p_down": pdn}))
    marg = pd.concat(mrows, ignore_index=True)
    marg["q_up"] = np.nan; marg["q_down"] = np.nan
    for sp in ("human", "pig"):
        m = marg["species"] == sp
        marg.loc[m, "q_up"] = bh(marg.loc[m, "p_up"].values)
        marg.loc[m, "q_down"] = bh(marg.loc[m, "p_down"].values)

    # global test: is the whole observed pair table consistent with random
    # pairing?  Monte Carlo: G statistic of tables drawn from Multinomial(N, P)
    g_obs = gstat(O, E_rand)
    g_null = np.array([gstat(rng.multinomial(int(N), P.ravel()).reshape(P.shape), E_rand)
                       for _ in range(a.n_mc)])
    p_global = float((1 + (g_null >= g_obs).sum()) / (1 + a.n_mc))

    # ------------------------------------------------------------ STEP 7
    # outputs
    obs.to_csv(os.path.join(a.outdir, "doublets.csv.gz"), index=False)
    sim.to_csv(os.path.join(a.outdir, "simulated_doublets.csv.gz"), index=False)
    pairs.to_csv(os.path.join(a.outdir, "pair_enrichment.csv"), index=False)
    marg.to_csv(os.path.join(a.outdir, "marginal_enrichment.csv"), index=False)
    pd.concat([pd.DataFrame({"species": sp, "cb": (sing_h if sp == "human" else sing_p)[keep_idx[sp]],
                             "label": labels[sp]}) for sp in ("human", "pig")]
              ).to_csv(os.path.join(a.outdir, "singleton_labels.csv.gz"), index=False)
    detect = float(det.mean())
    summary = {
        "n_doublets": int(len(obs)), "n_doublets_confident": int(N),
        "n_human_singletons_ref": int(len(keep_idx["human"])),
        "n_pig_singletons_ref": int(len(keep_idx["pig"])),
        "label_source": label_source,
        "thresholds_from_03": {"min_umi": min_umi, "human_purity": hp,
                               "pig_purity": pp, "doublet_min_umi": dcut},
        "n_sim": a.n_sim, "sim_scale": round(scale, 4),
        "sim_detection_frac": round(detect, 4),
        # 03 misses doublets it cannot see: correct the count with the
        # simulated detection fraction
        "heterotypic_doublets_corrected": round(len(obs) / detect, 1) if detect else None,
        "annotation_accuracy_sim_human": round(acc_h, 4),
        "annotation_accuracy_sim_pig": round(acc_p, 4),
        "global_G": round(g_obs, 3), "global_p_vs_random": p_global,
        "n_pairs_q_up_random": int((pairs["q_up_random"] < a.fdr).sum()),
        "n_pairs_q_up_specific": int((pairs["q_up_specific"] < a.fdr).sum()),
        "n_pairs_q_down_random": int((pairs["q_down_random"] < a.fdr).sum()),
        "k": a.k, "min_conf": a.min_conf, "seed": a.seed,
    }
    if s03.get("n_cells"):
        f_h = s03["n_human"] / (s03["n_human"] + s03["n_pig"])
        summary["total_doublet_rate_corrected"] = round(
            summary["heterotypic_doublets_corrected"] / s03["n_cells"] / (2 * f_h * (1 - f_h)), 4)
    with open(os.path.join(a.outdir, "summary.json"), "w") as fh_:
        json.dump(summary, fh_, indent=2)

    make_plots(a.outdir, pairs, marg, obs, sim, list(hl), list(pl), a.fdr)

    if not a.no_h5ad:
        # per species: singletons + doublet halves, raw counts of that
        # species' genes, for a later DE of doublet halves vs same-type
        # singletons (genes induced by contact)
        import anndata as ad
        for sp, Xs, gm in (("human", XH_all, is_h), ("pig", XP_all, is_p)):
            idx = keep_idx[sp]
            Xc = sparse.vstack([Xs[idx][:, gm], XD_all[:, gm]]).tocsr()
            partner = "pig_label" if sp == "human" else "human_label"
            o = pd.DataFrame({
                "cb": np.concatenate([(sing_h if sp == "human" else sing_p)[idx], dbl]),
                "kind": ["singleton"] * len(idx) + ["doublet_half"] * len(dbl),
                "label": np.concatenate([labels[sp], obs[f"{sp}_label"].values]),
                "partner_label": ["none"] * len(idx) + list(obs[partner].values)})
            o.index = o["cb"] + np.where(o["kind"] == "singleton", "", "_dbl")
            v = pd.DataFrame({"gene_id": gid[gm], "gene_name": feats["gene_name"].values[gm]})
            v.index = v["gene_id"].values
            ad.AnnData(Xc.astype(np.float32), obs=o, var=v).write_h5ad(
                os.path.join(a.outdir, f"{sp}_singletons_and_doublet_halves.h5ad"),
                compression="gzip")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
