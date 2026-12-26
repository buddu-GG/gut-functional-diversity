import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_curve, auc

os.makedirs("results/tables", exist_ok=True)
os.makedirs("results/figures", exist_ok=True)

meta = pd.read_csv("data/processed/metadata.csv").set_index("sample_id")
tax = pd.read_csv("data/processed/taxonomy.csv").set_index("feature").T.loc[meta.index]
pwy = pd.read_csv("data/processed/pathways.csv").set_index("feature").T.loc[meta.index]
y = (meta["study_condition"] == "CRC").astype(int).values

pwy_filt = pwy.loc[:, (pwy > 0).mean() >= 0.10]

results = []
for col in pwy_filt.columns:
    ctrl = pwy_filt.loc[meta["study_condition"] == "control", col]
    crc = pwy_filt.loc[meta["study_condition"] == "CRC", col]
    stat, pval = mannwhitneyu(crc, ctrl, alternative="two-sided")
    log2fc = np.log2((crc.mean() + 1e-6) / (ctrl.mean() + 1e-6))
    results.append({"pathway": col, "log2FC": log2fc, "pval": pval})

res_df = pd.DataFrame(results)
res_df["fdr"] = multipletests(res_df["pval"], method="fdr_bh")[1]
res_df = res_df.sort_values("fdr")
res_df.to_csv("results/tables/differential_pathways.csv", index=False)

def eval_rf_roc(X, y):
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    tprs, aucs = [], []
    mean_fpr = np.linspace(0, 1, 100)
    for train_idx, test_idx in cv.split(X, y):
        clf = RandomForestClassifier(n_estimators=300, random_state=42, n_jobs=-1)
        clf.fit(X.iloc[train_idx], y[train_idx])
        probs = clf.predict_proba(X.iloc[test_idx])[:, 1]
        fpr, tpr, _ = roc_curve(y[test_idx], probs)
        tprs.append(np.interp(mean_fpr, fpr, tpr))
        aucs.append(auc(fpr, tpr))
    return mean_fpr, np.mean(tprs, axis=0), np.mean(aucs), np.std(aucs)

fpr_t, tpr_t, auc_t, std_t = eval_rf_roc(tax, y)
fpr_p, tpr_p, auc_p, std_p = eval_rf_roc(pwy_filt, y)

plt.figure(figsize=(6.5, 5.5))
plt.plot(fpr_t, tpr_t, color="#264653", lw=2, label=f"Taxonomy (AUC = {auc_t:.2f} +/- {std_t:.2f})")
plt.plot(fpr_p, tpr_p, color="#E76F51", lw=2, label=f"MetaCyc Pathways (AUC = {auc_p:.2f} +/- {std_p:.2f})")
plt.plot([0, 1], [0, 1], color="gray", linestyle="--", lw=1)
plt.xlabel("False Positive Rate")
plt.ylabel("True Positive Rate")
plt.title("CRC Classification: Taxonomic vs. Functional Profiles")
plt.legend(loc="lower right")
plt.tight_layout()
plt.savefig("results/figures/02_roc_tax_vs_func.png", dpi=300)
print(f"Done! Taxonomy AUC={auc_t:.3f}, Pathways AUC={auc_p:.3f}")
