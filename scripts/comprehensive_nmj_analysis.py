"""
Comprehensive NMJ Remodeling Analysis - OSD-540
===============================================
Full transcriptome-wide analysis for publishable manuscript

Workstreams:
- WS2: Full QC, PCA, transcriptome-wide DE
- WS3: NMJ Remodeling Score (NRS) and Atrophy Score (AS)
- WS4: Pathway enrichment analysis
- WS6: Orthopedic time-course visualization

Author: Computational Analysis for NASA OSD-540
Date: November 25, 2025
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from scipy.cluster.hierarchy import dendrogram, linkage
from statsmodels.stats.multitest import multipletests
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import warnings
warnings.filterwarnings('ignore')

# Set plotting style
sns.set_style("whitegrid")
plt.rcParams['figure.dpi'] = 300
plt.rcParams['font.size'] = 10
plt.rcParams['font.family'] = 'Arial'

print("="*80)
print("COMPREHENSIVE NMJ REMODELING ANALYSIS - OSD-540")
print("Transcriptome-wide Analysis for Publication")
print("="*80)
print()

# ============================================================================
# STEP 1: LOAD DATA AND METADATA
# ============================================================================

print("STEP 1: Loading data...")
df = pd.read_csv('/Users/andrewbouras/Documents/NASA/GLDS-540_rna_seq_Normalized_Counts.csv', 
                 index_col=0)

# Convert all to numeric
for col in df.columns:
    df[col] = pd.to_numeric(df[col], errors='coerce')

print(f"Dataset dimensions: {df.shape[0]} genes × {df.shape[1]} samples")
print()

# Sample metadata from OSD-540 study design
samples = df.columns.tolist()
n_baseline = 10
n_ulls = 10
n_ar = 11

# Create metadata dataframe
metadata = pd.DataFrame({
    'Sample_ID': samples,
    'Condition': ['Baseline']*n_baseline + ['ULLS']*n_ulls + ['AR']*n_ar,
    'Condition_numeric': [0]*n_baseline + [1]*n_ulls + [2]*n_ar
})

print("Sample distribution:")
print(metadata['Condition'].value_counts().sort_index())
print()

# ============================================================================
# STEP 2: QUALITY CONTROL
# ============================================================================

print("STEP 2: Quality Control Checks...")
print()

# 2.1: Library size (total counts per sample)
library_sizes = df.sum(axis=0)
print("Library size statistics (million reads):")
print(f"  Mean: {library_sizes.mean()/1e6:.2f}M")
print(f"  Median: {library_sizes.median()/1e6:.2f}M")
print(f"  Range: {library_sizes.min()/1e6:.2f}M - {library_sizes.max()/1e6:.2f}M")
print()

# Check for outliers (>3 SD from mean)
lib_z_scores = (library_sizes - library_sizes.mean()) / library_sizes.std()
outlier_mask = np.abs(lib_z_scores) > 3
outliers = lib_z_scores[outlier_mask].index.tolist()
if len(outliers) > 0:
    print(f"⚠️  Library size outliers detected: {outliers}")
else:
    print("✓ No library size outliers detected")
print()

# 2.2: Gene filtering - keep genes with mean expression > 10 counts
mean_expression = df.mean(axis=1)
expressed_genes = mean_expression[mean_expression > 10].index
df_filtered = df.loc[expressed_genes]

print(f"Gene filtering (mean > 10 counts):")
print(f"  Original: {df.shape[0]} genes")
print(f"  Filtered: {df_filtered.shape[0]} genes")
print(f"  Removed: {df.shape[0] - df_filtered.shape[0]} genes")
print()

# 2.3: Log transformation for visualization
log_df = np.log2(df_filtered + 1)

# ============================================================================
# STEP 3: PRINCIPAL COMPONENT ANALYSIS (PCA)
# ============================================================================

print("STEP 3: Principal Component Analysis...")

# Transpose for PCA (samples as rows, genes as columns)
pca_input = log_df.T

# Standardize
scaler = StandardScaler()
pca_scaled = scaler.fit_transform(pca_input)

# PCA
pca = PCA()
pca_result = pca.fit_transform(pca_scaled)

# Extract variance explained
var_explained = pca.explained_variance_ratio_

print(f"Variance explained by PC1: {var_explained[0]*100:.1f}%")
print(f"Variance explained by PC2: {var_explained[1]*100:.1f}%")
print(f"Cumulative variance (PC1+PC2): {(var_explained[0] + var_explained[1])*100:.1f}%")
print()

# Create PCA plot
fig, ax = plt.subplots(figsize=(10, 8))

colors_map = {'Baseline': '#2E86AB', 'ULLS': '#A23B72', 'AR': '#F18F01'}
for condition in ['Baseline', 'ULLS', 'AR']:
    mask = metadata['Condition'] == condition
    indices = metadata[mask].index
    ax.scatter(pca_result[indices, 0], pca_result[indices, 1], 
               c=colors_map[condition], label=condition, s=100, alpha=0.7,
               edgecolors='black', linewidth=1)

ax.set_xlabel(f'PC1 ({var_explained[0]*100:.1f}% variance)', fontsize=12, fontweight='bold')
ax.set_ylabel(f'PC2 ({var_explained[1]*100:.1f}% variance)', fontsize=12, fontweight='bold')
ax.set_title('Principal Component Analysis - OSD-540 Transcriptome\nHuman Skeletal Muscle: Immobilization Study',
             fontsize=14, fontweight='bold', pad=20)
ax.legend(fontsize=11, frameon=True, shadow=True)
ax.grid(alpha=0.3)
plt.tight_layout()
plt.savefig('/Users/andrewbouras/Documents/NASA/figure_QC_PCA.png', dpi=300, bbox_inches='tight')
plt.close()

print("✓ PCA plot saved: figure_QC_PCA.png")
print()

# ============================================================================
# STEP 4: SAMPLE-SAMPLE DISTANCE HEATMAP
# ============================================================================

print("STEP 4: Sample-sample distance analysis...")

# Calculate Euclidean distances
from scipy.spatial.distance import pdist, squareform
distances = pdist(pca_input, metric='euclidean')
dist_matrix = squareform(distances)

# Create heatmap with clustering
fig, ax = plt.subplots(figsize=(12, 10))

# Create condition color labels
condition_colors = [colors_map[c] for c in metadata['Condition']]

# Hierarchical clustering
linkage_matrix = linkage(distances, method='average')

# Plot heatmap
sns.heatmap(dist_matrix, cmap='viridis', cbar_kws={'label': 'Euclidean Distance'},
            xticklabels=False, yticklabels=False, ax=ax)

ax.set_title('Sample-Sample Distance Matrix\nHierarchical Clustering by Gene Expression',
             fontsize=14, fontweight='bold', pad=20)

# Add condition legend
from matplotlib.patches import Patch
legend_elements = [Patch(facecolor=colors_map[c], label=c) 
                   for c in ['Baseline', 'ULLS', 'AR']]
ax.legend(handles=legend_elements, loc='upper right', fontsize=10)

plt.tight_layout()
plt.savefig('/Users/andrewbouras/Documents/NASA/figure_QC_sample_distances.png', 
            dpi=300, bbox_inches='tight')
plt.close()

print("✓ Distance heatmap saved: figure_QC_sample_distances.png")
print()

# ============================================================================
# STEP 5: TRANSCRIPTOME-WIDE DIFFERENTIAL EXPRESSION
# ============================================================================

print("STEP 5: Transcriptome-wide differential expression analysis...")
print("This will take a few moments for ~32,000 genes...")
print()

# Separate samples by condition
baseline_samples = metadata[metadata['Condition'] == 'Baseline']['Sample_ID'].tolist()
ulls_samples = metadata[metadata['Condition'] == 'ULLS']['Sample_ID'].tolist()
ar_samples = metadata[metadata['Condition'] == 'AR']['Sample_ID'].tolist()

# Initialize results dataframe
de_results = pd.DataFrame(index=df_filtered.index)

# Calculate means and standard errors
de_results['Mean_Baseline'] = df_filtered[baseline_samples].mean(axis=1)
de_results['Mean_ULLS'] = df_filtered[ulls_samples].mean(axis=1)
de_results['Mean_AR'] = df_filtered[ar_samples].mean(axis=1)

de_results['SE_Baseline'] = df_filtered[baseline_samples].sem(axis=1)
de_results['SE_ULLS'] = df_filtered[ulls_samples].sem(axis=1)
de_results['SE_AR'] = df_filtered[ar_samples].sem(axis=1)

# Calculate fold changes (add pseudocount to avoid division by zero)
de_results['FC_ULLS_vs_Base'] = de_results['Mean_ULLS'] / (de_results['Mean_Baseline'] + 0.1)
de_results['FC_AR_vs_ULLS'] = de_results['Mean_AR'] / (de_results['Mean_ULLS'] + 0.1)
de_results['FC_AR_vs_Base'] = de_results['Mean_AR'] / (de_results['Mean_Baseline'] + 0.1)

de_results['Log2FC_ULLS_vs_Base'] = np.log2(de_results['FC_ULLS_vs_Base'] + 1e-10)
de_results['Log2FC_AR_vs_ULLS'] = np.log2(de_results['FC_AR_vs_ULLS'] + 1e-10)
de_results['Log2FC_AR_vs_Base'] = np.log2(de_results['FC_AR_vs_Base'] + 1e-10)

# Perform t-tests for all genes
print("Performing statistical tests...")
p_values_ulls = []
p_values_ar_ulls = []
p_values_ar_base = []

for gene in de_results.index:
    base_vals = df_filtered.loc[gene, baseline_samples].astype(float).values
    ulls_vals = df_filtered.loc[gene, ulls_samples].astype(float).values
    ar_vals = df_filtered.loc[gene, ar_samples].astype(float).values
    
    # ULLS vs Baseline
    _, p1 = stats.ttest_ind(ulls_vals, base_vals)
    p_values_ulls.append(p1)
    
    # AR vs ULLS
    _, p2 = stats.ttest_ind(ar_vals, ulls_vals)
    p_values_ar_ulls.append(p2)
    
    # AR vs Baseline
    _, p3 = stats.ttest_ind(ar_vals, base_vals)
    p_values_ar_base.append(p3)

de_results['P_value_ULLS_vs_Base'] = p_values_ulls
de_results['P_value_AR_vs_ULLS'] = p_values_ar_ulls
de_results['P_value_AR_vs_Base'] = p_values_ar_base

# Apply FDR correction
print("Applying FDR correction (Benjamini-Hochberg)...")

_, fdr_ulls, _, _ = multipletests(de_results['P_value_ULLS_vs_Base'], 
                                   alpha=0.05, method='fdr_bh')
_, fdr_ar_ulls, _, _ = multipletests(de_results['P_value_AR_vs_ULLS'], 
                                      alpha=0.05, method='fdr_bh')
_, fdr_ar_base, _, _ = multipletests(de_results['P_value_AR_vs_Base'], 
                                      alpha=0.05, method='fdr_bh')

de_results['FDR_ULLS_vs_Base'] = fdr_ulls
de_results['FDR_AR_vs_ULLS'] = fdr_ar_ulls
de_results['FDR_AR_vs_Base'] = fdr_ar_base

# Save full results
de_results.to_csv('/Users/andrewbouras/Documents/NASA/OSD540_DE_results.csv')
print()
print("✓ Full DE results saved: OSD540_DE_results.csv")
print()

# Summary statistics
sig_ulls = (de_results['FDR_ULLS_vs_Base'] < 0.05).sum()
sig_ar_ulls = (de_results['FDR_AR_vs_ULLS'] < 0.05).sum()
sig_ar_base = (de_results['FDR_AR_vs_Base'] < 0.05).sum()

print("="*80)
print("DIFFERENTIAL EXPRESSION SUMMARY (FDR < 0.05)")
print("="*80)
print(f"ULLS vs Baseline:      {sig_ulls:6,} significant genes")
print(f"AR vs ULLS:            {sig_ar_ulls:6,} significant genes")
print(f"AR vs Baseline:        {sig_ar_base:6,} significant genes")
print()

# Top upregulated and downregulated genes in ULLS
sig_ulls_genes = de_results[de_results['FDR_ULLS_vs_Base'] < 0.05].copy()
sig_ulls_genes = sig_ulls_genes.sort_values('Log2FC_ULLS_vs_Base', ascending=False)

print("Top 10 UPREGULATED genes (ULLS vs Baseline):")
print("-"*80)
print(f"{'Gene ID':<20} {'Log2FC':<10} {'FDR':<12} {'Mean Expression'}")
print("-"*80)
for gene in sig_ulls_genes.head(10).index:
    row = sig_ulls_genes.loc[gene]
    print(f"{gene:<20} {row['Log2FC_ULLS_vs_Base']:>+9.2f}  {row['FDR_ULLS_vs_Base']:>10.2e}  "
          f"{row['Mean_Baseline']:.0f} → {row['Mean_ULLS']:.0f}")
print()

print("Top 10 DOWNREGULATED genes (ULLS vs Baseline):")
print("-"*80)
print(f"{'Gene ID':<20} {'Log2FC':<10} {'FDR':<12} {'Mean Expression'}")
print("-"*80)
for gene in sig_ulls_genes.tail(10).index[::-1]:
    row = sig_ulls_genes.loc[gene]
    print(f"{gene:<20} {row['Log2FC_ULLS_vs_Base']:>+9.2f}  {row['FDR_ULLS_vs_Base']:>10.2e}  "
          f"{row['Mean_Baseline']:.0f} → {row['Mean_ULLS']:.0f}")
print()

# ============================================================================
# STEP 6: VOLCANO PLOT
# ============================================================================

print("STEP 6: Creating volcano plot...")

fig, ax = plt.subplots(figsize=(12, 10))

# Remove invalid values
plot_data = de_results.copy()
plot_data = plot_data[np.isfinite(plot_data['Log2FC_ULLS_vs_Base'])]
plot_data = plot_data[np.isfinite(plot_data['P_value_ULLS_vs_Base'])]
plot_data = plot_data[plot_data['P_value_ULLS_vs_Base'] > 0]

# Calculate -log10(p-value)
plot_data['neg_log10_p'] = -np.log10(plot_data['P_value_ULLS_vs_Base'])

# Classify genes
plot_data['Significant'] = 'NS'
plot_data.loc[(plot_data['FDR_ULLS_vs_Base'] < 0.05) & 
              (plot_data['Log2FC_ULLS_vs_Base'] > 0.585), 'Significant'] = 'Up'
plot_data.loc[(plot_data['FDR_ULLS_vs_Base'] < 0.05) & 
              (plot_data['Log2FC_ULLS_vs_Base'] < -0.585), 'Significant'] = 'Down'

# Plot
colors = {'NS': '#CCCCCC', 'Up': '#D62728', 'Down': '#1F77B4'}
for sig_type in ['NS', 'Up', 'Down']:
    subset = plot_data[plot_data['Significant'] == sig_type]
    ax.scatter(subset['Log2FC_ULLS_vs_Base'], subset['neg_log10_p'], 
               c=colors[sig_type], s=5, alpha=0.5, label=sig_type)

# Add threshold lines
ax.axhline(y=-np.log10(0.05), color='black', linestyle='--', linewidth=1, alpha=0.5)
ax.axvline(x=0.585, color='black', linestyle='--', linewidth=1, alpha=0.5)
ax.axvline(x=-0.585, color='black', linestyle='--', linewidth=1, alpha=0.5)

ax.set_xlabel('Log₂ Fold Change (ULLS vs Baseline)', fontsize=12, fontweight='bold')
ax.set_ylabel('-Log₁₀(P-value)', fontsize=12, fontweight='bold')
ax.set_title('Transcriptome-wide Differential Expression\n10-Day Immobilization (OSD-540)',
             fontsize=14, fontweight='bold', pad=20)
ax.legend(fontsize=10)
ax.grid(alpha=0.3)

plt.tight_layout()
plt.savefig('/Users/andrewbouras/Documents/NASA/figure_volcano_transcriptome.png', 
            dpi=300, bbox_inches='tight')
plt.close()

print("✓ Volcano plot saved: figure_volcano_transcriptome.png")
print()

print("="*80)
print("WORKSTREAM 2 COMPLETE")
print("="*80)
print()
print("Next steps:")
print("  • NMJ Remodeling Score construction (WS3)")
print("  • Pathway enrichment analysis (WS4)")
print()

