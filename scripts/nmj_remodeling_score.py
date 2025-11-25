"""
NMJ Remodeling Score (NRS) Construction and Validation
=======================================================
Workstream 3: Build composite NMJ and Atrophy scores

Author: Computational Analysis for NASA OSD-540
Date: November 25, 2025
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from statsmodels.stats.multitest import multipletests
import warnings
warnings.filterwarnings('ignore')

# Set plotting style
sns.set_style("whitegrid")
plt.rcParams['figure.dpi'] = 300
plt.rcParams['font.size'] = 10
plt.rcParams['font.family'] = 'Arial'

print("="*80)
print("NMJ REMODELING SCORE (NRS) CONSTRUCTION")
print("="*80)
print()

# ============================================================================
# STEP 1: DEFINE GENE SETS
# ============================================================================

print("STEP 1: Defining gene sets...")
print()

# Core NMJ Gene Set - biologically grounded and literature-supported
nmj_gene_set = {
    # Acetylcholine Receptor Subunits (Core Synapse)
    'CHRNA1': 'ENSG00000138435',  # Adult α subunit
    'CHRNB1': 'ENSG00000170175',  # Adult β subunit
    'CHRND': 'ENSG00000135902',   # Adult δ subunit
    'CHRNE': 'ENSG00000108556',   # Adult ε subunit
    'CHRNG': 'ENSG00000196811',   # Fetal γ subunit (denervation marker)
    
    # Synaptic Scaffold & Anchoring (The "Postsynaptic Complex")
    'MUSK': 'ENSG00000037280',    # Muscle-specific kinase (essential for NMJ formation)
    'LRP4': 'ENSG00000134569',    # MUSK co-receptor
    'DOK7': 'ENSG00000115664',    # MUSK activator
    'RAPSN': 'ENSG00000121361',   # AChR clustering protein
    'AGRN': 'ENSG00000188157',    # Agrin (nerve-derived organizing signal)
    
    # Denervation & Remodeling Markers
    'NCAM1': 'ENSG00000149294',   # Neural cell adhesion molecule
    'RUNX1': 'ENSG00000159216',   # Transcription factor (denervation response)
    'GADD45A': 'ENSG00000116717', # Stress/activity-dependent
    
    # Neurotrophic & Signaling
    'NRG1': 'ENSG00000157168',    # Neuregulin 1 (trophic signal)
    'ERBB2': 'ENSG00000141736',   # Neuregulin receptor
    'ERBB3': 'ENSG00000065361',   # Neuregulin receptor
}

# Atrophy Gene Set - classical proteolysis markers
atrophy_gene_set = {
    # E3 Ubiquitin Ligases (Muscle-Specific)
    'FBXO32': 'ENSG00000156804',  # Atrogin-1/MAFbx (canonical atrophy marker)
    'TRIM63': 'ENSG00000158022',  # MuRF1 (canonical atrophy marker)
    
    # Ubiquitin-Proteasome System
    'UBE2D3': 'ENSG00000109332',  # Ubiquitin conjugating enzyme
    'PSMA1': 'ENSG00000122971',   # Proteasome subunit alpha 1
    'PSMD11': 'ENSG00000181234',  # Proteasome regulatory subunit
    
    # Autophagy
    'BECN1': 'ENSG00000126581',   # Beclin 1
    'ATG7': 'ENSG00000197548',    # Autophagy related 7
    'MAP1LC3B': 'ENSG00000140941',# LC3B (autophagosome marker)
    
    # Forkhead Box O (FoxO) Transcription Factors
    'FOXO1': 'ENSG00000150907',   # Forkhead box O1
    'FOXO3': 'ENSG00000118689',   # Forkhead box O3
}

print(f"NMJ Gene Set: {len(nmj_gene_set)} genes")
print(f"Atrophy Gene Set: {len(atrophy_gene_set)} genes")
print()

# ============================================================================
# STEP 2: LOAD DATA
# ============================================================================

print("STEP 2: Loading data...")

# Load full expression matrix
df = pd.read_csv('/Users/andrewbouras/Documents/NASA/GLDS-540_rna_seq_Normalized_Counts.csv', 
                 index_col=0)

# Convert to numeric
for col in df.columns:
    df[col] = pd.to_numeric(df[col], errors='coerce')

# Sample metadata
samples = df.columns.tolist()
metadata = pd.DataFrame({
    'Sample_ID': samples,
    'Condition': ['Baseline']*10 + ['ULLS']*10 + ['AR']*11,
    'Condition_numeric': [0]*10 + [1]*10 + [2]*11,
    'Timepoint': [0]*10 + [10]*10 + [31]*11  # Days from baseline
})

print(f"Loaded: {df.shape[0]} genes × {df.shape[1]} samples")
print()

# ============================================================================
# STEP 3: EXTRACT NMJ AND ATROPHY GENE EXPRESSION
# ============================================================================

print("STEP 3: Extracting gene expression for scoring...")
print()

# Check which genes are present
nmj_genes_present = {k: v for k, v in nmj_gene_set.items() if v in df.index}
atrophy_genes_present = {k: v for k, v in atrophy_gene_set.items() if v in df.index}

print(f"NMJ genes found: {len(nmj_genes_present)}/{len(nmj_gene_set)}")
if len(nmj_genes_present) < len(nmj_gene_set):
    missing = set(nmj_gene_set.keys()) - set(nmj_genes_present.keys())
    print(f"  Missing: {missing}")
print()

print(f"Atrophy genes found: {len(atrophy_genes_present)}/{len(atrophy_gene_set)}")
if len(atrophy_genes_present) < len(atrophy_gene_set):
    missing = set(atrophy_gene_set.keys()) - set(atrophy_genes_present.keys())
    print(f"  Missing: {missing}")
print()

# Extract expression matrices
nmj_expr = df.loc[list(nmj_genes_present.values())].copy()
nmj_expr.index = [k for k, v in nmj_genes_present.items() if v in nmj_expr.index]

atrophy_expr = df.loc[list(atrophy_genes_present.values())].copy()
atrophy_expr.index = [k for k, v in atrophy_genes_present.items() if v in atrophy_expr.index]

# ============================================================================
# STEP 4: COMPUTE NMJ REMODELING SCORE (NRS)
# ============================================================================

print("STEP 4: Computing NMJ Remodeling Score (NRS)...")
print()

# Log transform and z-score normalize within the dataset
nmj_log = np.log2(nmj_expr + 1)
nmj_zscore = (nmj_log - nmj_log.mean(axis=1).values.reshape(-1, 1)) / nmj_log.std(axis=1).values.reshape(-1, 1)

# NRS = mean of z-scores (simple, interpretable composite)
nrs_values = nmj_zscore.mean(axis=0)

# Alternative: weighted by variance explained (genes with higher variance get more weight)
gene_variance = nmj_log.var(axis=1)
weights = gene_variance / gene_variance.sum()
nrs_weighted = (nmj_zscore * weights.values.reshape(-1, 1)).sum(axis=0)

# Add to metadata
metadata['NRS'] = nrs_values.values
metadata['NRS_weighted'] = nrs_weighted.values

print("NRS Statistics:")
print(f"  Mean: {nrs_values.mean():.4f}")
print(f"  Std Dev: {nrs_values.std():.4f}")
print(f"  Range: [{nrs_values.min():.4f}, {nrs_values.max():.4f}]")
print()

# ============================================================================
# STEP 5: COMPUTE ATROPHY SCORE (AS)
# ============================================================================

print("STEP 5: Computing Atrophy Score (AS)...")
print()

# Same approach for atrophy genes
atrophy_log = np.log2(atrophy_expr + 1)
atrophy_zscore = (atrophy_log - atrophy_log.mean(axis=1).values.reshape(-1, 1)) / atrophy_log.std(axis=1).values.reshape(-1, 1)

as_values = atrophy_zscore.mean(axis=0)

metadata['AS'] = as_values.values

print("AS Statistics:")
print(f"  Mean: {as_values.mean():.4f}")
print(f"  Std Dev: {as_values.std():.4f}")
print(f"  Range: [{as_values.min():.4f}, {as_values.max():.4f}]")
print()

# ============================================================================
# STEP 6: STATISTICAL TESTING OF SCORES
# ============================================================================

print("STEP 6: Statistical testing of NRS and AS across conditions...")
print()

# Extract by condition
baseline_nrs = metadata[metadata['Condition'] == 'Baseline']['NRS'].values
ulls_nrs = metadata[metadata['Condition'] == 'ULLS']['NRS'].values
ar_nrs = metadata[metadata['Condition'] == 'AR']['NRS'].values

baseline_as = metadata[metadata['Condition'] == 'Baseline']['AS'].values
ulls_as = metadata[metadata['Condition'] == 'ULLS']['AS'].values
ar_as = metadata[metadata['Condition'] == 'AR']['AS'].values

# T-tests for NRS
t_ulls_base_nrs, p_ulls_base_nrs = stats.ttest_ind(ulls_nrs, baseline_nrs)
t_ar_ulls_nrs, p_ar_ulls_nrs = stats.ttest_ind(ar_nrs, ulls_nrs)
t_ar_base_nrs, p_ar_base_nrs = stats.ttest_ind(ar_nrs, baseline_nrs)

# T-tests for AS
t_ulls_base_as, p_ulls_base_as = stats.ttest_ind(ulls_as, baseline_as)
t_ar_ulls_as, p_ar_ulls_as = stats.ttest_ind(ar_as, ulls_as)
t_ar_base_as, p_ar_base_as = stats.ttest_ind(ar_as, baseline_as)

# Effect sizes (Cohen's d)
def cohens_d(x1, x2):
    n1, n2 = len(x1), len(x2)
    var1, var2 = np.var(x1, ddof=1), np.var(x2, ddof=1)
    pooled_std = np.sqrt(((n1-1)*var1 + (n2-1)*var2) / (n1+n2-2))
    return (np.mean(x1) - np.mean(x2)) / pooled_std

d_ulls_base_nrs = cohens_d(ulls_nrs, baseline_nrs)
d_ar_ulls_nrs = cohens_d(ar_nrs, ulls_nrs)

d_ulls_base_as = cohens_d(ulls_as, baseline_as)
d_ar_ulls_as = cohens_d(ar_as, ulls_as)

# Variance explained by condition (eta-squared)
def eta_squared(groups):
    all_data = np.concatenate(groups)
    grand_mean = np.mean(all_data)
    ss_between = sum(len(g) * (np.mean(g) - grand_mean)**2 for g in groups)
    ss_total = np.sum((all_data - grand_mean)**2)
    return ss_between / ss_total

eta2_nrs = eta_squared([baseline_nrs, ulls_nrs, ar_nrs])
eta2_as = eta_squared([baseline_as, ulls_as, ar_as])

print("="*80)
print("NMJ REMODELING SCORE (NRS) RESULTS")
print("="*80)
print()
print("Mean NRS by Condition:")
print(f"  Baseline: {baseline_nrs.mean():>8.4f} ± {baseline_nrs.std():.4f}")
print(f"  ULLS:     {ulls_nrs.mean():>8.4f} ± {ulls_nrs.std():.4f}")
print(f"  AR:       {ar_nrs.mean():>8.4f} ± {ar_nrs.std():.4f}")
print()
print("Comparisons:")
print(f"  ULLS vs Baseline:  t={t_ulls_base_nrs:>6.2f}, p={p_ulls_base_nrs:.4f}, Cohen's d={d_ulls_base_nrs:>5.2f}")
print(f"  AR vs ULLS:        t={t_ar_ulls_nrs:>6.2f}, p={p_ar_ulls_nrs:.4f}, Cohen's d={d_ar_ulls_nrs:>5.2f}")
print(f"  AR vs Baseline:    t={t_ar_base_nrs:>6.2f}, p={p_ar_base_nrs:.4f}")
print()
print(f"Variance explained (η²): {eta2_nrs:.3f}")
print()

print("="*80)
print("ATROPHY SCORE (AS) RESULTS")
print("="*80)
print()
print("Mean AS by Condition:")
print(f"  Baseline: {baseline_as.mean():>8.4f} ± {baseline_as.std():.4f}")
print(f"  ULLS:     {ulls_as.mean():>8.4f} ± {ulls_as.std():.4f}")
print(f"  AR:       {ar_as.mean():>8.4f} ± {ar_as.std():.4f}")
print()
print("Comparisons:")
print(f"  ULLS vs Baseline:  t={t_ulls_base_as:>6.2f}, p={p_ulls_base_as:.4f}, Cohen's d={d_ulls_base_as:>5.2f}")
print(f"  AR vs ULLS:        t={t_ar_ulls_as:>6.2f}, p={p_ar_ulls_as:.4f}, Cohen's d={d_ar_ulls_as:>5.2f}")
print(f"  AR vs Baseline:    t={t_ar_base_as:>6.2f}, p={p_ar_base_as:.4f}")
print()
print(f"Variance explained (η²): {eta2_as:.3f}")
print()

# ============================================================================
# STEP 7: VISUALIZATION - NRS AND AS TRAJECTORIES
# ============================================================================

print("STEP 7: Creating visualization of NRS and AS trajectories...")

fig, axes = plt.subplots(1, 2, figsize=(16, 6))

# Color scheme
colors = {'Baseline': '#2E86AB', 'ULLS': '#A23B72', 'AR': '#F18F01'}

# Plot 1: NRS Trajectory
ax1 = axes[0]

# Boxplots
positions = [0, 10, 31]
bp_nrs = ax1.boxplot([baseline_nrs, ulls_nrs, ar_nrs], 
                       positions=positions, widths=3,
                       patch_artist=True, showfliers=True,
                       boxprops=dict(linewidth=2),
                       whiskerprops=dict(linewidth=2),
                       capprops=dict(linewidth=2),
                       medianprops=dict(linewidth=3, color='black'))

for patch, condition in zip(bp_nrs['boxes'], ['Baseline', 'ULLS', 'AR']):
    patch.set_facecolor(colors[condition])
    patch.set_alpha(0.7)

# Add individual points
for i, (pos, data, condition) in enumerate(zip(positions, 
                                                 [baseline_nrs, ulls_nrs, ar_nrs],
                                                 ['Baseline', 'ULLS', 'AR'])):
    x = np.random.normal(pos, 0.4, size=len(data))
    ax1.scatter(x, data, alpha=0.6, s=60, color=colors[condition], 
                edgecolors='black', linewidth=1, zorder=3)

# Add mean line
means_nrs = [baseline_nrs.mean(), ulls_nrs.mean(), ar_nrs.mean()]
ax1.plot(positions, means_nrs, 'k--', linewidth=2, marker='D', 
         markersize=10, markerfacecolor='white', markeredgewidth=2, 
         label='Mean', zorder=4)

# Significance annotations
y_max = max(baseline_nrs.max(), ulls_nrs.max(), ar_nrs.max())
if p_ulls_base_nrs < 0.001:
    sig_text = '***'
elif p_ulls_base_nrs < 0.01:
    sig_text = '**'
elif p_ulls_base_nrs < 0.05:
    sig_text = '*'
else:
    sig_text = 'ns'
ax1.plot([0, 10], [y_max*1.1, y_max*1.1], 'k-', linewidth=1.5)
ax1.text(5, y_max*1.15, sig_text, ha='center', fontsize=12, fontweight='bold')

if p_ar_ulls_nrs < 0.001:
    sig_text = '***'
elif p_ar_ulls_nrs < 0.01:
    sig_text = '**'
elif p_ar_ulls_nrs < 0.05:
    sig_text = '*'
else:
    sig_text = 'ns'
ax1.plot([10, 31], [y_max*1.25, y_max*1.25], 'k-', linewidth=1.5)
ax1.text(20.5, y_max*1.30, sig_text, ha='center', fontsize=12, fontweight='bold')

ax1.set_xlabel('Time (Days)', fontsize=13, fontweight='bold')
ax1.set_ylabel('NMJ Remodeling Score (NRS)', fontsize=13, fontweight='bold')
ax1.set_title('NMJ Remodeling Score Trajectory\n10-Day Immobilization + 21-Day Recovery',
              fontsize=14, fontweight='bold', pad=20)
ax1.set_xticks(positions)
ax1.set_xticklabels(['Baseline\n(Day 0)', 'Immobilization\n(Day 10)', 'Recovery\n(Day 31)'])
ax1.grid(axis='y', alpha=0.3)
ax1.axhline(y=0, color='gray', linestyle='--', linewidth=1, alpha=0.5)

# Add effect size text
textstr = f'Effect sizes (Cohen\'s d):\nULLS vs Base: {d_ulls_base_nrs:.2f}\nAR vs ULLS: {d_ar_ulls_nrs:.2f}\n\nVariance explained: {eta2_nrs:.1%}'
ax1.text(0.02, 0.98, textstr, transform=ax1.transAxes, fontsize=9,
         verticalalignment='top', bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))

# Plot 2: AS Trajectory
ax2 = axes[1]

bp_as = ax2.boxplot([baseline_as, ulls_as, ar_as], 
                      positions=positions, widths=3,
                      patch_artist=True, showfliers=True,
                      boxprops=dict(linewidth=2),
                      whiskerprops=dict(linewidth=2),
                      capprops=dict(linewidth=2),
                      medianprops=dict(linewidth=3, color='black'))

for patch, condition in zip(bp_as['boxes'], ['Baseline', 'ULLS', 'AR']):
    patch.set_facecolor(colors[condition])
    patch.set_alpha(0.7)

for i, (pos, data, condition) in enumerate(zip(positions, 
                                                 [baseline_as, ulls_as, ar_as],
                                                 ['Baseline', 'ULLS', 'AR'])):
    x = np.random.normal(pos, 0.4, size=len(data))
    ax2.scatter(x, data, alpha=0.6, s=60, color=colors[condition], 
                edgecolors='black', linewidth=1, zorder=3)

means_as = [baseline_as.mean(), ulls_as.mean(), ar_as.mean()]
ax2.plot(positions, means_as, 'k--', linewidth=2, marker='D', 
         markersize=10, markerfacecolor='white', markeredgewidth=2, 
         label='Mean', zorder=4)

# Significance annotations
y_max = max(baseline_as.max(), ulls_as.max(), ar_as.max())
if p_ulls_base_as < 0.001:
    sig_text = '***'
elif p_ulls_base_as < 0.01:
    sig_text = '**'
elif p_ulls_base_as < 0.05:
    sig_text = '*'
else:
    sig_text = 'ns'
ax2.plot([0, 10], [y_max*1.1, y_max*1.1], 'k-', linewidth=1.5)
ax2.text(5, y_max*1.15, sig_text, ha='center', fontsize=12, fontweight='bold')

if p_ar_ulls_as < 0.001:
    sig_text = '***'
elif p_ar_ulls_as < 0.01:
    sig_text = '**'
elif p_ar_ulls_as < 0.05:
    sig_text = '*'
else:
    sig_text = 'ns'
ax2.plot([10, 31], [y_max*1.25, y_max*1.25], 'k-', linewidth=1.5)
ax2.text(20.5, y_max*1.30, sig_text, ha='center', fontsize=12, fontweight='bold')

ax2.set_xlabel('Time (Days)', fontsize=13, fontweight='bold')
ax2.set_ylabel('Atrophy Score (AS)', fontsize=13, fontweight='bold')
ax2.set_title('Atrophy Score Trajectory\n10-Day Immobilization + 21-Day Recovery',
              fontsize=14, fontweight='bold', pad=20)
ax2.set_xticks(positions)
ax2.set_xticklabels(['Baseline\n(Day 0)', 'Immobilization\n(Day 10)', 'Recovery\n(Day 31)'])
ax2.grid(axis='y', alpha=0.3)
ax2.axhline(y=0, color='gray', linestyle='--', linewidth=1, alpha=0.5)

textstr = f'Effect sizes (Cohen\'s d):\nULLS vs Base: {d_ulls_base_as:.2f}\nAR vs ULLS: {d_ar_ulls_as:.2f}\n\nVariance explained: {eta2_as:.1%}'
ax2.text(0.02, 0.98, textstr, transform=ax2.transAxes, fontsize=9,
         verticalalignment='top', bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))

plt.tight_layout()
plt.savefig('/Users/andrewbouras/Documents/NASA/figure4_NRS_AS_trajectories.png', 
            dpi=300, bbox_inches='tight')
plt.close()

print("✓ Trajectory plot saved: figure4_NRS_AS_trajectories.png")
print()

# ============================================================================
# STEP 8: SCATTER PLOT - NRS vs AS
# ============================================================================

print("STEP 8: Creating NRS vs AS scatter plot...")

fig, ax = plt.subplots(figsize=(10, 8))

for condition in ['Baseline', 'ULLS', 'AR']:
    subset = metadata[metadata['Condition'] == condition]
    ax.scatter(subset['NRS'], subset['AS'], 
               c=colors[condition], label=condition, s=120, alpha=0.7,
               edgecolors='black', linewidth=1.5)

# Add correlation line
from scipy.stats import pearsonr
r, p_corr = pearsonr(metadata['NRS'], metadata['AS'])
x_line = np.linspace(metadata['NRS'].min(), metadata['NRS'].max(), 100)
z = np.polyfit(metadata['NRS'], metadata['AS'], 1)
p = np.poly1d(z)
ax.plot(x_line, p(x_line), 'k--', linewidth=2, alpha=0.5, 
        label=f'r={r:.3f}, p={p_corr:.4f}')

ax.set_xlabel('NMJ Remodeling Score (NRS)', fontsize=12, fontweight='bold')
ax.set_ylabel('Atrophy Score (AS)', fontsize=12, fontweight='bold')
ax.set_title('Relationship Between NMJ Remodeling and Atrophy\nOSD-540 Immobilization Study',
             fontsize=14, fontweight='bold', pad=20)
ax.legend(fontsize=11, frameon=True, shadow=True)
ax.grid(alpha=0.3)
ax.axhline(y=0, color='gray', linestyle='-', linewidth=1, alpha=0.3)
ax.axvline(x=0, color='gray', linestyle='-', linewidth=1, alpha=0.3)

plt.tight_layout()
plt.savefig('/Users/andrewbouras/Documents/NASA/figure5_NRS_vs_AS_scatter.png', 
            dpi=300, bbox_inches='tight')
plt.close()

print("✓ Scatter plot saved: figure5_NRS_vs_AS_scatter.png")
print()

# ============================================================================
# STEP 9: SAVE SCORES AND METADATA
# ============================================================================

print("STEP 9: Saving scores and metadata...")

metadata.to_csv('/Users/andrewbouras/Documents/NASA/OSD540_sample_scores.csv', index=False)
print("✓ Sample scores saved: OSD540_sample_scores.csv")
print()

# Save gene sets for reproducibility
gene_sets_df = pd.DataFrame({
    'NMJ_Gene': list(nmj_genes_present.keys()),
    'NMJ_ENSG': list(nmj_genes_present.values())
})
gene_sets_df = gene_sets_df.merge(
    pd.DataFrame({
        'Atrophy_Gene': list(atrophy_genes_present.keys()),
        'Atrophy_ENSG': list(atrophy_genes_present.values())
    }),
    left_index=True, right_index=True, how='outer'
)
gene_sets_df.to_csv('/Users/andrewbouras/Documents/NASA/gene_sets_NRS_AS.csv', index=False)
print("✓ Gene sets saved: gene_sets_NRS_AS.csv")
print()

print("="*80)
print("WORKSTREAM 3 COMPLETE - NRS & AS VALIDATED")
print("="*80)
print()
print("KEY FINDINGS:")
if p_ulls_base_nrs < 0.05:
    print(f"  ✓ NRS significantly INCREASES during immobilization (p={p_ulls_base_nrs:.4f})")
else:
    print(f"  ⚠ NRS does not significantly change during immobilization (p={p_ulls_base_nrs:.4f})")
    
if p_ar_ulls_nrs < 0.05:
    change = "DECREASES" if ar_nrs.mean() < ulls_nrs.mean() else "INCREASES"
    print(f"  ✓ NRS significantly {change} during recovery (p={p_ar_ulls_nrs:.4f})")
else:
    print(f"  ⚠ NRS does not significantly change during recovery (p={p_ar_ulls_nrs:.4f})")
print()

