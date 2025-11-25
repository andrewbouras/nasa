"""
OSD-51 (GLDS-51) Validation Analysis
=====================================
External validation of NMJ Remodeling Score using 60-day bed rest dataset

Study: Woman skeletal muscle transcriptome with bed rest and countermeasures
Platform: Microarray (6,681 muscle-relevant genes)
Design: Paired Pre/Post bed rest, 3 groups (BRC, BRE, BRN)
Target: BRC (Bed Rest Control, no countermeasures), Vastus Lateralis only

Author: Computational Analysis for NMJ Remodeling Project
Date: November 25, 2025
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
import warnings
warnings.filterwarnings('ignore')

plt.rcParams['figure.dpi'] = 300
plt.rcParams['font.size'] = 10
plt.rcParams['font.family'] = 'Arial'

print("="*80)
print("OSD-51 VALIDATION ANALYSIS - NMJ REMODELING SCORE")
print("="*80)
print()

# ============================================================================
# STEP 1: LOAD AND FILTER METADATA
# ============================================================================

print("STEP 1: Loading and filtering metadata...")
print()

# Load metadata
metadata = pd.read_csv('/Users/andrewbouras/Downloads/OSD-51_metadata_OSD-51-ISA/s_OSD-51.txt', 
                      sep='\t')

print(f"Total samples in metadata: {len(metadata)}")
print()

# Filter criteria:
# 1. Vastus Lateralis only
# 2. Treatment = "None" (BRC group)
# 3. Exclude cRNA pools
# 4. Keep only "1" samples (real biological samples)

# Filter for VL
vl_samples = metadata[metadata['Factor Value[Tissue]'] == 'Vastus Lateralis'].copy()
print(f"Vastus Lateralis samples: {len(vl_samples)}")

# Filter for BRC group (Treatment = None)
brc_vl = vl_samples[vl_samples['Factor Value[Treatment]'] == 'None'].copy()
print(f"BRC (no countermeasure) VL samples: {len(brc_vl)}")

# Exclude cRNA pools (they have "pool" in Source Name)
brc_vl = brc_vl[~brc_vl['Source Name'].str.contains('pool', case=False, na=False)].copy()
print(f"After excluding cRNA pools: {len(brc_vl)}")

# Keep only "1" samples (biological replicates, not technical "2" samples)
brc_vl = brc_vl[brc_vl['Sample Name'].str.endswith(' 1')].copy()
print(f"After keeping only biological samples: {len(brc_vl)}")
print()

# ============================================================================
# STEP 2: IDENTIFY SUBJECT PAIRING
# ============================================================================

print("STEP 2: Identifying subject pairing...")
print()

# Extract GSM base ID to identify subjects
brc_vl['GSM_base'] = brc_vl['Sample Name'].str.extract(r'(GSM\d+)')[0]
brc_vl['Timepoint'] = brc_vl['Factor Value[Bed Rest]'].apply(
    lambda x: 'Pre' if x == 'Pre Bed Rest' else 'Post'
)

# Count samples per subject
subject_counts = brc_vl.groupby('GSM_base').size()
print("Samples per subject:")
print(subject_counts.value_counts())
print()

# Identify paired subjects (must have both Pre and Post)
paired_subjects = brc_vl.groupby('GSM_base').filter(lambda x: len(x) == 2)
n_subjects = len(paired_subjects['GSM_base'].unique())

print(f"✓ Identified {n_subjects} subjects with paired Pre/Post samples")
print()

# Create pairing dataframe
paired_df = paired_subjects[['Sample Name', 'GSM_base', 'Timepoint']].copy()
paired_df = paired_df.sort_values(['GSM_base', 'Timepoint'])

print("Paired samples:")
print(paired_df)
print()

# ============================================================================
# STEP 3: CHECK IF EXPRESSION DATA EXISTS
# ============================================================================

print("STEP 3: Checking for expression data...")
print()

# NOTE: User needs to download processed microarray data from GeneLab
# Expected file: OSD-51_processed_expression.txt or similar

expression_file_instructions = """
⚠️  ACTION REQUIRED: Download processed expression data

1. Go to: https://osdr.nasa.gov/bio/repo/data/studies/OSD-51

2. Look for "Processed Data" or "Study Files" section

3. Download the processed microarray expression file
   (Likely named something like: OSD-51_processed_expression.txt
    or E-GEOD-14798_processed.txt)

4. Place in: /Users/andrewbouras/Downloads/

5. Update this script with correct filename

Expected format:
- Rows = Genes (probe IDs or gene symbols)
- Columns = Sample IDs (matching GSM numbers above)
- Values = Normalized expression (log2 ratios or normalized intensities)
"""

print(expression_file_instructions)
print()

# ============================================================================
# STEP 4: TEMPLATE FOR EXPRESSION LOADING (ONCE FILE IS DOWNLOADED)
# ============================================================================

print("STEP 4: Expression data processing template...")
print()

expression_processing_code = '''
# UNCOMMENT AND RUN AFTER DOWNLOADING EXPRESSION FILE:

# Load expression matrix
expression_file = "/Users/andrewbouras/Downloads/OSD-51_processed_expression.txt"
expr_df = pd.read_csv(expression_file, sep="\\t", index_col=0)

# Check dimensions
print(f"Expression matrix: {expr_df.shape[0]} genes × {expr_df.shape[1]} samples")

# Extract only BRC VL samples
sample_ids = paired_df['Sample Name'].tolist()
expr_brc_vl = expr_df[sample_ids]

print(f"BRC VL expression matrix: {expr_brc_vl.shape[0]} genes × {expr_brc_vl.shape[1]} samples")
'''

print(expression_processing_code)
print()

# ============================================================================
# STEP 5: GENE MAPPING STRATEGY
# ============================================================================

print("STEP 5: Gene mapping strategy...")
print()

# NMJ gene set (from OSD-540 analysis)
nmj_genes = {
    'CHRNA1': 'Acetylcholine receptor alpha',
    'CHRNB1': 'Acetylcholine receptor beta',
    'CHRND': 'Acetylcholine receptor delta',
    'CHRNE': 'Acetylcholine receptor epsilon',
    'CHRNG': 'Acetylcholine receptor gamma (fetal)',
    'MUSK': 'Muscle-specific kinase',
    'LRP4': 'LDL receptor-related protein 4',
    'RAPSN': 'Receptor-associated protein of synapse',
    'AGRN': 'Agrin',
    'NCAM1': 'Neural cell adhesion molecule 1',
    'RUNX1': 'Runt-related transcription factor 1',
    'GADD45A': 'Growth arrest and DNA damage-inducible alpha',
    'NRG1': 'Neuregulin 1',
    'ERBB2': 'Erb-b2 receptor tyrosine kinase 2',
    'ERBB3': 'Erb-b2 receptor tyrosine kinase 3'
}

# Atrophy gene set
atrophy_genes = {
    'FBXO32': 'F-box protein 32 (Atrogin-1)',
    'TRIM63': 'Tripartite motif containing 63 (MuRF1)',
    'UBE2D3': 'Ubiquitin conjugating enzyme E2 D3',
    'PSMA1': 'Proteasome subunit alpha 1',
    'PSMD11': 'Proteasome 26S subunit non-ATPase 11',
    'BECN1': 'Beclin 1',
    'ATG7': 'Autophagy related 7',
    'MAP1LC3B': 'Microtubule associated protein 1 light chain 3 beta',
    'FOXO1': 'Forkhead box O1',
    'FOXO3': 'Forkhead box O3'
}

print(f"NMJ genes to find: {len(nmj_genes)}")
print(f"Atrophy genes to find: {len(atrophy_genes)}")
print()

gene_mapping_template = '''
# GENE MAPPING TEMPLATE (run after loading expression):

# If expression matrix has probe IDs, load platform annotation
# platform_file = "/path/to/GPL_platform_annotation.txt"
# annotation = pd.read_csv(platform_file, sep="\\t")

# Map probes to gene symbols
# probe_to_gene = dict(zip(annotation['ID'], annotation['Gene Symbol']))

# For each gene in nmj_genes and atrophy_genes:
#   1. Find all probes mapping to that gene
#   2. If multiple probes, select highest-variance or highest-mean
#   3. Create gene-level expression matrix

# Expected gene coverage: 70-90% (microarray may miss some genes)
'''

print(gene_mapping_template)
print()

# ============================================================================
# STEP 6: NRS AND AS COMPUTATION TEMPLATE
# ============================================================================

print("STEP 6: NRS and AS computation template...")
print()

scoring_template = '''
# NRS AND AS COMPUTATION (after gene mapping):

# Extract NMJ genes
nmj_expr = gene_expr_matrix.loc[nmj_gene_list]
print(f"NMJ genes available: {len(nmj_expr)}/{len(nmj_genes)}")

# Extract atrophy genes
atrophy_expr = gene_expr_matrix.loc[atrophy_gene_list]
print(f"Atrophy genes available: {len(atrophy_expr)}/{len(atrophy_genes)}")

# Z-score normalization (identical to OSD-540 method)
nmj_zscore = (nmj_expr - nmj_expr.mean(axis=1).values.reshape(-1,1)) / nmj_expr.std(axis=1).values.reshape(-1,1)
atrophy_zscore = (atrophy_expr - atrophy_expr.mean(axis=1).values.reshape(-1,1)) / atrophy_expr.std(axis=1).values.reshape(-1,1)

# Compute scores
nrs = nmj_zscore.mean(axis=0)
as_score = atrophy_zscore.mean(axis=0)

# Add to metadata
paired_df['NRS'] = nrs.values
paired_df['AS'] = as_score.values

# Save
paired_df.to_csv('/Users/andrewbouras/Documents/NASA/OSD51_sample_scores.csv', index=False)
'''

print(scoring_template)
print()

# ============================================================================
# STEP 7: PAIRED STATISTICAL TESTING TEMPLATE
# ============================================================================

print("STEP 7: Paired statistical testing template...")
print()

stats_template = '''
# PAIRED STATISTICAL TESTING:

# Separate Pre and Post
pre_samples = paired_df[paired_df['Timepoint'] == 'Pre']
post_samples = paired_df[paired_df['Timepoint'] == 'Post']

# Ensure pairing is correct (sort by GSM_base)
pre_samples = pre_samples.sort_values('GSM_base')
post_samples = post_samples.sort_values('GSM_base')

# Extract scores
pre_nrs = pre_samples['NRS'].values
post_nrs = post_samples['NRS'].values

pre_as = pre_samples['AS'].values
post_as = post_samples['AS'].values

# Paired t-test
t_nrs, p_nrs = stats.ttest_rel(post_nrs, pre_nrs)
t_as, p_as = stats.ttest_rel(post_as, pre_as)

# Cohen's d for paired data
def cohens_d_paired(x1, x2):
    diff = x1 - x2
    return np.mean(diff) / np.std(diff, ddof=1)

d_nrs = cohens_d_paired(post_nrs, pre_nrs)
d_as = cohens_d_paired(post_as, pre_as)

# 95% CI for mean difference
def paired_ci(x1, x2, alpha=0.05):
    diff = x1 - x2
    mean_diff = np.mean(diff)
    se = np.std(diff, ddof=1) / np.sqrt(len(diff))
    df = len(diff) - 1
    t_crit = stats.t.ppf(1 - alpha/2, df)
    ci_lower = mean_diff - t_crit * se
    ci_upper = mean_diff + t_crit * se
    return mean_diff, ci_lower, ci_upper

diff_nrs, ci_low_nrs, ci_high_nrs = paired_ci(post_nrs, pre_nrs)
diff_as, ci_low_as, ci_high_as = paired_ci(post_as, pre_as)

print("="*80)
print("OSD-51 VALIDATION RESULTS (60-day bed rest)")
print("="*80)
print()
print("NMJ REMODELING SCORE:")
print(f"  Pre:  {np.mean(pre_nrs):.3f} ± {np.std(pre_nrs):.3f}")
print(f"  Post: {np.mean(post_nrs):.3f} ± {np.std(post_nrs):.3f}")
print(f"  Δ:    {diff_nrs:+.3f}")
print(f"  95% CI: [{ci_low_nrs:+.3f}, {ci_high_nrs:+.3f}]")
print(f"  t({len(pre_nrs)-1}) = {t_nrs:.3f}, p = {p_nrs:.4f}")
print(f"  Cohen's d = {d_nrs:.3f}")
print()
print("ATROPHY SCORE:")
print(f"  Pre:  {np.mean(pre_as):.3f} ± {np.std(pre_as):.3f}")
print(f"  Post: {np.mean(post_as):.3f} ± {np.std(post_as):.3f}")
print(f"  Δ:    {diff_as:+.3f}")
print(f"  95% CI: [{ci_low_as:+.3f}, {ci_high_as:+.3f}]")
print(f"  t({len(pre_as)-1}) = {t_as:.3f}, p = {p_as:.4f}")
print(f"  Cohen's d = {d_as:.3f}")
print()

# VALIDATION CRITERION:
if d_nrs > 0:
    print("✓ VALIDATION SUCCESS: NRS increases after bed rest (same direction as OSD-540)")
else:
    print("✗ VALIDATION FAILURE: NRS decreases (opposite direction)")
'''

print(stats_template)
print()

# ============================================================================
# STEP 8: VISUALIZATION TEMPLATES
# ============================================================================

print("STEP 8: Visualization templates...")
print()

viz_template = '''
# VISUALIZATION 1: Paired line plots

fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# NRS
ax1 = axes[0]
for i, subject in enumerate(paired_df['GSM_base'].unique()):
    subject_data = paired_df[paired_df['GSM_base'] == subject].sort_values('Timepoint', ascending=False)
    ax1.plot([0, 1], subject_data['NRS'].values, 'o-', alpha=0.6, linewidth=2, markersize=8)

ax1.set_xticks([0, 1])
ax1.set_xticklabels(['Pre BR', 'Post BR'], fontsize=12)
ax1.set_ylabel('NMJ Remodeling Score', fontsize=12, fontweight='bold')
ax1.set_title(f'NRS Change (OSD-51)\\n60-day Bed Rest (n={n_subjects})', 
              fontsize=13, fontweight='bold')
ax1.grid(alpha=0.3)
ax1.axhline(0, color='black', linestyle='--', linewidth=1)

# Add statistics
textstr = f'Δ = {diff_nrs:+.3f}\\np = {p_nrs:.4f}\\nd = {d_nrs:.3f}'
ax1.text(0.05, 0.95, textstr, transform=ax1.transAxes, fontsize=11,
         verticalalignment='top', bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.9))

# AS
ax2 = axes[1]
for i, subject in enumerate(paired_df['GSM_base'].unique()):
    subject_data = paired_df[paired_df['GSM_base'] == subject].sort_values('Timepoint', ascending=False)
    ax2.plot([0, 1], subject_data['AS'].values, 'o-', alpha=0.6, linewidth=2, markersize=8, 
             color='#E76F51')

ax2.set_xticks([0, 1])
ax2.set_xticklabels(['Pre BR', 'Post BR'], fontsize=12)
ax2.set_ylabel('Atrophy Score', fontsize=12, fontweight='bold')
ax2.set_title(f'AS Change (OSD-51)\\n60-day Bed Rest (n={n_subjects})', 
              fontsize=13, fontweight='bold')
ax2.grid(alpha=0.3)
ax2.axhline(0, color='black', linestyle='--', linewidth=1)

textstr = f'Δ = {diff_as:+.3f}\\np = {p_as:.4f}\\nd = {d_as:.3f}'
ax2.text(0.05, 0.95, textstr, transform=ax2.transAxes, fontsize=11,
         verticalalignment='top', bbox=dict(boxstyle='round', facecolor='lightblue', alpha=0.9))

plt.tight_layout()
plt.savefig('/Users/andrewbouras/Documents/NASA/figure_OSD51_validation_paired.png', 
            dpi=300, bbox_inches='tight')
print("✓ Paired validation figure saved")

# VISUALIZATION 2: Forest plot comparing OSD-540 and OSD-51

fig, ax = plt.subplots(figsize=(10, 6))

datasets = ['OSD-540\\n(10-day ULLS)', 'OSD-51\\n(60-day Bed Rest)']
nrs_effects = [0.93, d_nrs]  # OSD-540 d=0.93, OSD-51 computed
nrs_ci_low = [-0.004/0.311*0.93, ci_low_nrs/diff_nrs*d_nrs]  # Approximate CIs
nrs_ci_high = [0.626/0.311*0.93, ci_high_nrs/diff_nrs*d_nrs]

y_pos = [0, 1]

# Plot NRS effect sizes
for i, (dataset, d, ci_low, ci_high) in enumerate(zip(datasets, nrs_effects, nrs_ci_low, nrs_ci_high)):
    ax.errorbar(d, y_pos[i], xerr=[[d-ci_low], [ci_high-d]], 
                fmt='o', markersize=12, linewidth=2, capsize=8, capthick=2,
                color='#8B4789', alpha=0.8)
    ax.text(d + 0.5, y_pos[i], f'd={d:.2f}', fontsize=11, va='center')

ax.axvline(0, color='black', linestyle='--', linewidth=1.5)
ax.set_yticks(y_pos)
ax.set_yticklabels(datasets, fontsize=12)
ax.set_xlabel('Cohen\\'s d (Effect Size)', fontsize=13, fontweight='bold')
ax.set_title('NMJ Remodeling Score: Cross-Dataset Validation\\nEffect Size Comparison', 
             fontsize=14, fontweight='bold', pad=20)
ax.grid(axis='x', alpha=0.3)

# Add interpretation
if nrs_effects[0] > 0 and nrs_effects[1] > 0:
    result_text = '✓ DIRECTIONAL REPLICATION\\nBoth datasets show NRS increase'
    box_color = 'lightgreen'
else:
    result_text = '✗ NO REPLICATION\\nOpposite directions'
    box_color = 'lightcoral'

ax.text(0.98, 0.98, result_text, transform=ax.transAxes, fontsize=11,
        verticalalignment='top', horizontalalignment='right',
        bbox=dict(boxstyle='round', facecolor=box_color, alpha=0.9, edgecolor='black', linewidth=2))

plt.tight_layout()
plt.savefig('/Users/andrewbouras/Documents/NASA/figure_forest_plot_validation.png', 
            dpi=300, bbox_inches='tight')
print("✓ Forest plot saved")
'''

print(viz_template)
print()

# ============================================================================
# SUMMARY
# ============================================================================

print("="*80)
print("SETUP COMPLETE - READY FOR DATA DOWNLOAD")
print("="*80)
print()

# Save filtered metadata
paired_df.to_csv('/Users/andrewbouras/Documents/NASA/OSD51_BRC_VL_metadata.csv', index=False)
print(f"✓ Filtered metadata saved: OSD51_BRC_VL_metadata.csv")
print(f"  Subjects: {n_subjects}")
print(f"  Samples: {len(paired_df)}")
print()

print("NEXT STEPS:")
print("="*80)
print()
print("1. Download processed expression file from:")
print("   https://osdr.nasa.gov/bio/repo/data/studies/OSD-51")
print()
print("2. Look for one of these files:")
print("   - OSD-51_processed_expression.txt")
print("   - E-GEOD-14798_processed_data.txt")
print("   - Normalized expression matrix in 'Study Files'")
print()
print("3. Place file in: /Users/andrewbouras/Downloads/")
print()
print("4. Update this script with correct filename and run analysis")
print()
print("5. Expected timeline:")
print("   - Data download: 30 min")
print("   - Gene mapping: 2 hours")
print("   - NRS/AS computation: 1 hour")
print("   - Figures: 1 hour")
print("   - Total: ~4-5 hours")
print()

print("VALIDATION CRITERIA:")
print("="*80)
print("✓ SUCCESS if:")
print("  - NRS shows SAME DIRECTION as OSD-540 (both increase)")
print("  - Effect size d > 0.3 (at least small-medium effect)")
print("  - Even if p-value differs, directional consistency is key")
print()
print("✓ BONUS if:")
print("  - p < 0.05 (statistically significant)")
print("  - d > 0.5 (medium or larger effect)")
print()

print("="*80)
print("END OF SETUP - AWAITING EXPRESSION DATA")
print("="*80)

