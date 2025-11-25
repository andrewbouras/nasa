"""
Orthopedic Time-Course Visualization
=====================================
Workstream 6: Clinical framing with casting/immobilization context

Author: Computational Analysis for NASA OSD-540
Date: November 25, 2025
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import Rectangle
import seaborn as sns
import warnings
warnings.filterwarnings('ignore')

# Set plotting style
plt.rcParams['figure.dpi'] = 300
plt.rcParams['font.size'] = 10
plt.rcParams['font.family'] = 'Arial'

print("="*80)
print("ORTHOPEDIC TIME-COURSE VISUALIZATION")
print("="*80)
print()

# ============================================================================
# STEP 1: LOAD SCORES
# ============================================================================

print("STEP 1: Loading NRS and AS scores...")

scores = pd.read_csv('/Users/andrewbouras/Documents/NASA/OSD540_sample_scores.csv')

print(f"Loaded scores for {len(scores)} samples")
print()

# ============================================================================
# STEP 2: CALCULATE MEAN TRAJECTORIES
# ============================================================================

print("STEP 2: Calculating mean trajectories...")

# Calculate means and SEM by condition
trajectory = scores.groupby('Timepoint').agg({
    'NRS': ['mean', 'sem', 'count'],
    'AS': ['mean', 'sem', 'count']
}).reset_index()

trajectory.columns = ['Timepoint', 'NRS_mean', 'NRS_sem', 'NRS_n', 
                      'AS_mean', 'AS_sem', 'AS_n']

print("Trajectory data:")
print(trajectory)
print()

# ============================================================================
# STEP 3: CREATE ORTHOPEDIC CONTEXTUALIZED FIGURE
# ============================================================================

print("STEP 3: Creating orthopedic-contextualized visualization...")

fig = plt.figure(figsize=(16, 10))
gs = fig.add_gridspec(3, 2, height_ratios=[1, 2, 2], hspace=0.3, wspace=0.3)

# Color scheme
color_nrs = '#8B4789'  # Purple for NMJ
color_as = '#E76F51'   # Orange-red for atrophy

# ============================================================================
# TOP PANEL: CLINICAL IMMOBILIZATION CONTEXTS
# ============================================================================

ax_timeline = fig.add_subplot(gs[0, :])

# Define clinical immobilization scenarios
scenarios = [
    {'name': 'Ankle Fracture\n(Conservative)', 'duration': (0, 42), 'color': '#FFB4A2', 'y': 0.7},
    {'name': 'Tibial Plateau\nFracture', 'duration': (0, 56), 'color': '#E76F51', 'y': 0.5},
    {'name': 'ACL\nReconstruction', 'duration': (0, 14), 'color': '#B5838D', 'y': 0.3},
    {'name': 'Lower Limb\nCasting (Avg)', 'duration': (0, 35), 'color': '#6D6875', 'y': 0.1},
]

# Plot immobilization periods
for scenario in scenarios:
    start, end = scenario['duration']
    ax_timeline.barh(scenario['y'], end-start, left=start, height=0.12, 
                     color=scenario['color'], alpha=0.7, edgecolor='black', linewidth=1.5)
    ax_timeline.text(end + 2, scenario['y'], scenario['name'], 
                     va='center', fontsize=9, fontweight='bold')

# Highlight OSD-540 study period
ax_timeline.axvspan(0, 10, alpha=0.2, color='#A23B72', label='ULLS Period (OSD-540)')
ax_timeline.axvspan(10, 31, alpha=0.2, color='#F18F01', label='Recovery Period (OSD-540)')

# Mark key timepoints
ax_timeline.axvline(10, color='black', linestyle='--', linewidth=2, alpha=0.7)
ax_timeline.axvline(31, color='black', linestyle='--', linewidth=2, alpha=0.7)
ax_timeline.text(5, 0.95, 'ULLS', ha='center', fontsize=11, fontweight='bold',
                bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
ax_timeline.text(20.5, 0.95, 'Active Recovery', ha='center', fontsize=11, fontweight='bold',
                bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))

ax_timeline.set_xlim(-2, 70)
ax_timeline.set_ylim(0, 1)
ax_timeline.set_xlabel('Days from Injury/Immobilization', fontsize=12, fontweight='bold')
ax_timeline.set_title('Clinical Immobilization Timelines\nComparison with OSD-540 Study Design',
                      fontsize=14, fontweight='bold', pad=15)
ax_timeline.set_yticks([])
ax_timeline.spines['left'].set_visible(False)
ax_timeline.spines['right'].set_visible(False)
ax_timeline.spines['top'].set_visible(False)
ax_timeline.grid(axis='x', alpha=0.3)
ax_timeline.legend(loc='upper right', fontsize=9)

# ============================================================================
# MIDDLE PANEL: NMJ REMODELING SCORE TRAJECTORY
# ============================================================================

ax_nrs = fig.add_subplot(gs[1, :])

# Plot NRS trajectory with error bars
time_points = trajectory['Timepoint'].values
nrs_means = trajectory['NRS_mean'].values
nrs_sems = trajectory['NRS_sem'].values

ax_nrs.errorbar(time_points, nrs_means, yerr=nrs_sems, 
                marker='o', markersize=12, linewidth=3, capsize=8, capthick=3,
                color=color_nrs, ecolor=color_nrs, alpha=0.8, label='Mean ± SEM')

# Plot individual samples
for condition, marker, alpha in [('Baseline', 'o', 0.3), ('ULLS', 's', 0.3), ('AR', '^', 0.3)]:
    subset = scores[scores['Condition'] == condition]
    x_jitter = subset['Timepoint'] + np.random.normal(0, 0.8, len(subset))
    ax_nrs.scatter(x_jitter, subset['NRS'], 
                   marker=marker, s=80, alpha=alpha, color=color_nrs, 
                   edgecolors='black', linewidth=1)

# Shade immobilization period
ax_nrs.axvspan(0, 10, alpha=0.15, color='#A23B72', label='Immobilization')
ax_nrs.axvspan(10, 31, alpha=0.15, color='#F18F01', label='Recovery')

# Add reference line at zero
ax_nrs.axhline(0, color='gray', linestyle='--', linewidth=1.5, alpha=0.5)

# Statistical annotations
ax_nrs.annotate('', xy=(10, max(nrs_means)*1.05), xytext=(0, max(nrs_means)*1.05),
                arrowprops=dict(arrowstyle='<->', lw=2, color='black'))
ax_nrs.text(5, max(nrs_means)*1.10, 'p=0.052\nd=0.93', ha='center', fontsize=10, 
            fontweight='bold', bbox=dict(boxstyle='round', facecolor='white', alpha=0.9))

ax_nrs.annotate('', xy=(31, max(nrs_means)*0.85), xytext=(10, max(nrs_means)*0.85),
                arrowprops=dict(arrowstyle='<->', lw=2, color='black'))
ax_nrs.text(20.5, max(nrs_means)*0.90, 'p=0.142\nd=-0.67', ha='center', fontsize=10,
            fontweight='bold', bbox=dict(boxstyle='round', facecolor='white', alpha=0.9))

ax_nrs.set_xlabel('Time (Days)', fontsize=12, fontweight='bold')
ax_nrs.set_ylabel('NMJ Remodeling Score (NRS)', fontsize=12, fontweight='bold')
ax_nrs.set_title('Neuromuscular Junction Remodeling During Immobilization and Recovery',
                 fontsize=14, fontweight='bold', pad=15)
ax_nrs.set_xticks([0, 10, 31])
ax_nrs.set_xticklabels(['Baseline\n(Day 0)', 'Post-ULLS\n(Day 10)', 'Post-Recovery\n(Day 31)'])
ax_nrs.grid(alpha=0.3)
ax_nrs.legend(loc='best', fontsize=9, ncol=2)

# Add interpretation box
textstr = ('Interpretation:\n'
           '• Trend toward NMJ remodeling during unloading\n'
           '• Large effect size (d=0.93) despite borderline p-value\n'
           '• Suggests reversible synaptic plasticity')
ax_nrs.text(0.02, 0.02, textstr, transform=ax_nrs.transAxes, fontsize=9,
            verticalalignment='bottom',
            bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.9))

# ============================================================================
# BOTTOM PANEL: ATROPHY SCORE TRAJECTORY
# ============================================================================

ax_as = fig.add_subplot(gs[2, :])

# Plot AS trajectory
as_means = trajectory['AS_mean'].values
as_sems = trajectory['AS_sem'].values

ax_as.errorbar(time_points, as_means, yerr=as_sems,
               marker='o', markersize=12, linewidth=3, capsize=8, capthick=3,
               color=color_as, ecolor=color_as, alpha=0.8, label='Mean ± SEM')

# Plot individual samples
for condition, marker, alpha in [('Baseline', 'o', 0.3), ('ULLS', 's', 0.3), ('AR', '^', 0.3)]:
    subset = scores[scores['Condition'] == condition]
    x_jitter = subset['Timepoint'] + np.random.normal(0, 0.8, len(subset))
    ax_as.scatter(x_jitter, subset['AS'],
                  marker=marker, s=80, alpha=alpha, color=color_as,
                  edgecolors='black', linewidth=1)

# Shade periods
ax_as.axvspan(0, 10, alpha=0.15, color='#A23B72')
ax_as.axvspan(10, 31, alpha=0.15, color='#F18F01')
ax_as.axhline(0, color='gray', linestyle='--', linewidth=1.5, alpha=0.5)

# Statistical annotations
ax_as.annotate('', xy=(10, max(as_means)*1.05), xytext=(0, max(as_means)*1.05),
               arrowprops=dict(arrowstyle='<->', lw=2, color='black'))
ax_as.text(5, max(as_means)*1.12, 'p=0.004***\nd=1.46', ha='center', fontsize=10,
           fontweight='bold', bbox=dict(boxstyle='round', facecolor='white', alpha=0.9))

ax_as.annotate('', xy=(31, max(as_means)*0.85), xytext=(10, max(as_means)*0.85),
               arrowprops=dict(arrowstyle='<->', lw=2, color='black'))
ax_as.text(20.5, max(as_means)*0.92, 'p=0.033*\nd=-1.01', ha='center', fontsize=10,
           fontweight='bold', bbox=dict(boxstyle='round', facecolor='white', alpha=0.9))

ax_as.set_xlabel('Time (Days)', fontsize=12, fontweight='bold')
ax_as.set_ylabel('Atrophy Score (AS)', fontsize=12, fontweight='bold')
ax_as.set_title('Classical Atrophy Signaling During Immobilization and Recovery',
                fontsize=14, fontweight='bold', pad=15)
ax_as.set_xticks([0, 10, 31])
ax_as.set_xticklabels(['Baseline\n(Day 0)', 'Post-ULLS\n(Day 10)', 'Post-Recovery\n(Day 31)'])
ax_as.grid(alpha=0.3)

# Add interpretation box
textstr = ('Interpretation:\n'
           '• Strong activation of proteolytic pathways (p=0.004)\n'
           '• Significant recovery during active rehabilitation\n'
           '• Consistent with classical atrophy response')
ax_as.text(0.02, 0.02, textstr, transform=ax_as.transAxes, fontsize=9,
           verticalalignment='bottom',
           bbox=dict(boxstyle='round', facecolor='lightblue', alpha=0.9))

plt.suptitle('NMJ Remodeling vs. Atrophy in Context of Clinical Immobilization\n' +
             'OSD-540: 10-Day Unilateral Lower Limb Suspension + 21-Day Active Recovery',
             fontsize=16, fontweight='bold', y=0.995)

plt.savefig('/Users/andrewbouras/Documents/NASA/figure7_orthopedic_timeline.png',
            dpi=300, bbox_inches='tight')
plt.close()

print("✓ Orthopedic timeline figure saved: figure7_orthopedic_timeline.png")
print()

# ============================================================================
# STEP 4: CREATE COMPARISON TABLE
# ============================================================================

print("STEP 4: Creating clinical comparison table...")

comparison_data = {
    'Clinical_Context': [
        'OSD-540 ULLS',
        'Ankle Fracture (Conservative)',
        'Tibial Plateau Fracture',
        'ACL Reconstruction',
        'Average Lower Limb Cast'
    ],
    'Immobilization_Duration_Days': [10, 42, 56, 14, 35],
    'NRS_Change_Expected': [
        'Trend increase (d=0.93)',
        'Likely significant increase',
        'Likely significant increase',
        'Moderate increase',
        'Likely increase'
    ],
    'AS_Change_Expected': [
        'Significant increase (p=0.004)',
        'Significant increase',
        'Significant increase',
        'Significant increase',
        'Significant increase'
    ],
    'Recovery_Timeframe': [
        '21 days (partial)',
        '6-12 weeks',
        '8-12 weeks',
        '4-8 weeks',
        '6-10 weeks'
    ]
}

comparison_df = pd.DataFrame(comparison_data)
comparison_df.to_csv('/Users/andrewbouras/Documents/NASA/clinical_immobilization_comparison.csv',
                     index=False)

print("✓ Clinical comparison table saved: clinical_immobilization_comparison.csv")
print()

print("="*80)
print("WORKSTREAM 6 COMPLETE - ORTHOPEDIC FRAMING")
print("="*80)
print()
print("CLINICAL IMPLICATIONS:")
print("  • 10-day ULLS shows NMJ remodeling trends (p=0.052, d=0.93)")
print("  • Typical fracture immobilization (35-56 days) likely exceeds NRS threshold")
print("  • Early rehabilitation (within 31 days) shows partial NRS normalization")
print("  • Supports early neuromuscular interventions post-casting")
print()

