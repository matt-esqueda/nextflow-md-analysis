#!/usr/bin/env python3
"""
Analyze hydrogen bond time series from SID output for antibody-antigen complex.

Usage:
    python analyze_hbonds.py <path_to_PL-Contacts_HBond.dat> <output_prefix>

Example:
    python analyze_hbonds.py /path/to/PL-Contacts_HBond.dat variant_rep1
"""

import sys
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from collections import defaultdict

sns.set_style("whitegrid")
sns.set_context("paper", font_scale=1.0)

def parse_hbond_data(filepath):
    df = pd.read_csv(filepath, delim_whitespace=True, skiprows=1, header=None,
                     names=['Frame', 'Residue', 'Chain', 'ResName', 'AtomName', 'LigandFragment', 'LigandAtomName'])
    df['Frame'] = pd.to_numeric(df['Frame'], errors='coerce')
    df['Residue'] = pd.to_numeric(df['Residue'], errors='coerce')
    for col in ['Chain', 'ResName', 'AtomName', 'LigandFragment', 'LigandAtomName']:
        df[col] = df[col].str.strip()
    df = df.dropna()
    df['Time_ns'] = df['Frame'] * 0.1
    df['HBond_ID'] = (df['Chain'] + ':' + df['ResName'] + '_' + df['Residue'].astype(int).astype(str) + ':' + 
                      df['AtomName'] + ' <-> ' + df['LigandFragment'] + ':' + df['LigandAtomName'])
    df['Residue_ID'] = df['Chain'] + ':' + df['ResName'] + '_' + df['Residue'].astype(int).astype(str)
    return df

def calculate_occupancy(df, total_frames):
    hbond_counts = df.groupby('HBond_ID').size()
    occupancy = (hbond_counts / total_frames * 100).sort_values(ascending=False)
    hbond_info = df.groupby('HBond_ID').first()[['Chain', 'ResName', 'Residue', 'AtomName', 'LigandFragment', 'LigandAtomName']]
    hbond_info['Occupancy_%'] = occupancy
    hbond_info['Frames_present'] = hbond_counts
    hbond_info['Residue_ID'] = hbond_info['Chain'] + ':' + hbond_info['ResName'] + '_' + hbond_info['Residue'].astype(int).astype(str)
    return hbond_info.reset_index()

def filter_by_occupancy(hbond_info, min_occupancy=50.0):
    return hbond_info[hbond_info['Occupancy_%'] >= min_occupancy].copy()

def create_hbond_timeseries(df, hbond_ids, total_frames):
    n_frames = total_frames
    n_hbonds = len(hbond_ids)
    timeseries = np.zeros((n_frames, n_hbonds), dtype=int)
    for idx, hbond_id in enumerate(hbond_ids):
        frames = df[df['HBond_ID'] == hbond_id]['Frame'].values.astype(int)
        timeseries[frames, idx] = 1
    return timeseries

def plot_hbond_occupancy_bar(hbond_info, output_prefix, threshold_label="stable"):
    fig, ax = plt.subplots(figsize=(12, max(6, len(hbond_info) * 0.3)))
    hbond_info_sorted = hbond_info.sort_values('Occupancy_%', ascending=True)
    labels = [f"{row['Residue_ID']} -> {row['LigandFragment']}" for _, row in hbond_info_sorted.iterrows()]
    colors = plt.cm.viridis(np.linspace(0.3, 0.9, len(labels)))
    y_pos = np.arange(len(labels))
    ax.barh(y_pos, hbond_info_sorted['Occupancy_%'], color=colors, alpha=0.8, edgecolor='black')
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlabel('Occupancy (%)', fontsize=12)
    ax.set_title(f'H-Bond Occupancy ({threshold_label.capitalize()} Contacts)', fontsize=13, fontweight='bold')
    ax.axvline(x=50, color='red', linestyle='--', linewidth=1, alpha=0.5, label='50% threshold')
    ax.legend(fontsize=9)
    ax.grid(True, alpha=0.3, axis='x')
    plt.tight_layout()
    png_path = f'../plots/hbonds/{output_prefix}_hbond_occupancy_{threshold_label}.png'
    pdf_path = f'../plots/hbonds/{output_prefix}_hbond_occupancy_{threshold_label}.pdf'
    plt.savefig(png_path, dpi=300, bbox_inches='tight')
    plt.savefig(pdf_path, bbox_inches='tight')
    print(f"[+] H-bond occupancy plot saved: {png_path}")
    plt.close()

def plot_hbond_timeseries(df, hbond_info, output_prefix, total_frames, max_hbonds=15):
    top_hbonds = hbond_info.nlargest(min(max_hbonds, len(hbond_info)), 'Occupancy_%')
    timeseries = create_hbond_timeseries(df, top_hbonds['HBond_ID'].values, total_frames)
    labels = [f"{row['Chain']}:{row['ResName']}{int(row['Residue'])} -> {row['LigandFragment']}" for _, row in top_hbonds.iterrows()]
    fig, ax = plt.subplots(figsize=(14, max(6, len(labels) * 0.4)))
    subsample = 10
    timeseries_sub = timeseries[::subsample, :]
    time_points = np.arange(0, total_frames, subsample) * 0.1
    im = ax.imshow(timeseries_sub.T, aspect='auto', cmap='RdYlGn', interpolation='nearest', vmin=0, vmax=1)
    ax.set_yticks(np.arange(len(labels)))
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlabel('Time (ns)', fontsize=12)
    ax.set_title('H-Bond Presence Over Time (Top Stable Contacts)', fontsize=13, fontweight='bold')
    n_ticks = 10
    tick_positions = np.linspace(0, len(time_points)-1, n_ticks)
    tick_labels = [f'{time_points[int(pos)]:.0f}' for pos in tick_positions]
    ax.set_xticks(tick_positions)
    ax.set_xticklabels(tick_labels)
    cbar = plt.colorbar(im, ax=ax)
    cbar.set_label('H-bond Present', fontsize=11)
    cbar.set_ticks([0, 1])
    cbar.set_ticklabels(['No', 'Yes'])
    equil_frame_sub = int(500 / subsample)
    if equil_frame_sub < len(time_points):
        ax.axvline(x=equil_frame_sub, color='blue', linestyle='--', linewidth=1.5, alpha=0.7, label='Equilibration (50 ns)')
        ax.legend(fontsize=9, loc='upper right')
    plt.tight_layout()
    png_path = f'../plots/hbonds/{output_prefix}_hbond_timeseries.png'
    pdf_path = f'../plots/hbonds/{output_prefix}_hbond_timeseries.pdf'
    plt.savefig(png_path, dpi=300, bbox_inches='tight')
    plt.savefig(pdf_path, bbox_inches='tight')
    print(f"[+] H-bond time series plot saved: {png_path}")
    plt.close()

def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    input_file = sys.argv[1]
    output_prefix = sys.argv[2]
    if not os.path.exists(input_file):
        print(f"ERROR: Input file not found: {input_file}")
        sys.exit(1)
    print(f"\n{'='*70}\nH-BOND ANALYSIS - Antibody-Antigen Complex\n{'='*70}")
    print(f"Input: {input_file}\nOutput prefix: {output_prefix}\n{'='*70}\n")
    df = parse_hbond_data(input_file)
    total_frames = int(df['Frame'].max()) + 1
    print(f"[+] Loaded {len(df)} H-bond observations across {total_frames} frames ({total_frames * 0.1:.1f} ns)")
    hbond_info_all = calculate_occupancy(df, total_frames)
    hbond_info_stable = filter_by_occupancy(hbond_info_all, min_occupancy=50.0)
    hbond_info_moderate = hbond_info_all[(hbond_info_all['Occupancy_%'] >= 25.0) & (hbond_info_all['Occupancy_%'] < 50.0)]
    print(f"\nStable H-bonds (>=50%): {len(hbond_info_stable)}")
    print(f"Moderate H-bonds (25-50%): {len(hbond_info_moderate)}")
    print("\nGenerating plots...")
    if len(hbond_info_stable) > 0:
        plot_hbond_occupancy_bar(hbond_info_stable, output_prefix, "stable")
        plot_hbond_timeseries(df, hbond_info_stable, output_prefix, total_frames)
    if len(hbond_info_moderate) > 0:
        plot_hbond_occupancy_bar(hbond_info_moderate, output_prefix, "moderate")
    print("\nSaving data...")
    hbond_info_stable.to_csv(f'../results/hbonds/{output_prefix}_hbonds_stable.csv', index=False)
    hbond_info_moderate.to_csv(f'../results/hbonds/{output_prefix}_hbonds_moderate.csv', index=False)
    print(f"[+] Saved: stable ({len(hbond_info_stable)}), moderate ({len(hbond_info_moderate)})")
    print("\n" + "="*70)
    print("H-BOND ANALYSIS SUMMARY")
    print("="*70)
    print(f"\nStable H-bonds (>=50%): {len(hbond_info_stable)}")
    if len(hbond_info_stable) > 0:
        print(f"Mean occupancy: {hbond_info_stable['Occupancy_%'].mean():.1f}%")
        print("\nTop 5 most stable:")
        for _, row in hbond_info_stable.nlargest(5, 'Occupancy_%').iterrows():
            print(f"  {row['Residue_ID']} -> {row['LigandFragment']}: {row['Occupancy_%']:.1f}%")
    print(f"\nModerate H-bonds (25-50%): {len(hbond_info_moderate)}")
    print("="*70 + "\n")
    print("[+] H-BOND ANALYSIS COMPLETE!\n")

if __name__ == '__main__':
    main()