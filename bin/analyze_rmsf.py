#!/usr/bin/env python3
"""
Analyze RMSF data from SID output for antibody-antigen MD trajectories.

Usage:
    python analyze_rmsf.py <path_to_P_RMSF.dat> <path_to_L_RMSF.dat> <output_prefix>

Example:
    python analyze_rmsf.py /path/to/P_RMSF.dat /path/to/L_RMSF.dat variant_rep1
"""

import sys
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

sns.set_style("whitegrid")
sns.set_context("paper", font_scale=1.2)

def parse_protein_rmsf(filepath):
    """Parse P_RMSF.dat file from SID analysis."""
    df = pd.read_csv(filepath, delim_whitespace=True, skiprows=1, header=None, na_values=['n/a'])
    df.columns = ['Residue', 'Chain', 'ResName', 'LigandContact', 'CA', 'Backbone', 'Sidechain', 'All_Heavy', 'B-factor']
    df['Residue'] = pd.to_numeric(df['Residue'], errors='coerce')
    df['CA'] = pd.to_numeric(df['CA'], errors='coerce')
    df['Chain'] = df['Chain'].str.strip()
    df['ResName'] = df['ResName'].str.strip()
    df['LigandContact'] = df['LigandContact'].str.strip()
    df = df.dropna(subset=['CA'])
    return df

def parse_ligand_rmsf(filepath):
    """Parse L_RMSF.dat file from SID analysis."""
    df = pd.read_csv(filepath, delim_whitespace=True, skiprows=1, header=None, names=['Atom', 'wrt_Protein', 'wrt_Ligand'])
    df['Atom'] = pd.to_numeric(df['Atom'], errors='coerce')
    df['wrt_Protein'] = pd.to_numeric(df['wrt_Protein'], errors='coerce')
    df['wrt_Ligand'] = pd.to_numeric(df['wrt_Ligand'], errors='coerce')
    df = df.dropna()
    return df

def calculate_protein_rmsf_stats(df):
    """Calculate RMSF statistics for protein."""
    stats = {
        'Overall': {
            'mean_CA': df['CA'].mean(),
            'std_CA': df['CA'].std(),
            'max_CA': df['CA'].max(),
            'max_CA_residue': f"{df.loc[df['CA'].idxmax(), 'ResName']}_{df.loc[df['CA'].idxmax(), 'Chain']}"
        },
        'Heavy_Chain_A': {
            'mean_CA': df[df['Chain'] == 'A']['CA'].mean(),
            'std_CA': df[df['Chain'] == 'A']['CA'].std(),
            'n_residues': len(df[df['Chain'] == 'A'])
        },
        'Light_Chain_B': {
            'mean_CA': df[df['Chain'] == 'B']['CA'].mean(),
            'std_CA': df[df['Chain'] == 'B']['CA'].std(),
            'n_residues': len(df[df['Chain'] == 'B'])
        }
    }
    if 'LigandContact' in df.columns:
        interface = df[df['LigandContact'] == 'Yes']
        stats['Interface_residues'] = {
            'mean_CA': interface['CA'].mean() if len(interface) > 0 else 0,
            'count': len(interface)
        }
    return stats

def calculate_ligand_rmsf_stats(df):
    """Calculate RMSF statistics for ligand."""
    stats = {
        'Ligand_wrt_Protein': {
            'mean': df['wrt_Protein'].mean(),
            'std': df['wrt_Protein'].std(),
            'max': df['wrt_Protein'].max()
        },
        'Ligand_wrt_Ligand': {
            'mean': df['wrt_Ligand'].mean(),
            'std': df['wrt_Ligand'].std(),
            'max': df['wrt_Ligand'].max()
        }
    }
    return stats

def plot_protein_rmsf(df, output_prefix):
    """Generate protein RMSF plots."""
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 10))
    chain_a = df[df['Chain'] == 'A'].copy()
    chain_b = df[df['Chain'] == 'B'].copy()
    ax1.plot(chain_a['Residue'], chain_a['CA'], label='Heavy Chain (A)', linewidth=1.5, color='#2E86AB')
    ax1.plot(chain_b['Residue'], chain_b['CA'], label='Light Chain (B)', linewidth=1.5, color='#A23B72')
    if 'LigandContact' in df.columns:
        interface = df[df['LigandContact'] == 'Yes']
        if len(interface) > 0:
            ax1.scatter(interface['Residue'], interface['CA'], color='#F18F01', s=50, alpha=0.7, label='Interface Residues', zorder=3)
    ax1.set_xlabel('Residue Number', fontsize=13)
    ax1.set_ylabel('RMSF (Angstrom)', fontsize=13)
    ax1.set_title('Protein CA RMSF by Residue', fontsize=14, fontweight='bold')
    ax1.legend(fontsize=11, loc='best')
    ax1.grid(True, alpha=0.3)
    data_to_plot = [chain_a['CA'].dropna(), chain_b['CA'].dropna()]
    bp = ax2.boxplot(data_to_plot, labels=['Heavy Chain (A)', 'Light Chain (B)'], patch_artist=True, widths=0.6)
    bp['boxes'][0].set_facecolor('#2E86AB')
    bp['boxes'][1].set_facecolor('#A23B72')
    bp['boxes'][0].set_alpha(0.6)
    bp['boxes'][1].set_alpha(0.6)
    ax2.set_ylabel('RMSF (Angstrom)', fontsize=13)
    ax2.set_title('RMSF Distribution by Chain', fontsize=14, fontweight='bold')
    ax2.grid(True, alpha=0.3, axis='y')
    plt.tight_layout()
    png_path = f'../plots/rmsf/{output_prefix}_protein_rmsf.png'
    pdf_path = f'../plots/rmsf/{output_prefix}_protein_rmsf.pdf'
    plt.savefig(png_path, dpi=300, bbox_inches='tight')
    plt.savefig(pdf_path, bbox_inches='tight')
    print(f"[+] Protein RMSF plots saved: {png_path}, {pdf_path}")
    plt.close()

def plot_ligand_rmsf(df, output_prefix):
    """Generate ligand RMSF plot."""
    fig, ax = plt.subplots(figsize=(12, 6))
    ax.plot(df['Atom'], df['wrt_Protein'], label='Fit to Protein', linewidth=1.5, marker='o', markersize=3, color='#F18F01')
    ax.plot(df['Atom'], df['wrt_Ligand'], label='Fit to Ligand', linewidth=1.5, marker='s', markersize=3, alpha=0.7, color='#C73E1D')
    ax.set_xlabel('Atom Index', fontsize=13)
    ax.set_ylabel('RMSF (Angstrom)', fontsize=13)
    ax.set_title('Ligand Atom RMSF', fontsize=14, fontweight='bold')
    ax.legend(fontsize=11, loc='best')
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    png_path = f'../plots/rmsf/{output_prefix}_ligand_rmsf.png'
    pdf_path = f'../plots/rmsf/{output_prefix}_ligand_rmsf.pdf'
    plt.savefig(png_path, dpi=300, bbox_inches='tight')
    plt.savefig(pdf_path, bbox_inches='tight')
    print(f"[+] Ligand RMSF plots saved: {png_path}, {pdf_path}")
    plt.close()

def save_statistics(protein_stats, ligand_stats, output_prefix):
    """Save statistics and print summary."""
    protein_records = []
    for category, metrics in protein_stats.items():
        for metric, value in metrics.items():
            protein_records.append({'Category': category, 'Metric': metric, 'Value': value})
    protein_df = pd.DataFrame(protein_records)
    protein_path = f'../results/rmsf/{output_prefix}_protein_rmsf_stats.csv'
    protein_df.to_csv(protein_path, index=False)
    print(f"[+] Protein statistics saved: {protein_path}")
    ligand_records = []
    for category, metrics in ligand_stats.items():
        for metric, value in metrics.items():
            ligand_records.append({'Category': category, 'Metric': metric, 'Value': value})
    ligand_df = pd.DataFrame(ligand_records)
    ligand_path = f'../results/rmsf/{output_prefix}_ligand_rmsf_stats.csv'
    ligand_df.to_csv(ligand_path, index=False)
    print(f"[+] Ligand statistics saved: {ligand_path}")
    print("\n" + "="*70)
    print("RMSF ANALYSIS SUMMARY")
    print("="*70)
    print("\n--- Protein RMSF ---")
    print(f"Overall Mean CA RMSF: {protein_stats['Overall']['mean_CA']:.3f} +/- {protein_stats['Overall']['std_CA']:.3f} Angstrom")
    print(f"Maximum RMSF: {protein_stats['Overall']['max_CA']:.3f} Angstrom (at {protein_stats['Overall']['max_CA_residue']})")
    print(f"Heavy Chain (A) Mean: {protein_stats['Heavy_Chain_A']['mean_CA']:.3f} Angstrom ({protein_stats['Heavy_Chain_A']['n_residues']} residues)")
    print(f"Light Chain (B) Mean: {protein_stats['Light_Chain_B']['mean_CA']:.3f} Angstrom ({protein_stats['Light_Chain_B']['n_residues']} residues)")
    if 'Interface_residues' in protein_stats:
        print(f"Interface Residues: {protein_stats['Interface_residues']['count']} residues, Mean RMSF: {protein_stats['Interface_residues']['mean_CA']:.3f} Angstrom")
    print("\n--- Ligand RMSF ---")
    print(f"Mean RMSF (fit to Protein): {ligand_stats['Ligand_wrt_Protein']['mean']:.3f} +/- {ligand_stats['Ligand_wrt_Protein']['std']:.3f} Angstrom")
    print(f"Max RMSF (fit to Protein): {ligand_stats['Ligand_wrt_Protein']['max']:.3f} Angstrom")
    print(f"Mean RMSF (fit to Ligand): {ligand_stats['Ligand_wrt_Ligand']['mean']:.3f} +/- {ligand_stats['Ligand_wrt_Ligand']['std']:.3f} Angstrom")
    print(f"Max RMSF (fit to Ligand): {ligand_stats['Ligand_wrt_Ligand']['max']:.3f} Angstrom")
    print("="*70 + "\n")

def main():
    if len(sys.argv) != 4:
        print(__doc__)
        sys.exit(1)
    protein_file = sys.argv[1]
    ligand_file = sys.argv[2]
    output_prefix = sys.argv[3]
    if not os.path.exists(protein_file):
        print(f"ERROR: Protein RMSF file not found: {protein_file}")
        sys.exit(1)
    if not os.path.exists(ligand_file):
        print(f"ERROR: Ligand RMSF file not found: {ligand_file}")
        sys.exit(1)
    print(f"\n{'='*70}")
    print("RMSF ANALYSIS - Antibody-Antigen MD Trajectories")
    print(f"{'='*70}")
    print(f"Protein RMSF: {protein_file}")
    print(f"Ligand RMSF: {ligand_file}")
    print(f"Output prefix: {output_prefix}")
    print(f"{'='*70}\n")
    print("Parsing RMSF data...")
    protein_df = parse_protein_rmsf(protein_file)
    print(f"[+] Loaded protein RMSF: {len(protein_df)} residues")
    ligand_df = parse_ligand_rmsf(ligand_file)
    print(f"[+] Loaded ligand RMSF: {len(ligand_df)} atoms")
    print("\nCalculating statistics...")
    protein_stats = calculate_protein_rmsf_stats(protein_df)
    ligand_stats = calculate_ligand_rmsf_stats(ligand_df)
    print("\nGenerating plots...")
    plot_protein_rmsf(protein_df, output_prefix)
    plot_ligand_rmsf(ligand_df, output_prefix)
    print("\nSaving statistics...")
    save_statistics(protein_stats, ligand_stats, output_prefix)
    protein_df.to_csv(f'../results/rmsf/{output_prefix}_protein_rmsf.csv', index=False)
    ligand_df.to_csv(f'../results/rmsf/{output_prefix}_ligand_rmsf.csv', index=False)
    print(f"[+] Raw RMSF data saved")
    print(f"\n{'='*70}")
    print("[+] RMSF ANALYSIS COMPLETE!")
    print(f"{'='*70}\n")

if __name__ == '__main__':
    main()