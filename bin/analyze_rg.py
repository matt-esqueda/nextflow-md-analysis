#!/usr/bin/env python3
"""
Analyze Radius of Gyration (Rg) from SID output for ligand.

Usage:
    python analyze_rg.py <path_to_L-Properties.dat> <output_prefix>

Example:
    python analyze_rg.py /path/to/L-Properties.dat variant_rep1
"""

import sys
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

sns.set_style("whitegrid")
sns.set_context("paper", font_scale=1.2)

def parse_rg_data(filepath):
    """Parse L-Properties.dat file from SID analysis."""
    df = pd.read_csv(filepath, delim_whitespace=True, skiprows=1, header=None)
    df.columns = ['Frame', 'RMSD', 'rGyr', 'intraHB', 'MolSA', 'SASA', 'PSA']
    
    # Convert to numeric
    for col in df.columns:
        df[col] = pd.to_numeric(df[col], errors='coerce')
    
    # Calculate time in ns (assuming 100 ps per frame based on typical SID output)
    df['Time_ns'] = df['Frame'] * 0.1
    
    return df

def calculate_rg_stats(df, equilibration_time_ns=50.0):
    """Calculate Rg statistics."""
    # Split into equilibration and production phases
    equil_df = df[df['Time_ns'] < equilibration_time_ns]
    prod_df = df[df['Time_ns'] >= equilibration_time_ns]
    
    stats = {
        'Full_trajectory': {
            'mean_rGyr': df['rGyr'].mean(),
            'std_rGyr': df['rGyr'].std(),
            'min_rGyr': df['rGyr'].min(),
            'max_rGyr': df['rGyr'].max(),
            'n_frames': len(df)
        },
        'Production': {
            'mean_rGyr': prod_df['rGyr'].mean(),
            'std_rGyr': prod_df['rGyr'].std(),
            'min_rGyr': prod_df['rGyr'].min(),
            'max_rGyr': prod_df['rGyr'].max(),
            'n_frames': len(prod_df)
        }
    }
    
    # Check for structural compaction/expansion trends
    # Calculate rolling mean to assess drift
    window_size = 100  # 10 ns window
    prod_df_copy = prod_df.copy()
    prod_df_copy['rolling_mean'] = prod_df_copy['rGyr'].rolling(window=window_size, center=True).mean()
    
    if len(prod_df_copy) > window_size:
        first_20ns = prod_df_copy[prod_df_copy['Time_ns'] <= equilibration_time_ns + 20]['rGyr'].mean()
        last_20ns = prod_df_copy[prod_df_copy['Time_ns'] >= df['Time_ns'].max() - 20]['rGyr'].mean()
        drift = last_20ns - first_20ns
        
        stats['Convergence'] = {
            'first_20ns_mean': first_20ns,
            'last_20ns_mean': last_20ns,
            'drift': drift,
            'converged': abs(drift) < 0.1  # < 0.1 Angstrom drift considered converged
        }
    
    return stats

def plot_rg_timeseries(df, output_prefix, equilibration_time_ns=50.0):
    """Generate Rg time series plot."""
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10))
    
    # Plot 1: Full time series
    ax1.plot(df['Time_ns'], df['rGyr'], linewidth=1, alpha=0.7, color='#2E86AB')
    
    # Add rolling mean
    window_size = 100
    rolling_mean = df['rGyr'].rolling(window=window_size, center=True).mean()
    ax1.plot(df['Time_ns'], rolling_mean, linewidth=2, color='#F18F01', label='10 ns Rolling Mean')
    
    # Mark equilibration cutoff
    ax1.axvline(x=equilibration_time_ns, color='red', linestyle='--', linewidth=1.5, 
                label=f'Equilibration ({equilibration_time_ns} ns)')
    
    # Calculate and show mean for production phase
    prod_df = df[df['Time_ns'] >= equilibration_time_ns]
    prod_mean = prod_df['rGyr'].mean()
    prod_std = prod_df['rGyr'].std()
    ax1.axhline(y=prod_mean, color='green', linestyle=':', linewidth=1.5, 
                label=f'Production Mean: {prod_mean:.2f} +/- {prod_std:.2f} Angstrom')
    ax1.fill_between(df['Time_ns'], prod_mean - prod_std, prod_mean + prod_std, 
                     alpha=0.2, color='green')
    
    ax1.set_xlabel('Time (ns)', fontsize=13)
    ax1.set_ylabel('Radius of Gyration (Angstrom)', fontsize=13)
    ax1.set_title('Ligand Radius of Gyration Over Time', fontsize=14, fontweight='bold')
    ax1.legend(fontsize=11, loc='best')
    ax1.grid(True, alpha=0.3)
    
    # Plot 2: Distribution (production phase only)
    ax2.hist(prod_df['rGyr'], bins=50, color='#2E86AB', alpha=0.7, edgecolor='black')
    ax2.axvline(x=prod_mean, color='red', linestyle='--', linewidth=2, 
                label=f'Mean: {prod_mean:.2f} Angstrom')
    ax2.axvline(x=prod_mean - prod_std, color='orange', linestyle=':', linewidth=1.5)
    ax2.axvline(x=prod_mean + prod_std, color='orange', linestyle=':', linewidth=1.5, 
                label=f'+/-1 SD: {prod_std:.2f} Angstrom')
    
    ax2.set_xlabel('Radius of Gyration (Angstrom)', fontsize=13)
    ax2.set_ylabel('Frequency', fontsize=13)
    ax2.set_title('Rg Distribution (Production Phase)', fontsize=14, fontweight='bold')
    ax2.legend(fontsize=11, loc='best')
    ax2.grid(True, alpha=0.3, axis='y')
    
    plt.tight_layout()
    
    # Save plots
    png_path = f'../plots/rg/{output_prefix}_rg.png'
    pdf_path = f'../plots/rg/{output_prefix}_rg.pdf'
    plt.savefig(png_path, dpi=300, bbox_inches='tight')
    plt.savefig(pdf_path, bbox_inches='tight')
    print(f"[+] Rg plots saved: {png_path}, {pdf_path}")
    plt.close()

def save_statistics(stats, output_prefix):
    """Save statistics and print summary."""
    # Convert stats to DataFrame
    records = []
    for phase, metrics in stats.items():
        for metric, value in metrics.items():
            records.append({
                'Phase': phase,
                'Metric': metric,
                'Value': value
            })
    
    df = pd.DataFrame(records)
    stats_path = f'../results/rg/{output_prefix}_rg_stats.csv'
    df.to_csv(stats_path, index=False)
    print(f"[+] Statistics saved: {stats_path}")
    
    # Print summary
    print("\n" + "="*70)
    print("RADIUS OF GYRATION (Rg) ANALYSIS SUMMARY")
    print("="*70)
    
    print("\n--- Production Phase (Last 50 ns) ---")
    print(f"Mean Rg: {stats['Production']['mean_rGyr']:.3f} +/- {stats['Production']['std_rGyr']:.3f} Angstrom")
    print(f"Range: {stats['Production']['min_rGyr']:.3f} - {stats['Production']['max_rGyr']:.3f} Angstrom")
    print(f"Frames analyzed: {stats['Production']['n_frames']}")
    
    if 'Convergence' in stats:
        print("\n--- Convergence Assessment ---")
        print(f"First 20 ns mean: {stats['Convergence']['first_20ns_mean']:.3f} Angstrom")
        print(f"Last 20 ns mean: {stats['Convergence']['last_20ns_mean']:.3f} Angstrom")
        print(f"Drift: {stats['Convergence']['drift']:.3f} Angstrom")
        status = "CONVERGED" if stats['Convergence']['converged'] else "NOT CONVERGED"
        print(f"Status: {status}")
    
    print("\n" + "="*70)
    print("\nINTERPRETATION:")
    print("- Rg measures the 'compactness' of the ligand")
    print("- Lower Rg = more compact/folded structure")
    print("- Higher Rg = more extended/open structure")
    print("- Low std dev = rigid, stable conformation")
    print("- High std dev = flexible, breathing structure")
    print("="*70 + "\n")

def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    
    input_file = sys.argv[1]
    output_prefix = sys.argv[2]
    
    # Verify file exists
    if not os.path.exists(input_file):
        print(f"ERROR: Input file not found: {input_file}")
        sys.exit(1)
    
    print(f"\n{'='*70}")
    print("RADIUS OF GYRATION (Rg) ANALYSIS - Ligand")
    print(f"{'='*70}")
    print(f"Input file: {input_file}")
    print(f"Output prefix: {output_prefix}")
    print(f"{'='*70}\n")
    
    # Parse data
    print("Parsing Rg data...")
    df = parse_rg_data(input_file)
    print(f"[+] Loaded {len(df)} frames ({df['Time_ns'].max():.1f} ns trajectory)")
    
    # Calculate statistics
    print("\nCalculating statistics...")
    stats = calculate_rg_stats(df)
    
    # Generate plots
    print("\nGenerating plots...")
    plot_rg_timeseries(df, output_prefix)
    
    # Save statistics and timeseries data
    print("\nSaving data...")
    save_statistics(stats, output_prefix)
    
    # Save time series
    timeseries_path = f'../results/rg/{output_prefix}_rg_timeseries.csv'
    df[['Time_ns', 'rGyr']].to_csv(timeseries_path, index=False)
    print(f"[+] Time series saved: {timeseries_path}")
    
    print(f"\n{'='*70}")
    print("[+] Rg ANALYSIS COMPLETE!")
    print(f"{'='*70}\n")

if __name__ == '__main__':
    main()