#!/usr/bin/env python3 
"""
Analyze RMSD data from SID output for antibody-antigen MD trajectories.

Usage:
    python analyze_rmsd.py <path_to_PL_RMSD.dat> <output_prefix>

Example:
    python analyze_rmsd.py /path/to/variant_rep1_data/PL_RMSD.dat variant_rep1
"""

import sys
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# Set plotting style
sns.set_style("whitegrid")
sns.set_context("paper", font_scale=1.2)

def parse_rmsd_file(filepath):
    """
    Parse PL_RMSD.dat file from SID analysis.
    
    Args:
        filepath: Path to PL_RMSD.dat file
        
    Returns:
        pandas DataFrame with RMSD data
    """
    # Read file, treating lines starting with # as header
    df = pd.read_csv(filepath, delim_whitespace=True, skiprows=0)
    
    # Clean column names - remove # and strip whitespace
    df.columns = [col.replace('#', '').strip() for col in df.columns]
    
    # Convert frame number to time (100 ps per frame)
    # First column is frame# (or frame)
    frame_col = df.columns[0]  # Get first column name whatever it is
    df['Time_ns'] = df[frame_col] * 0.1  # Convert to nanoseconds
    
    return df

def calculate_equilibration_stats(df, equilibration_cutoff_ns=50.0):
    """
    Calculate RMSD statistics for equilibration vs production phases.
    
    Args:
        df: DataFrame with RMSD data
        equilibration_cutoff_ns: Time cutoff for production phase (default: last 50 ns)
        
    Returns:
        Dictionary with statistics
    """
    # Define production phase (last 50 ns)
    max_time = df['Time_ns'].max()
    production_start = max_time - equilibration_cutoff_ns
    
    production_df = df[df['Time_ns'] >= production_start]
    
    stats = {
        'Total_trajectory': {
            'duration_ns': max_time,
            'n_frames': len(df),
            'sampling_interval_ps': df['Time_ns'].diff().mean() * 1000
        },
        'Protein_Backbone_RMSD': {
            'overall_mean': df['Prot_Backbone'].mean(),
            'overall_std': df['Prot_Backbone'].std(),
            'overall_max': df['Prot_Backbone'].max(),
            'production_mean': production_df['Prot_Backbone'].mean(),
            'production_std': production_df['Prot_Backbone'].std(),
            'final_value': df['Prot_Backbone'].iloc[-1]
        },
        'Protein_CA_RMSD': {
            'overall_mean': df['Prot_CA'].mean(),
            'overall_std': df['Prot_CA'].std(),
            'overall_max': df['Prot_CA'].max(),
            'production_mean': production_df['Prot_CA'].mean(),
            'production_std': production_df['Prot_CA'].std(),
            'final_value': df['Prot_CA'].iloc[-1]
        },
        'Ligand_RMSD_vs_Protein': {
            'overall_mean': df['Lig_wrt_Protein'].mean(),
            'overall_std': df['Lig_wrt_Protein'].std(),
            'overall_max': df['Lig_wrt_Protein'].max(),
            'production_mean': production_df['Lig_wrt_Protein'].mean(),
            'production_std': production_df['Lig_wrt_Protein'].std(),
            'final_value': df['Lig_wrt_Protein'].iloc[-1]
        },
        'Ligand_RMSD_vs_Ligand': {
            'overall_mean': df['Lig_wrt_Ligand'].mean(),
            'overall_std': df['Lig_wrt_Ligand'].std(),
            'overall_max': df['Lig_wrt_Ligand'].max(),
            'production_mean': production_df['Lig_wrt_Ligand'].mean(),
            'production_std': production_df['Lig_wrt_Ligand'].std(),
            'final_value': df['Lig_wrt_Ligand'].iloc[-1]
        }
    }
    
    return stats, production_start

def assess_convergence(df, window_size=10):
    """
    Assess whether RMSD has converged using rolling statistics.
    
    Args:
        df: DataFrame with RMSD data
        window_size: Window size in ns for rolling average
        
    Returns:
        Dictionary with convergence assessment
    """
    # Calculate rolling mean for protein backbone RMSD
    frames_per_ns = 10  # Based on 100 ps sampling
    window_frames = int(window_size * frames_per_ns)
    
    # Use center=False to avoid NaN at edges
    df['Backbone_rolling_mean'] = df['Prot_Backbone'].rolling(window=window_frames, center=False).mean()
    df['Backbone_rolling_std'] = df['Prot_Backbone'].rolling(window=window_frames, center=False).std()
    
    # Check last 20 ns for convergence
    last_20ns = df[df['Time_ns'] >= df['Time_ns'].max() - 20].copy()
    
    # Remove any remaining NaN values
    last_20ns = last_20ns.dropna(subset=['Backbone_rolling_mean'])
    
    # Calculate drift
    if len(last_20ns) > 0:
        drift = last_20ns['Backbone_rolling_mean'].iloc[-1] - last_20ns['Backbone_rolling_mean'].iloc[0]
        avg_std = last_20ns['Backbone_rolling_std'].mean()
    else:
        drift = np.nan
        avg_std = np.nan
    
    convergence = {
        'rolling_mean_drift': drift,
        'rolling_std_last_20ns': avg_std,
        'is_converged': abs(drift) < 0.5 if not np.isnan(drift) else False,
        'convergence_note': 'Converged' if (not np.isnan(drift) and abs(drift) < 0.5) else 'Check manually'
    }
    
    return convergence

def plot_rmsd(df, output_prefix, production_start):
    """
    Generate RMSD plots.
    
    Args:
        df: DataFrame with RMSD data
        output_prefix: Prefix for output files
        production_start: Time when production phase starts (ns)
    """
    fig, axes = plt.subplots(2, 1, figsize=(12, 10))
    
    # Plot 1: Protein RMSD
    ax1 = axes[0]
    ax1.plot(df['Time_ns'], df['Prot_Backbone'], label='Backbone', linewidth=1.5, color='#2E86AB')
    ax1.plot(df['Time_ns'], df['Prot_CA'], label='CA', linewidth=1.5, color='#A23B72', alpha=0.7)
    
    # Add production phase shading
    ax1.axvspan(production_start, df['Time_ns'].max(), alpha=0.1, color='green', label='Production (last 50 ns)')
    
    ax1.set_xlabel('Time (ns)', fontsize=13)
    ax1.set_ylabel('RMSD (Angstrom)', fontsize=13)
    ax1.set_title('Protein RMSD vs Time', fontsize=14, fontweight='bold')
    ax1.legend(fontsize=11, loc='best')
    ax1.grid(True, alpha=0.3)
    
    # Plot 2: Ligand RMSD
    ax2 = axes[1]
    ax2.plot(df['Time_ns'], df['Lig_wrt_Protein'], label='Ligand (fit to Protein)', 
             linewidth=1.5, color='#F18F01')
    ax2.plot(df['Time_ns'], df['Lig_wrt_Ligand'], label='Ligand (fit to Ligand)', 
             linewidth=1.5, color='#C73E1D', alpha=0.7)
    
    # Add production phase shading
    ax2.axvspan(production_start, df['Time_ns'].max(), alpha=0.1, color='green', label='Production (last 50 ns)')
    
    ax2.set_xlabel('Time (ns)', fontsize=13)
    ax2.set_ylabel('RMSD (Angstrom)', fontsize=13)
    ax2.set_title('Ligand RMSD vs Time', fontsize=14, fontweight='bold')
    ax2.legend(fontsize=11, loc='best')
    ax2.grid(True, alpha=0.3)
    
    plt.tight_layout()
    
    # Save plot
    plot_path = f'../plots/rmsd/{output_prefix}_rmsd.png'
    plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    print(f"[+] RMSD plot saved: {plot_path}")
    
    # Also save as PDF for publication
    pdf_path = f'../plots/rmsd/{output_prefix}_rmsd.pdf'
    plt.savefig(pdf_path, bbox_inches='tight')
    print(f"[+] RMSD plot (PDF) saved: {pdf_path}")
    
    plt.close()

def save_statistics(stats, convergence, output_prefix):
    """
    Save statistics to CSV and print summary.
    
    Args:
        stats: Statistics dictionary
        convergence: Convergence assessment dictionary
        output_prefix: Prefix for output files
    """
    # Convert nested dict to DataFrame
    stats_records = []
    for category, metrics in stats.items():
        for metric, value in metrics.items():
            stats_records.append({
                'Category': category,
                'Metric': metric,
                'Value': value
            })
    
    stats_df = pd.DataFrame(stats_records)
    
    # Save to CSV
    stats_path = f'../results/rmsd/{output_prefix}_rmsd_stats.csv'
    stats_df.to_csv(stats_path, index=False)
    print(f"[+] Statistics saved: {stats_path}")
    
    # Print summary to console
    print("\n" + "="*70)
    print("RMSD ANALYSIS SUMMARY")
    print("="*70)
    
    print(f"\nTrajectory Duration: {stats['Total_trajectory']['duration_ns']:.2f} ns")
    print(f"Total Frames: {stats['Total_trajectory']['n_frames']}")
    print(f"Sampling Interval: {stats['Total_trajectory']['sampling_interval_ps']:.1f} ps")
    
    print("\n--- Protein Backbone RMSD ---")
    print(f"Production Mean +/- SD: {stats['Protein_Backbone_RMSD']['production_mean']:.3f} +/- {stats['Protein_Backbone_RMSD']['production_std']:.3f} Angstrom")
    print(f"Overall Range: {stats['Protein_Backbone_RMSD']['overall_max']:.3f} Angstrom")
    print(f"Final Value: {stats['Protein_Backbone_RMSD']['final_value']:.3f} Angstrom")
    
    print("\n--- Ligand RMSD (vs Protein) ---")
    print(f"Production Mean +/- SD: {stats['Ligand_RMSD_vs_Protein']['production_mean']:.3f} +/- {stats['Ligand_RMSD_vs_Protein']['production_std']:.3f} Angstrom")
    print(f"Overall Range: {stats['Ligand_RMSD_vs_Protein']['overall_max']:.3f} Angstrom")
    print(f"Final Value: {stats['Ligand_RMSD_vs_Protein']['final_value']:.3f} Angstrom")
    
    print("\n--- Convergence Assessment ---")
    print(f"Status: {convergence['convergence_note']}")
    if not np.isnan(convergence['rolling_mean_drift']):
        print(f"Rolling Mean Drift (last 20 ns): {convergence['rolling_mean_drift']:.3f} Angstrom")
        print(f"Average Rolling SD (last 20 ns): {convergence['rolling_std_last_20ns']:.3f} Angstrom")
    else:
        print("Rolling statistics: Unable to calculate (insufficient data)")
    
    print("="*70 + "\n")

def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    
    input_file = sys.argv[1]
    output_prefix = sys.argv[2]
    
    # Verify input file exists
    if not os.path.exists(input_file):
        print(f"ERROR: Input file not found: {input_file}")
        sys.exit(1)
    
    print(f"\n{'='*70}")
    print("RMSD ANALYSIS - Antibody-Antigen MD Trajectories")
    print(f"{'='*70}")
    print(f"Input file: {input_file}")
    print(f"Output prefix: {output_prefix}")
    print(f"{'='*70}\n")
    
    # Parse RMSD data
    print("Parsing RMSD data...")
    df = parse_rmsd_file(input_file)
    print(f"[+] Loaded {len(df)} frames ({df['Time_ns'].max():.2f} ns total)")
    
    # Calculate statistics
    print("\nCalculating statistics...")
    stats, production_start = calculate_equilibration_stats(df)
    print(f"[+] Production phase: {production_start:.1f} - {df['Time_ns'].max():.1f} ns")
    
    # Assess convergence
    print("\nAssessing convergence...")
    convergence = assess_convergence(df)
    
    # Generate plots
    print("\nGenerating plots...")
    plot_rmsd(df, output_prefix, production_start)
    
    # Save statistics
    print("\nSaving statistics...")
    save_statistics(stats, convergence, output_prefix)
    
    # Save time series data
    timeseries_path = f'../results/rmsd/{output_prefix}_rmsd_timeseries.csv'
    df.to_csv(timeseries_path, index=False)
    print(f"[+] Time series data saved: {timeseries_path}")
    
    print(f"\n{'='*70}")
    print("[+] RMSD ANALYSIS COMPLETE!")
    print(f"{'='*70}\n")

if __name__ == '__main__':
    main()