/*
========================================================================================
    TRAJECTORY_RMSF Process
========================================================================================
    Analyzes per-residue flexibility (RMSF) from MD trajectory
========================================================================================
*/

process TRAJECTORY_RMSF {
    label 'trajectory_analysis'
    tag "$variant | rep$replicate"
    
    input:
    tuple val(variant), val(replicate), path(trajectory_dir)
    
    output:
    tuple val(variant), val(replicate), path("${variant}_rep${replicate}_rmsf.csv"), emit: results
    path "${variant}_rep${replicate}_rmsf_*.png", emit: plots, optional: true
    
    script:
    """
    #!/bin/bash
    set -euo pipefail
    
    echo "Running RMSF analysis for ${variant} rep${replicate}..."
    
    PROTEIN_RMSF=\$(find ${trajectory_dir} -name "*P_RMSF.dat" | head -n 1)
    LIGAND_RMSF=\$(find ${trajectory_dir} -name "*L_RMSF.dat" | head -n 1)
    
    if [ -z "\${PROTEIN_RMSF}" ] || [ -z "\${LIGAND_RMSF}" ]; then
        echo "ERROR: RMSF data files not found"
        exit 1
    fi
    
    echo "Found protein RMSF: \${PROTEIN_RMSF}"
    echo "Found ligand RMSF: \${LIGAND_RMSF}"
    
    analyze_rmsf.py \${PROTEIN_RMSF} \${LIGAND_RMSF} ${variant}_rep${replicate}
    
    if [ -f "${variant}_rep${replicate}_rmsf_analysis.csv" ]; then
        mv ${variant}_rep${replicate}_rmsf_analysis.csv ${variant}_rep${replicate}_rmsf.csv
    fi
    
    echo "RMSF analysis complete"
    """
}
