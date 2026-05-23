/*
========================================================================================
    TRAJECTORY_RMSD Process
========================================================================================
    Analyzes RMSD convergence and stability from MD trajectory
========================================================================================
*/

process TRAJECTORY_RMSD {
    label 'trajectory_analysis'
    tag "$variant | rep$replicate"
    
    input:
    tuple val(variant), val(replicate), path(trajectory_dir)
    
    output:
    tuple val(variant), val(replicate), path("${variant}_rep${replicate}_rmsd.csv"), emit: results
    path "${variant}_rep${replicate}_rmsd_*.png", emit: plots, optional: true
    
    script:
    """
    #!/bin/bash
    set -euo pipefail
    
    echo "Running RMSD analysis for ${variant} rep${replicate}..."
    
    RMSD_FILE=\$(find ${trajectory_dir} -name "*PL_RMSD.dat" -o -name "*RMSD.dat" | head -n 1)
    
    if [ -z "\${RMSD_FILE}" ]; then
        echo "ERROR: RMSD data file not found in ${trajectory_dir}"
        exit 1
    fi
    
    echo "Found RMSD file: \${RMSD_FILE}"
    
    analyze_rmsd.py \${RMSD_FILE} ${variant}_rep${replicate}
    
    if [ -f "${variant}_rep${replicate}_rmsd_analysis.csv" ]; then
        mv ${variant}_rep${replicate}_rmsd_analysis.csv ${variant}_rep${replicate}_rmsd.csv
    fi
    
    echo "RMSD analysis complete"
    """
}
