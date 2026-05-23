/*
========================================================================================
    TRAJECTORY_RG Process
========================================================================================
    Analyzes radius of gyration (ligand compactness) from MD trajectory
========================================================================================
*/

process TRAJECTORY_RG {
    label 'trajectory_analysis'
    tag "$variant | rep$replicate"
    
    input:
    tuple val(variant), val(replicate), path(trajectory_dir)
    
    output:
    tuple val(variant), val(replicate), path("${variant}_rep${replicate}_rg.csv"), emit: results
    path "${variant}_rep${replicate}_rg_*.png", emit: plots, optional: true
    
    script:
    """
    #!/bin/bash
    set -euo pipefail
    
    echo "Running Rg analysis for ${variant} rep${replicate}..."
    
    RG_FILE=\$(find ${trajectory_dir} -name "*L-Properties.dat" | head -n 1)
    
    if [ -z "\${RG_FILE}" ]; then
        echo "ERROR: Ligand properties file not found"
        exit 1
    fi
    
    echo "Found Rg file: \${RG_FILE}"
    
    analyze_rg.py \${RG_FILE} ${variant}_rep${replicate}
    
    if [ -f "${variant}_rep${replicate}_rg_analysis.csv" ]; then
        mv ${variant}_rep${replicate}_rg_analysis.csv ${variant}_rep${replicate}_rg.csv
    fi
    
    echo "Rg analysis complete"
    """
}
