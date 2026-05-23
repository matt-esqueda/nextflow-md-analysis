/*
========================================================================================
    TRAJECTORY_HBONDS Process
========================================================================================
    Analyzes hydrogen bond occupancy and contacts from MD trajectory
========================================================================================
*/

process TRAJECTORY_HBONDS {
    label 'trajectory_analysis'
    tag "$variant | rep$replicate"
    
    input:
    tuple val(variant), val(replicate), path(trajectory_dir)
    
    output:
    tuple val(variant), val(replicate), path("${variant}_rep${replicate}_hbonds.csv"), emit: results
    path "${variant}_rep${replicate}_hbonds_*.png", emit: plots, optional: true
    
    script:
    """
    #!/bin/bash
    set -euo pipefail
    
    echo "Running H-bond analysis for ${variant} rep${replicate}..."
    
    HBOND_FILE=\$(find ${trajectory_dir} -name "*PL-Contacts_HBond.dat" | head -n 1)
    
    if [ -z "\${HBOND_FILE}" ]; then
        echo "ERROR: H-bond contact file not found"
        exit 1
    fi
    
    echo "Found H-bond file: \${HBOND_FILE}"
    
    analyze_hbonds.py \${HBOND_FILE} ${variant}_rep${replicate}
    
    if [ -f "${variant}_rep${replicate}_hbonds_analysis.csv" ]; then
        mv ${variant}_rep${replicate}_hbonds_analysis.csv ${variant}_rep${replicate}_hbonds.csv
    fi
    
    echo "H-bond analysis complete"
    """
}
