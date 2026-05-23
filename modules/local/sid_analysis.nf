/*
========================================================================================
    SID_ANALYSIS Process
========================================================================================
    Analyzes protein-ligand interactions using Simulation Interaction Diagram
    
    Extracts:
    - Hydrogen bonds
    - Hydrophobic contacts
    - Water-mediated bridges
    
    Input:  tuple(variant, replicate, trajectory_dir)
    Output: SID analysis results directory
========================================================================================
*/

process SID_ANALYSIS {
    label 'process_medium'
    tag "$variant | rep$replicate"
    
    input:
    tuple val(variant), val(replicate), path(trajectory_dir)
    
    output:
    tuple val(variant), val(replicate), path("${variant}_rep${replicate}_sid"), emit: results
    path "${variant}_rep${replicate}_sid.log", emit: log
    
    script:
    def jobname = "${variant}_rep${replicate}_sid"
    """
    #!/bin/bash
    set -euo pipefail
    
    echo "============================================"
    echo "SID Analysis"
    echo "============================================"
    echo "Variant:      ${variant}"
    echo "Replicate:    ${replicate}"
    echo "Trajectory:   ${trajectory_dir}"
    echo "============================================"
    
    # Validate Schrödinger
    if [ -z "\${SCHRODINGER:-}" ]; then
        echo "ERROR: SCHRODINGER environment variable not set"
        exit 1
    fi
    
    # Find trajectory files
    TRAJ_SUBDIR=\$(find ${trajectory_dir} -name "*_trj" -type d | head -n 1)
    CMS_FILE=\$(find ${trajectory_dir} -name "*-out.cms" -type f | head -n 1)
    
    if [ -z "\${CMS_FILE}" ]; then
        echo "ERROR: No output .cms file found in ${trajectory_dir}"
        exit 1
    fi
    
    echo "Found trajectory: \${TRAJ_SUBDIR}"
    echo "Found CMS file: \${CMS_FILE}"
    echo ""
    
    # Create output directory
    mkdir -p ${variant}_rep${replicate}_sid
    
    # Run SID analysis using analyze_trajectory.py
    echo "Running SID analysis..."
    
    \${SCHRODINGER}/run analyze_trajectory.py \\
        \${CMS_FILE} \\
        -sid \\
        -lig-asl "chain.name L" \\
        -rec-asl "protein" \\
        -out ${variant}_rep${replicate}_sid/${jobname} \\
        2>&1 | tee ${variant}_rep${replicate}_sid.log
    
    # Verify output files exist
    if [ ! -d "${variant}_rep${replicate}_sid" ] || [ -z "\$(ls -A ${variant}_rep${replicate}_sid 2>/dev/null)" ]; then
        echo "ERROR: SID analysis produced no output files"
        exit 1
    fi
    
    echo ""
    echo "SID Analysis Complete"
    echo "Output: ${variant}_rep${replicate}_sid/"
    """
}
