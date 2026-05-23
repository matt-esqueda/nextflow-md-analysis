/*
========================================================================================
    MMGBSA_ANALYSIS Process
========================================================================================
    Calculates binding free energies using MM-GBSA method
    
    Input:  tuple(variant, replicate, snapshots_file)
    Output: MM-GBSA results with binding energies
========================================================================================
*/

process MMGBSA_ANALYSIS {
    label 'process_medium'
    tag "$variant | rep$replicate"
    
    input:
    tuple val(variant), val(replicate), path(snapshots)
    
    output:
    tuple val(variant), val(replicate), path("${variant}_rep${replicate}_mmgbsa"), emit: results
    path "${variant}_rep${replicate}_mmgbsa.log", emit: log
    
    script:
    def jobname = "${variant}_rep${replicate}_mmgbsa"
    """
    #!/bin/bash
    set -euo pipefail
    
    echo "============================================"
    echo "MM-GBSA Analysis"
    echo "============================================"
    echo "Variant:      ${variant}"
    echo "Replicate:    ${replicate}"
    echo "Snapshots:    ${snapshots}"
    echo "============================================"
    
    if [ -z "\${SCHRODINGER:-}" ]; then
        echo "ERROR: SCHRODINGER environment variable not set"
        exit 1
    fi
    
    # Create MM-GBSA input file
    cat > mmgbsa.inp << 'INP_EOF'
COMPLEX_STRUC_FILE   ${snapshots}
LIGAND_ASL           "chain.name L"
RECEPTOR_ASL         "protein"
JOBNAME              ${jobname}
PRIME_MMGBSA         yes
USE_VSGB             2.0
ENTROPY              no
RESIDUE_BREAKDOWN    yes
INP_EOF
    
    echo "Running MM-GBSA analysis..."
    echo "  This may take 1-2 hours..."
    echo ""
    
    # Create output directory
    mkdir -p ${variant}_rep${replicate}_mmgbsa
    
    # Run MM-GBSA
    \${SCHRODINGER}/prime_mmgbsa \\
        -jobname ${jobname} \\
        mmgbsa.inp \\
        -WAIT \\
        -HOST localhost:1 \\
        -TMPLAUNCHDIR \\
        2>&1 | tee ${variant}_rep${replicate}_mmgbsa.log
    
    # Move outputs to organized directory
    if [ -d "${jobname}_out" ]; then
        mv ${jobname}_out/* ${variant}_rep${replicate}_mmgbsa/ 2>/dev/null || true
        rmdir ${jobname}_out 2>/dev/null || true
    fi
    
    mv ${jobname}*.csv ${variant}_rep${replicate}_mmgbsa/ 2>/dev/null || true
    mv ${jobname}*.maegz ${variant}_rep${replicate}_mmgbsa/ 2>/dev/null || true
    
    # Verify output
    RESULTS_FILE=\$(find ${variant}_rep${replicate}_mmgbsa -name "*mmgbsa.csv" -o -name "*prime_mmgbsa*.csv" | head -n 1)
    
    if [ -z "\${RESULTS_FILE}" ]; then
        echo "ERROR: MM-GBSA results CSV file not found"
        exit 1
    fi
    
    echo ""
    echo "MM-GBSA Analysis Complete"
    echo "Results: \${RESULTS_FILE}"
    """
}
