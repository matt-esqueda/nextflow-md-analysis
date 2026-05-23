/*
========================================================================================
    EXTRACT_SNAPSHOTS Process
========================================================================================
    Extracts evenly-spaced snapshots from MD trajectory for MM-GBSA analysis
    
    Input:  tuple(variant, replicate, trajectory_dir)
    Output: Multi-structure file with extracted frames
========================================================================================
*/

process EXTRACT_SNAPSHOTS {
    label 'process_low'
    tag "$variant | rep$replicate"
    
    input:
    tuple val(variant), val(replicate), path(trajectory_dir)
    
    output:
    tuple val(variant), val(replicate), path("${variant}_rep${replicate}_snapshots.maegz"), emit: snapshots
    path "${variant}_rep${replicate}_extract.log", emit: log
    
    script:
    def num_snapshots = params.mmgbsa_snapshots
    """
    #!/bin/bash
    set -euo pipefail
    
    echo "============================================"
    echo "Extract Snapshots"
    echo "============================================"
    echo "Variant:      ${variant}"
    echo "Replicate:    ${replicate}"
    echo "Snapshots:    ${num_snapshots}"
    echo "============================================"
    
    if [ -z "\${SCHRODINGER:-}" ]; then
        echo "ERROR: SCHRODINGER environment variable not set"
        exit 1
    fi
    
    # Find trajectory files
    CMS_FILE=\$(find ${trajectory_dir} -name "*-out.cms" -type f | head -n 1)
    
    if [ -z "\${CMS_FILE}" ]; then
        echo "ERROR: No output .cms file found"
        exit 1
    fi
    
    echo "Extracting ${num_snapshots} frames..."
    
    # Use trj_extract.py to get evenly spaced frames
    \${SCHRODINGER}/run trj_extract.py \\
        -n ${num_snapshots} \\
        -s 1 \\
        \${CMS_FILE} \\
        ${variant}_rep${replicate}_snapshots.maegz \\
        2>&1 | tee ${variant}_rep${replicate}_extract.log
    
    if [ ! -f "${variant}_rep${replicate}_snapshots.maegz" ]; then
        echo "ERROR: Snapshot extraction failed"
        exit 1
    fi
    
    SIZE=\$(du -h ${variant}_rep${replicate}_snapshots.maegz | cut -f1)
    echo ""
    echo "Snapshot Extraction Complete"
    echo "Output: ${variant}_rep${replicate}_snapshots.maegz (\${SIZE})"
    """
}
