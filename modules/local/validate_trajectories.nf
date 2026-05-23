/*
========================================================================================
    VALIDATE_TRAJECTORIES Process
========================================================================================
    Validates MD trajectory completeness and integrity
    
    Checks:
    - Required number of replicates present
    - Trajectory files exist and are non-empty
    - Optional: File size validation
    
    Input:  tuple(variant, [replicates], [trajectory_dirs])
    Output: tuple(variant, [replicates], [trajectory_dirs]) - validated
========================================================================================
*/

process VALIDATE_TRAJECTORIES {
    tag "$variant"
    label 'process_low'
    
    input:
    tuple val(variant), val(replicates), path(traj_dirs)
    
    output:
    tuple val(variant), val(replicates), path(traj_dirs), emit: valid
    
    script:
    def expected = params.min_replicates
    def found = replicates.size()
    def strict = params.require_complete_triplicates
    """
    #!/usr/bin/env python3
    import sys
    from pathlib import Path
    
    variant = "${variant}"
    expected = ${expected}
    found = ${found}
    strict = ${strict}
    
    print(f"{'='*60}")
    print(f"Validating {variant}")
    print(f"{'='*60}")
    print(f"Replicates found: {found}/{expected}")
    
    # Check replicate count
    if strict and found < expected:
        print(f"ERROR: {variant} missing replicates ({found}/{expected})")
        print("  Use --permissive_mode to analyze incomplete data")
        sys.exit(1)
    elif found < expected:
        print(f"WARNING: {variant} has incomplete triplicates ({found}/{expected})")
    
    # Check each trajectory directory
    traj_dirs = "${traj_dirs}".split()
    
    for i, traj_dir in enumerate(traj_dirs, 1):
        traj_path = Path(traj_dir)
        
        if not traj_path.exists():
            print(f"ERROR: Trajectory directory missing: {traj_dir}")
            sys.exit(1)
        
        # Check for trajectory subdirectory
        traj_subdir = list(traj_path.glob("*_trj"))
        
        if not traj_subdir:
            print(f"ERROR: No *_trj directory in {traj_dir}")
            sys.exit(1)
        
        # Check for clickme.dtr (main trajectory file)
        clickme = list(traj_subdir[0].glob("clickme.dtr"))
        
        if not clickme:
            print(f"ERROR: Missing clickme.dtr in {traj_subdir[0]}")
            sys.exit(1)
        
        size_mb = clickme[0].stat().st_size / 1e6
        
        if size_mb < 10:
            print(f"WARNING: Rep {i} trajectory suspiciously small ({size_mb:.1f} MB)")
        else:
            print(f"✓ Rep {i}: {size_mb:.1f} MB")
    
    print(f"{'='*60}")
    print(f"✓ {variant} validation passed ({found} replicates)")
    print(f"{'='*60}")
    """
}
