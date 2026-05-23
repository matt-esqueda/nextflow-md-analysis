/*
========================================================================================
    MD_PRODUCTION Process
========================================================================================
    Runs molecular dynamics production simulations using Schrödinger Desmond
    
    Input:  tuple(variant_name, replicate_num, random_seed, system_cms)
    Output: MD trajectory directory with all simulation files
========================================================================================
*/

process MD_PRODUCTION {
    label 'gpu_long'
    tag "$variant_name | rep$replicate | seed=$seed"
    
    input:
    tuple val(variant_name), val(replicate), val(seed), path(system_cms)
    
    output:
    tuple val(variant_name), val(replicate), path("${variant_name}_holo_rep${replicate}_*"), emit: trajectory
    path "${variant_name}_rep${replicate}_md.log", emit: log
    
    script:
    def jobname = "${variant_name}_holo_rep${replicate}"
    def sim_time_ps = params.md_time_ns * 1000
    """
    #!/bin/bash
    set -euo pipefail
    
    echo "============================================"
    echo "MD Production Simulation"
    echo "============================================"
    echo "Variant:      ${variant_name}"
    echo "Replicate:    ${replicate}"
    echo "Seed:         ${seed}"
    echo "Simulation:   ${params.md_time_ns} ns"
    echo "============================================"
    
    if [ -z "\${SCHRODINGER:-}" ]; then
        echo "ERROR: SCHRODINGER environment variable not set"
        exit 1
    fi
    
    cat > md_production.msj << 'MSJ_EOF'
task {
  task = "desmond:auto"
  set_family = {
    desmond = {
      checkpt.write_last_step = true
    }
  }
}

simulate {
  title = "${jobname}"
  time = ${sim_time_ps}
  temperature = ${params.md_temperature}
  ensemble = {
    class = NPT
    method = NH
    thermostat.tau = 1.0
    barostat.tau = 2.0
  }
  randomize_velocity = {
    first = 0.0
    interval = inf
    seed = ${seed}
    temperature = @*.temperature
  }
  trajectory = {
    first = 0.0
    interval = 100.0
    format = dtr
    frames_per_file = 250
  }
}
MSJ_EOF
    
    echo "Starting MD simulation (seed: ${seed})..."
    
    \${SCHRODINGER}/desmond \\
        -JOBNAME ${jobname} \\
        -in ${system_cms} \\
        -cfg md_production.msj \\
        -WAIT \\
        2>&1 | tee ${variant_name}_rep${replicate}_md.log
    
    if [ -d "${jobname}_out" ]; then
        mv ${jobname}_out ${variant_name}_holo_rep${replicate}_7
    fi
    
    if [ ! -d "${variant_name}_holo_rep${replicate}_7" ]; then
        echo "ERROR: MD output directory not created"
        exit 1
    fi
    
    echo "MD Simulation Complete"
    """
}
