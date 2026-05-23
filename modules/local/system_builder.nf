/*
========================================================================================
    SYSTEM_BUILDER Process
========================================================================================
    Prepares antibody-antigen structures for MD simulation using Schrödinger
    
    Input:  tuple(variant_name, structure_file) - .maegz format
    Output: tuple(variant_name, system_cms) - solvated .cms file
========================================================================================
*/

process SYSTEM_BUILDER {
    label 'gpu_short'
    tag "$variant_name"
    
    input:
    tuple val(variant_name), path(structure)
    
    output:
    tuple val(variant_name), path("${variant_name}_system.cms"), emit: system
    path "${variant_name}_system_builder.log", emit: log
    
    script:
    def jobname = "${variant_name}_system_builder"
    """
    #!/bin/bash
    set -euo pipefail
    
    echo "============================================"
    echo "System Builder"
    echo "============================================"
    echo "Variant:      ${variant_name}"
    echo "Input:        ${structure}"
    echo "Salt conc:    ${params.system_builder_salt} M"
    echo "============================================"
    
    if [ -z "\${SCHRODINGER:-}" ]; then
        echo "ERROR: SCHRODINGER environment variable not set"
        exit 1
    fi
    
    cat > system_builder.msj << 'MSJ_EOF'
task {
  task = "desmond:auto"
  set_family = {
    desmond = {
      checkpt.write_last_step = no
    }
  }
}

build_geometry {
  add_counterion = {
    ion = Na
    number = neutralize_system
  }
  box = {
    shape = orthorhombic
    size = [10.0 10.0 10.0]
    size_type = buffer
  }
  override_forcefield = OPLS_2005
  rezero_system = true
  salt = {
    concentration = ${params.system_builder_salt}
    negative_ion = Cl
    positive_ion = Na
  }
  solvent = SPC
}
MSJ_EOF
    
    echo "Running system builder..."
    
    \${SCHRODINGER}/utilities/multisim \\
        -JOBNAME ${jobname} \\
        -m system_builder.msj \\
        -o ${variant_name}_system.cms \\
        ${structure} \\
        -maxjob 1 \\
        -WAIT \\
        -LOCAL \\
        2>&1 | tee ${variant_name}_system_builder.log
    
    if [ ! -f "${variant_name}_system.cms" ]; then
        echo "ERROR: System builder did not produce output file"
        exit 1
    fi
    
    echo "System Builder Complete"
    """
}
