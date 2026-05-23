#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
========================================================================================
    MD Production Workflow
========================================================================================
    Generates MD trajectories with independent replicates using validated random seeds
========================================================================================
*/

// Import modules
include { SYSTEM_BUILDER } from '../modules/local/system_builder'
include { MD_PRODUCTION } from '../modules/local/md_production'

// Help message
def helpMessage() {
    log.info """
    ════════════════════════════════════════════════════════════
    MD Production Pipeline
    ════════════════════════════════════════════════════════════
    
    Usage:
      nextflow run workflows/production.nf --variant_list <file.csv> -profile slurm
    
    Required:
      --variant_list FILE    CSV with columns: variant_name, structure_path
    
    Optional:
      --outdir DIR           Output directory (default: ${params.outdir})
      --skip_system_builder  Use existing .cms files
      --md_replicates N      Number of replicates (default: ${params.md_replicates})
      --md_time_ns N         Simulation time in ns (default: ${params.md_time_ns})
    
    ════════════════════════════════════════════════════════════
    """.stripIndent()
}

// Main workflow
workflow {
    if (params.help) {
        helpMessage()
        exit 0
    }
    
    // Validate required parameters
    if (!params.variant_list) {
        log.error "ERROR: --variant_list is required"
        helpMessage()
        exit 1
    }
    
    // Validate random seeds
    if (params.random_seeds.size() != params.md_replicates) {
        log.error "ERROR: Number of random seeds (${params.random_seeds.size()}) must match md_replicates (${params.md_replicates})"
        exit 1
    }
    
    log.info ""
    log.info "════════════════════════════════════════════════════════════"
    log.info "MD Production Pipeline"
    log.info "════════════════════════════════════════════════════════════"
    log.info "Variant list:    ${params.variant_list}"
    log.info "Output dir:      ${params.outdir}"
    log.info "MD replicates:   ${params.md_replicates}"
    log.info "Random seeds:    ${params.random_seeds}"
    log.info "MD time:         ${params.md_time_ns} ns"
    log.info "════════════════════════════════════════════════════════════"
    log.info ""
    
    // Load variants from CSV
    variants_ch = Channel
        .fromPath(params.variant_list)
        .splitCsv(header: true)
        .map { row ->
            def variant_name = row.variant_name
            def structure_path = row.structure_path
            def structure_file = file(structure_path)
            
            if (!structure_file.exists()) {
                log.error "ERROR: Structure file not found: ${structure_path}"
                exit 1
            }
            
            tuple(variant_name, structure_file)
        }
    
    // System building (optional)
    if (!params.skip_system_builder) {
        SYSTEM_BUILDER(variants_ch)
        systems_ch = SYSTEM_BUILDER.out.system
    } else {
        log.info "Skipping system builder - using existing .cms files"
        systems_ch = variants_ch
    }
    
    // Create replicate channel with unique seeds
    replicates_ch = Channel
        .from(1..params.md_replicates)
        .map { rep_num ->
            def seed = params.random_seeds[rep_num - 1]
            tuple(rep_num, seed)
        }
    
    // Combine: variant × (replicate, seed)
    md_input_ch = systems_ch
        .combine(replicates_ch)
        .map { variant_name, system_file, rep_num, seed ->
            tuple(variant_name, rep_num, seed, system_file)
        }
    
    // Run MD production
    MD_PRODUCTION(md_input_ch)
}
