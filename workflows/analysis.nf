#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
========================================================================================
    MD Analysis Workflow
========================================================================================
    Analyzes existing MD trajectories with comprehensive metrics
========================================================================================
*/

// Import modules
include { VALIDATE_TRAJECTORIES } from '../modules/local/validate_trajectories'
include { SID_ANALYSIS } from '../modules/local/sid_analysis'
include { EXTRACT_SNAPSHOTS } from '../modules/local/extract_snapshots'
include { MMGBSA_ANALYSIS } from '../modules/local/mmgbsa_analysis'
include { TRAJECTORY_RMSD } from '../modules/local/trajectory_rmsd'
include { TRAJECTORY_RMSF } from '../modules/local/trajectory_rmsf'
include { TRAJECTORY_RG } from '../modules/local/trajectory_rg'
include { TRAJECTORY_HBONDS } from '../modules/local/trajectory_hbonds'

// Help message
def helpMessage() {
    log.info """
    ════════════════════════════════════════════════════════════
    MD Analysis Pipeline
    ════════════════════════════════════════════════════════════
    
    Usage:
      nextflow run workflows/analysis.nf --trajectory_dir <path> -profile slurm
    
    Required:
      --trajectory_dir PATH      Directory containing MD trajectories
    
    Optional:
      --outdir DIR               Output directory (default: ${params.outdir})
      --min_replicates N         Minimum replicates required (default: ${params.min_replicates})
      --permissive_mode          Allow incomplete triplicates
      
    Skip Options:
      --skip_sid                 Skip SID analysis
      --skip_mmgbsa              Skip MM-GBSA analysis
      --skip_trajectory          Skip trajectory metrics (RMSD/RMSF/Rg/H-bonds)
    
    ════════════════════════════════════════════════════════════
    """.stripIndent()
}

// Main workflow
workflow {
    if (params.help) {
        helpMessage()
        exit 0
    }
    
    if (!params.trajectory_dir) {
        log.error "ERROR: --trajectory_dir is required"
        helpMessage()
        exit 1
    }
    
    log.info ""
    log.info "════════════════════════════════════════════════════════════"
    log.info "MD Analysis Pipeline"
    log.info "════════════════════════════════════════════════════════════"
    log.info "Trajectory dir:  ${params.trajectory_dir}"
    log.info "Output dir:      ${params.outdir}"
    log.info "Min replicates:  ${params.min_replicates}"
    log.info "════════════════════════════════════════════════════════════"
    log.info ""
    
    // Discover trajectories
    log.info "Discovering trajectories..."
    
    trajectories_ch = Channel
        .fromPath(
            "${params.trajectory_dir}/**/holo/rep*/*_holo_rep*_7/*_trj",
            type: 'dir'
        )
        .map { traj_dir ->
            def path_parts = traj_dir.toString().tokenize('/')
            def variant = path_parts[-4]
            def rep_str = path_parts[-3]
            def replicate = rep_str.replaceAll(/rep/, '').toInteger()
            
            tuple(variant, replicate, traj_dir.parent)
        }
        .groupTuple(by: 0, sort: true)
    
    // Validate trajectories
    VALIDATE_TRAJECTORIES(trajectories_ch)
    
    // Flatten back to individual replicates for parallel processing
    individual_trajectories = VALIDATE_TRAJECTORIES.out.valid
        .transpose()
        .map { variant, reps, dirs ->
            tuple(variant, reps, dirs)
        }
    
    // Binding Analysis
    if (!params.skip_sid) {
        SID_ANALYSIS(individual_trajectories)
    }
    
    if (!params.skip_mmgbsa) {
        EXTRACT_SNAPSHOTS(individual_trajectories)
        MMGBSA_ANALYSIS(EXTRACT_SNAPSHOTS.out.snapshots)
    }
    
    // Trajectory Metrics Analysis
    if (!params.skip_trajectory) {
        TRAJECTORY_RMSD(individual_trajectories)
        TRAJECTORY_RMSF(individual_trajectories)
        TRAJECTORY_RG(individual_trajectories)
        TRAJECTORY_HBONDS(individual_trajectories)
    }
    
    // TODO: Add aggregation module to combine replicate results
    // TODO: Add reporting module to generate summary HTML/CSV
}
