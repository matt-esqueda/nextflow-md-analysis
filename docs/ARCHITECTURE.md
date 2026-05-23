# Pipeline Architecture

---

## Table of Contents

1. [Production Pipeline Workflow](#1-production-pipeline-workflow)
2. [Analysis Pipeline Workflow](#2-analysis-pipeline-workflow)
3. [Module Dependencies](#3-module-dependencies)
4. [Process Labels & Resources](#4-process-labels--resources)
5. [Data Flow](#5-data-flow)
6. [Key Features](#6-key-features)

---

## 1. Production Pipeline Workflow

```mermaid
flowchart TD
    Start([Input: variants.csv]) --> Check{Check skip_system_builder}
    Check -->|false| SysBuilder[System Builder<br/>Solvate & Neutralize]
    Check -->|true| LoadCMS[Load existing .cms]

    SysBuilder --> CMS[.cms system files]
    LoadCMS --> CMS

    CMS --> Replicate{For each replicate}

    Replicate --> MD1[MD Production Rep 1<br/>GPU - 100ns default]
    Replicate --> MD2[MD Production Rep 2<br/>GPU - 100ns default]
    Replicate --> MD3[MD Production Rep 3<br/>GPU - 100ns default]

    MD1 --> Validate1[Validate Trajectory]
    MD2 --> Validate2[Validate Trajectory]
    MD3 --> Validate3[Validate Trajectory]

    Validate1 --> Output1[(.xtc trajectory)]
    Validate2 --> Output2[(.xtc trajectory)]
    Validate3 --> Output3[(.xtc trajectory)]

    Output1 --> Done([Ready for Analysis])
    Output2 --> Done
    Output3 --> Done

    style Start fill:#e1f5e1
    style Done fill:#e1f5e1
    style MD1 fill:#ffe1e1
    style MD2 fill:#ffe1e1
    style MD3 fill:#ffe1e1
    style SysBuilder fill:#e1e5ff
```

---

## 2. Analysis Pipeline Workflow

```mermaid
flowchart TD
    Start([Input: MD Trajectories]) --> CheckTrip{Check<br/>triplicates}

    CheckTrip -->|Complete| Proceed[Process All Replicates]
    CheckTrip -->|Incomplete| Permissive{Permissive<br/>mode?}
    Permissive -->|Yes| Proceed
    Permissive -->|No| Error([Error: Missing replicates])

    Proceed --> Parallel{Parallel Analysis}

    Parallel --> SID[SID Analysis<br/>RMSD, RMSF, Contacts]
    Parallel --> Snapshot[Extract Snapshots<br/>50 frames default]

    Snapshot --> MMGBSA[MM-GBSA Analysis<br/>Binding Energy]

    SID --> TrajAnalysis{Trajectory Metrics}

    TrajAnalysis --> RMSD[RMSD Analysis<br/>Python script]
    TrajAnalysis --> RMSF[RMSF Analysis<br/>Python script]
    TrajAnalysis --> Rg[Rg Analysis<br/>Python script]
    TrajAnalysis --> HBond[H-Bond Analysis<br/>Python script]

    RMSD --> Plots1[Plots + CSV]
    RMSF --> Plots2[Plots + CSV]
    Rg --> Plots3[Plots + CSV]
    HBond --> Plots4[Plots + CSV]
    MMGBSA --> Results[Binding energies CSV]

    Plots1 --> Done([Complete Analysis])
    Plots2 --> Done
    Plots3 --> Done
    Plots4 --> Done
    Results --> Done

    style Start fill:#e1f5e1
    style Done fill:#e1f5e1
    style Error fill:#ffe1e1
    style SID fill:#e1e5ff
    style MMGBSA fill:#e1e5ff
    style RMSD fill:#fff5e1
    style RMSF fill:#fff5e1
    style Rg fill:#fff5e1
    style HBond fill:#fff5e1
```

---

## 3. Module Dependencies

```mermaid
graph LR
    subgraph Production
        A[system_builder] --> B[md_production]
        B --> C[validate_trajectories]
    end

    subgraph Analysis
        D[sid_analysis]
        E[extract_snapshots] --> F[mmgbsa_analysis]
        G[trajectory_rmsd]
        H[trajectory_rmsf]
        I[trajectory_rg]
        J[trajectory_hbonds]
    end

    C -.->|trajectories| D
    C -.->|trajectories| E
    C -.->|trajectories| G
    C -.->|trajectories| H
    C -.->|trajectories| I
    C -.->|trajectories| J

    style A fill:#e1e5ff
    style B fill:#ffe1e1
    style C fill:#e1f5e1
    style D fill:#e1e5ff
    style F fill:#e1e5ff
    style G fill:#fff5e1
    style H fill:#fff5e1
    style I fill:#fff5e1
    style J fill:#fff5e1
```

---

## 4. Process Labels & Resources

| Label | CPUs | Memory | Time | Use Case |
|-------|------|--------|------|----------|
| `gpu_short` | 8 | 32 GB | 2h | System preparation |
| `gpu_long` | 8 | 32 GB | 8h | MD production |
| `process_low` | 2 | 12 GB | 4h | Validation, snapshots |
| `process_medium` | 6 | 36 GB | 8h | SID analysis |
| `process_high` | 12 | 72 GB | 16h | MM-GBSA (unused currently) |
| `trajectory_analysis` | 2 | 12 GB | 2h | Python analysis scripts |

---

## 5. Data Flow

```
Input Structures (.maegz)
    ↓
Prepared Systems (.cms)
    ↓
MD Trajectories (.xtc)
    ↓
┌─────────────────┬──────────────┬────────────────────┐
│                 │              │                    │
SID Data       Snapshots    Raw Trajectory            │
│                 │              │                    │
├─ RMSD        MM-GBSA       Python                  │
├─ RMSF        (.maegz)      Analysis                │
├─ Contacts                  Scripts                 │
└─ H-bonds                                           │
                  ↓                                   │
          Binding Energies                            │
                  ↓                                   ↓
         ┌────────────────────────────────────────────┐
         │         Results: Plots + Statistics        │
         │  - PNG/PDF plots                           │
         │  - CSV data tables                         │
         │  - Summary reports                         │
         └────────────────────────────────────────────┘
```

---

## 6. Key Features

| Feature | Description |
|---------|-------------|
| **Parallel Processing** | Variants and replicates processed independently |
| **GPU Acceleration** | MD production leverages GPU nodes |
| **Modular Design** | Each analysis can be run independently |
| **Skip Options** | Flexible workflow with skip flags |
| **Reproducibility** | Fixed random seeds for replicate consistency |
| **HPC Optimized** | SLURM integration with appropriate resource requests |
