# Section structure of ten *Bioinformatics* 42(12) papers

Extracted 30 December 2026 from PMC full-text XML (NCBI efetch, `db=pmc`),
not from the paywalled PDFs. Nine of the ten are open access and give a full
body; ABAQS (btag832, PMC13817550) is not open access and yields abstract
only, so it is excluded from every count below.

This file exists because `docs/RELEASE_CHECKLIST.md:273` recorded the OUP
Original Paper sequence as "Introduction, System and methods, Algorithm,
Implementation, Discussion, References" and noted our draft did not follow
it. **No paper in this issue follows that sequence.** The checklist claim is
contradicted by all nine.

## What all nine actually do

Top-level sequence, verbatim:

| code | sequence |
|---|---|
| btag855 UniPanSurv | Introduction, Materials and methods, Results, Discussion, Conclusion |
| btag856 minibwa | Introduction, Materials and methods, Results, Discussions |
| btag859 HARP-RPA | Introduction, Materials and methods, Experiments, Results, Ablation study, Structural interpretation, Conclusion |
| btag865 scPriorDiff | Introduction, Materials and methods, Results, Discussion |
| btag866 ProReT | Introduction, Materials and methods, Results, Discussion, Conclusion |
| btag872 pdb_cpp | Introduction, Implementation and features, Performance benchmarks, Conclusion |
| btag875 CLASP | Introduction, Methods, Results, Discussion |
| btag890 HiCInterpolate | Introduction, Material and methods, Results, Conclusion |
| btag901 REMAG | Introduction, Materials and methods, Results, Discussion, Conclusion |

Eight of nine open with Introduction then a methods section then Results.
pdb_cpp is the single exception --- and it is **an Applications Note, not an
Original Paper**, checked in the front matter. It is therefore not our
article type and sets no precedent for us. An earlier version of this file
called it "the closest analogue to mycoamr" on the strength of its being a
library paper; that was wrong. Every **Original Paper** in the set has a
Results section, and so should ours.

Categories, from the XML front matter: btag855, btag856, btag890 and btag901
are Original Paper / Genome Analysis --- our exact category and section.
btag859 and btag875 are Original Paper / Structural Bioinformatics, btag865
Original Paper / Gene Expression, btag866 Original Paper / Systems Biology.
btag872 alone is an Applications Note.

## Float and equation counts

| code | figures | tables | display equations |
|---|---|---|---|
| btag855 UniPanSurv | 2 | 2 | 4 |
| btag856 minibwa | 3 | 2 | 2 |
| btag859 HARP-RPA | 5 | 5 | 20 |
| btag865 scPriorDiff | 5 | 0 | 41 |
| btag866 ProReT | 5 | 2 | 6 |
| btag872 pdb_cpp | 2 | 1 | 0 |
| btag875 CLASP | 3 | 2 | 2 |
| btag890 HiCInterpolate | 6 | 6 | 13 |
| btag901 REMAG | 4 | 1 | 2 |
| **median** | **4** | **2** | **4** |
| **mycoamr** | **3** | **0** | **6** |

Our figure count is inside the range and our equation count is above the
median. **Our main text has no tables at all**, and eight of the nine have at
least one. That is the one count where we sit outside the distribution.

## Two patterns that hold across all nine

**Methods headings are descriptive noun phrases; Results headings are
declarative claims naming the tool.** Without exception. Examples:

- scPriorDiff: "3.3 scPriorDiff generalizes effectively to unseen cell types"
- CLASP: "3.1 CLASP outperforms bimodal baselines across all three alignment tasks"
- HiCInterpolate: "3.3 HiCInterpolate shows strong A/B compartments and recovers significant chromatin loops"
- ProReT: "3.1 ProReT generated complete and auditable rankings across a heterogeneous disease panel"

**Methods is subsectioned hard, often three levels deep.** scPriorDiff runs
2.1-2.5 with 2.3.1-2.3.6 beneath; REMAG runs 2.1-2.5 with 2.2.1-2.2.9;
HiCInterpolate 2.1-2.5 with 2.1.1-2.1.5. Median is six method subsections.
Ours has six, so this one we already match.

## Full heading trees

    ## btag855 — UniPanSurv: zero- and few-shot pan-cancer survival analysis 
       figures=2 tables=2 display-equations=4
       1 Introduction
       2 Materials and methods
         - 2.1 Study cohorts and inputs
         - 2.2 Relation readout and survival prediction
         - 2.3 Shared training and target adaptation
         - 2.4 Evaluation and uncertainty
       3 Results
         - 3.1 Cohort coverage and computational profile
         - 3.2 Pan-cancer prediction and shared training
         - 3.3 Few-shot target-cancer prediction
         - 3.4 Zero-shot and external-cohort prediction
         - 3.5 Relation diagnostics and molecular evidence
         - 3.6 Calibration and sensitivity endpoints
       4 Discussion
       5 Conclusion
       Supplementary Material
    
    ## btag856 — Fast genomic read alignment with minibwa
       figures=3 tables=2 display-equations=2
       1 Introduction
       2 Materials and methods
         - 2.1 Definitions
         - 2.2 The memory layout of BWT
         - 2.3 A brief introduction to prefetching
         - 2.4 Batched locate operation
         - 2.5 Finding SMEMs
         - 2.6 Seeding, chaining and base alignment
         - 2.7 Paired-end mapping
         - 2.8 Parameter setting based on read lengths
         - 2.9 Mapping directional bisulfite sequencing reads
       3 Results
         - 3.1 Mapping accuracy on simulated data
         - 3.2 Mapping performance on real data
         - 3.3 Effect on short-read variant calling
       4 Discussions
    
    ## btag859 — HARP-RPA: interface-aware HeteroPairFormer for protein–RNA b
       figures=5 tables=5 display-equations=20
       1 Introduction
       2 Materials and methods
         - 2.1 Overview
         - 2.2 Sequence and structure representation
         - 2.3 Heterogeneous residue-pair encoder
         - 2.4 HeteroPairFormer
         - 2.5 Interface-aware pooling and prediction head
         - 2.6 Dual-depth fusion fine-tuning
         - 2.7 Mutation effect prediction
       3 Experiments
         - 3.1 Datasets
         - 3.2 Training protocol
         - 3.3 Implementation details
         - 3.4 Evaluation metrics
         - 3.5 Baselines
       4 Results
         - 4.1 Binding affinity prediction on PRA310 and PRA201
         - 4.2 Robustness under label-stratified splits
         - 4.3 Post hoc hard-case sensitivity analysis
         - 4.4 Evaluation under consistent experimental conditions
         - 4.5 Predicting mutation effects on binding affinity
       5 Ablation study
         - 5.1 Architecture module ablation
         - 5.2 Language-model adaptation ablation
       6 Structural interpretation of interface readout
       7 Conclusion
       Supplementary Material
    
    ## btag865 — scPriorDiff: bridging single-cell modalities through biologi
       figures=5 tables=0 display-equations=41
       1 Introduction
       2 Materials and methods
         - 2.1 Data preparation and experimental design
           - 2.1.1 Data preprocessing
           - 2.1.2 Data splitting and evaluation protocols
         - 2.2 Multimodal heterogeneous graph construction
         - 2.3 Model architecture
           - 2.3.1 Node encoder
           - 2.3.2 Edge encoder
           - 2.3.3 Construction of the GNN
           - 2.3.4 Modality-specific decoder
           - 2.3.5 Prior-regularized cross-modal completion network
           - 2.3.6 Diffusion model for cross-modal generation
         - 2.4 Training and inference
           - 2.4.1 Training
           - 2.4.2 Inference
         - 2.5 Evaluation metrics
       3 Results
         - 3.1 scPriorDiff achieves accurate cross-modal translation
         - 3.2 scPriorDiff generalizes robustly across batches
         - 3.3 scPriorDiff generalizes effectively to unseen cell types
         - 3.4 scPriorDiff preserves cell identities and biologically relevant functional programs
         - 3.5 Ablation analysis of scPriorDiff
       4 Discussion
       Supplementary Material
    
    ## btag866 — ProReT: Context-dependent transcriptional program spaces for
       figures=5 tables=2 display-equations=6
       1 Introduction
       2 Materials and methods
         - 2.1 Overview
         - 2.2 Disease datasets and differential expression
         - 2.3 Drug perturbation signatures
         - 2.4 Program references and program-template alignment
         - 2.5 Drug reversal scoring and therapeutic benchmark
         - 2.6 Validation and robustness analyses
         - 2.7 Implementation and reproducibility
       3 Results
         - 3.1 ProReT generated complete and auditable rankings across a heterogeneous disease panel
         - 3.2 Program space retains drug-related and MoA-related structure relative to generic dimensionality-reduction baselines
         - 3.3 Context-dependent program representations enable reference-specific therapeutic prioritization
         - 3.4 Multiple myeloma illustrates program-level interpretability of therapeutic prioritization
         - 3.5 Program-space therapeutic prioritization is reference dependent
         - 3.6 Reproducibility and robustness of compound rankings
       4 Discussion
       5 Conclusion
       Supplementary Material
    
    ## btag872 — pdb_cpp: a C++ library with Python bindings for fast parsing
       figures=2 tables=1 display-equations=0
       1 Introduction
       2 Implementation and features
         - 2.1 Coordinate model and workflow
         - 2.2 Atom selection language
         - 2.3 SASA and interface surface area
       3 Performance benchmarks
       4 Conclusion
       Supplementary Material
    
    ## btag875 — Parameter-efficient multi-modal protein representation learn
       figures=3 tables=2 display-equations=2
       1 Introduction
       2 Methods
         - 2.1 Acquisition, preprocessing and splits of the data
         - 2.2 Tri-modal protein representation learning with CLASP
         - 2.3 Alignment module architecture, loss function and training
         - 2.4 Implementation details, baseline methods and evaluation
       3 Results
         - 3.1 CLASP outperforms bimodal baselines across all three alignment tasks
         - 3.2 CLASP establishes a parameter-efficient performance frontier among tri-modal protein models
         - 3.3 CLASP retains stronger sequence–structure discrimination as length-matched negatives become more similar
         - 3.4 CLASP enables large-scale sequence retrieval and identifies biologically meaningful candidates
         - 3.5 CLASP transfers to predicted AlphaFold structures
         - 3.6 CLASP embeddings capture protein-family organization
         - 3.7 CLASP projection improves the functional organization of sequence embeddings
         - 3.8 Architectural ablations and analyses characterize CLASP’s performance
       4 Discussion
       Supplementary Material
    
    ## btag890 — HiCInterpolate: 4D spatiotemporal interpolation and analysis
       figures=6 tables=6 display-equations=13
       1 Introduction
       2 Material and methods
         - 2.1 Interpolator architecture
           - 2.1.1 Feature encoder
           - 2.1.2 Flow predictor
           - 2.1.3 Feature decoder
           - 2.1.4 Projection gate
           - 2.1.5 Loss functions
         - 2.2 Dataset and preprocessing
         - 2.3 Evaluation metrics
         - 2.4 Model training, validation, testing and evaluation setup
         - 2.5 HiCInterpolate downstream analysis
       3 Results
         - 3.1 Ablation study
         - 3.2 HiCInterpolate demonstrates input invariance, full-matrix reconstruction fidelity, and generalization across chromosomes, organisms, resolutions and sequencing depths
         - 3.3 HiCInterpolate shows strong A/B compartments and recovers significant chromatin loops
         - 3.4 HiCInterpolate demonstrates robust 3D structural feature conservation
         - 3.5 HiCInterpolate shows consistent and reproducible 3D genome structure
         - 3.6 HiCInterpolate captures 3D genome dynamic during early mammalian development
       4 Conclusion
       Supplementary Material
    
    ## btag901 — REMAG: recovery of eukaryotic genomes from metagenomic data 
       figures=4 tables=1 display-equations=2
       1 Introduction
       2 Materials and methods
         - 2.1 Dataset preparation
         - 2.2 REMAG pipeline
           - 2.2.1 Data preprocessing
           - 2.2.2 Data augmentation
           - 2.2.3 Feature extraction
           - 2.2.4 Modal encoders
           - 2.2.5 Fusion layer
           - 2.2.6 Projection head and training
           - 2.2.7 Graph construction and marker annotation
           - 2.2.8 Greedy iterative clustering
           - 2.2.9 Satellite rescue
         - 2.3 Recovery quality assessment
         - 2.4 Plankton MAG downstream analysis
         - 2.5 Computational resources
       3 Results
         - 3.1 Pipeline overview
         - 3.2 Benchmark on synthetic datasets
         - 3.3 Eukaryotic contig filtering
         - 3.4 Binning on simulated single-sample assemblies
         - 3.5 Binning on short-read simulated datasets
         - 3.6 Binning on long-read simulated datasets
         - 3.7 Computation time
         - 3.8 Ablation testing
         - 3.9 Benchmark on short-read real data
           - 3.10 Benchmark on long-read real data
         - 3.11 Long-read plankton datasets
         - 3.12 Plankton MAGs
       4 Discussion
       5 Conclusion
       Supplementary Material
    
