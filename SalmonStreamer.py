#!/usr/bin/env python3
"""
Salmon streamer is a compilation of a bioinformatic pipeline for RNA-seq data analysis.

@author: Luis Javier Madrigal Roca, Paris Veltsos and John K. Kelly.

@date: 2026-05-25

@version: 1.2.0

"""

import argparse
import importlib.util
import sys
import os

# Every subcommand below is imported at startup, so every subcommand needs all
# of these packages, even one that never uses them. Check first: otherwise a
# missing package surfaces as a traceback from deep inside an unrelated import.
REQUIRED_PYTHON_PACKAGES = {  # module name -> conda / pip package name
    'Bio': 'biopython',
    'numpy': 'numpy',
    'pandas': 'pandas',
    'scipy': 'scipy',
    'tqdm': 'tqdm',
}

def missing_package_message(missing):
    """Explain a missing package, telling apart the three usual causes.

    An active conda environment does not guarantee that 'python' comes from
    it: the prompt and `conda env list` follow CONDA_PREFIX, while 'python' is
    whatever PATH finds first. So compare the two before giving advice.
    """
    exe = os.path.realpath(sys.executable)
    prefix = os.environ.get('CONDA_PREFIX')
    name = os.environ.get('CONDA_DEFAULT_ENV') or prefix
    head = (
        "ERROR: Python package(s) missing from the Python running SalmonStreamer:\n"
        f"         missing : {', '.join(missing)}\n"
        f"         python  : {exe}\n"
        "       Every subcommand loads all of SalmonStreamer's packages at startup, so\n"
        "       this applies even to subcommands that do not use them.\n"
    )
    create = "         conda env create -f conda_env.yml"

    if not prefix:
        return head + (
            "       No conda environment is active in this shell (or job script). To fix:\n"
            "         conda env list          # 'salmon' if it was created from conda_env.yml\n"
            "         conda activate salmon   # or the name you gave it\n"
            "       If no such environment exists, create it with:\n" + create
        )

    prefix = os.path.realpath(prefix)
    if os.path.commonpath([exe, prefix]) != prefix:
        env_python = os.path.join(prefix, 'bin', 'python')
        where = (f"       Conda environment '{name}' is active ({prefix}),\n"
                 "       but 'python' runs the one above, which is outside it.\n")
        if os.path.exists(env_python):
            return head + where + (
                "       Another directory comes before the environment on PATH; loading\n"
                "       a conda module after 'conda activate' does this. To fix:\n"
                f"         conda deactivate && conda activate {name} && hash -r\n"
                "         which python            # must now print a path inside the environment\n"
                "       Or run the environment's Python directly:\n"
                f"         {env_python} SalmonStreamer.py ..."
            )
        return head + where + (
            f"       The environment has no Python of its own ({env_python} is\n"
            "       missing), so it is incomplete or damaged. Recreate it, under a new\n"
            "       name or after removing this one:\n" + create
        )

    return head + (
        f"       The active conda environment '{name}' ({prefix}) does not have them, so\n"
        "       it is not the SalmonStreamer environment (or was not built from\n"
        "       conda_env.yml). Activate the right one (see 'conda env list'), or\n"
        "       create it with:\n" + create
    )


missing_packages = [pkg for mod, pkg in REQUIRED_PYTHON_PACKAGES.items()
                    if importlib.util.find_spec(mod) is None]
if missing_packages:
    sys.exit(missing_package_message(missing_packages))

# Add the src directory to the path
sys.path.append(os.path.join(os.path.dirname(__file__), 'src'))

# Import functions from the existing modules
from subprograms.Salmon_runner import main as run_salmon_main
from subprograms.Salmon_output_processor import main as process_salmon_out_main
from subprograms.voom_from_salmon import main as voom_main
from subprograms.AnnTransfer import main as ann_transfer_main
from subprograms.GenerateTranscriptome import main as generate_transcriptome
from subprograms.ExtractTranscriptome import main as extract_transcriptome
from subprograms.RunPCA import main as run_pca_qc_main
from subprograms.QTL_runner import main as qtl_runner_main
from subprograms.TranslateSalmon import main as translate_salmon_main
from subprograms.CalculateRawReads import main as calculate_raw_reads_main
from subprograms.CalculateCPM import main as calculate_cpm_main
from subprograms.ProcessGenotypes import main as process_genotypes_main
from subprograms.MakePhenotypes import main as make_phenotypes_main
from subprograms.PrepareQTLInputs import main as prepare_qtl_inputs_main
from subprograms.ParentalDE import main as parental_de_main
from subprograms.EdgeRDE import main as edger_de_main
from subprograms.EdgeRDEFromNormalized import main as edger_de_from_normalized_main
from subprograms.ASEIntegrate import main as ase_integrate_main
from subprograms.ParalogGroups import main as paralog_groups_main
from subprograms.ParalogGroups import add_arguments as paralog_groups_arguments
from subprograms.ParalogTreeCheck import main as paralog_tree_check_main
from subprograms.ParalogTreeCheck import add_arguments as paralog_tree_check_arguments
from subprograms.ParalogMerge import main as paralog_merge_main
from subprograms.ParalogMerge import add_arguments as paralog_merge_arguments
from subprograms.ParalogTracks import main as paralog_tracks_main
from subprograms.ParalogTracks import add_arguments as paralog_tracks_arguments
from subprograms.ParalogTximport import main as paralog_tximport_main
from subprograms.ParalogTximport import add_arguments as paralog_tximport_arguments
from subprograms.MakeTxp2Gene import main as make_txp2gene_main
from subprograms.MakeTxp2Gene import add_arguments as make_txp2gene_arguments
from src.postprocessing_utilities import process_post_pipeline

def main():
    # Create the main parser
    parser = argparse.ArgumentParser(description="Salmon streamer: RNA-seq data analysis pipeline.")
    subparsers = parser.add_subparsers(dest='command', help='Subcommands')
    
    # Create the parser for annotation transfer
    ann_transfer_parser = subparsers.add_parser('AnnTransfer', help='Transfer annotations from reference to alternative genome')

    # Add arguments for annotation transfer
    ann_transfer_parser.add_argument('--target', required=True, help='Target genome in fasta format')
    ann_transfer_parser.add_argument('--reference', required=True, help='Reference genome in fasta format')
    ann_transfer_parser.add_argument('--annotation_gff3', required=True, help='Annotation file in gff3 format')
    ann_transfer_parser.add_argument('--output', required=True, help='Output file for the annotation transfer. This will be a gff3 file')
    ann_transfer_parser.add_argument('--intermediate_dir', required=True, help='Intermediate directory for the annotation transfer')
    ann_transfer_parser.add_argument('--liftoff_path', required=False, default='liftoff',
                                        help='Path to the liftoff executable (default: liftoff on your PATH)')
    ann_transfer_parser.add_argument('--minimap_path', required=False, default='minimap2',
                                        help='Path to the minimap2 executable (default: minimap2 on your PATH)')
    #ann_transfer_parser.add_argument('--mm2_options', default='="-a --eqx -N 50 -p 0.5"', help='Options for minimap2')  # THIS IS BROKEN IN LIFTOFF. THERE IS NO WAY OF PARSING THE OPTIONS

    # Transcriptome builder parser
    # --- Transcriptome Generation Subcommand ---
    trans_gen_parser = subparsers.add_parser('GenerateTranscriptome', help='Generate combined transcriptome from liftover results')
    trans_gen_parser.add_argument('--alt-genome-id', required=True, help="Identifier for the alternative genome (e.g., SWB)")
    trans_gen_parser.add_argument('--ref-genome-id', required=True, help="Identifier for the reference genome (e.g., IM767)")
    trans_gen_parser.add_argument('--liftover-gff', required=True, help="Input GFF from AnnTransfer subcommand")
    trans_gen_parser.add_argument('--original-ref-gff', required=True, help="Original reference GFF file used for AnnTransfer")
    trans_gen_parser.add_argument('--alt-genome-fasta', required=True, help="Alternative (target) genome FASTA file")
    trans_gen_parser.add_argument('--ref-genome-fasta', required=True, help="Reference genome FASTA file")
    trans_gen_parser.add_argument('--output-dir', required=True, help="Directory for intermediate and final output files")
    trans_gen_parser.add_argument('--cov-threshold', type=float, default=0.9, help="Minimum coverage threshold for liftover filtering (default: 0.9)")
    trans_gen_parser.add_argument('--seqid-threshold', type=float, default=0.9, help="Minimum sequence ID threshold for liftover filtering (default: 0.9)")
    trans_gen_parser.add_argument('--output-fasta', default='combined_transcriptome.fasta', help="Name for the final output FASTA file (default: combined_transcriptome.fasta)")
    trans_gen_parser.add_argument('--keep-intermediate', action='store_true', help="Keep intermediate files (default: False)")

    # --- Single-Genome Transcriptome Extraction Subcommand ---
    extract_trans_parser = subparsers.add_parser('ExtractTranscriptome', help='Extract transcriptome from single reference genome using GFF3 annotations')
    extract_trans_parser.add_argument('--genome-fasta', '--genome', required=True, help='Reference genome FASTA file')
    extract_trans_parser.add_argument('--gff-file', '--gff', required=True, help='GFF3 annotation file')
    extract_trans_parser.add_argument('--output-fasta', '--output', required=True, help='Output transcriptome FASTA file')
    extract_trans_parser.add_argument('--transcript-types', default='mRNA', help='Comma-separated list of GFF3 feature types to treat as transcripts (default: mRNA)')
    extract_trans_parser.add_argument('--gene-types', default='gene', help='Comma-separated list of GFF3 feature types to treat as genes (default: gene)')
    extract_trans_parser.add_argument('--id-prefix', default=None, help='Prefix to add to transcript IDs in output FASTA headers')
    extract_trans_parser.add_argument('--include-gene-id', action='store_true', help='Include gene ID in FASTA headers')
    extract_trans_parser.add_argument('--min-length', type=int, default=1, help='Minimum transcript length to include (default: 1)')
    extract_trans_parser.add_argument('--txp2gene', default=None, help='Also write a two-column transcript-to-gene TSV, keyed by the FASTA headers actually written (required by ParalogGroups/ParalogMerge)')

    # Create the run subcommand parser (from Salmon_runner.py)
    run_parser = subparsers.add_parser('RunSalmonQuant', help='Run Salmon pipeline for RNA-seq quantification')
    
    # Global arguments for runNote
    global_group = run_parser.add_argument_group('Global arguments', 'Directory and path settings')
    global_group.add_argument('-i', '--input', required=True, help='Directory with the fastq files')
    global_group.add_argument('--transcriptome', '--tf', required=True, help='Transcriptome in fasta format')
    global_group.add_argument('--reference', '-r', required=True, help='Reference genome in fasta format')
    global_group.add_argument('--alternative', '-a', required=False, default=None, help='Alternative genome in fasta format')
    global_group.add_argument('--working_directory', '-w', required=True, help='Working directory', default='.')
    global_group.add_argument('--output', '-o', required=True, help='Output directory')
    global_group.add_argument('--temporal_directory', '--temp', required=False, help='Temporal directory', default='./TEMP')
    
    # Naming arguments
    naming_group = run_parser.add_argument_group('Naming arguments', 'Naming settings the chromosomes')
    naming_group.add_argument('--reference_name', '-rn', required=False, help='Name of the reference genome')
    naming_group.add_argument('--alternative_name', '-an', required=False, help='Name of the alternative genome')
    
    # Salmon index arguments
    salmon_index_group = run_parser.add_argument_group('Salmon index arguments', 'Salmon index settings')
    salmon_index_group.add_argument('--salmon_index_options', '-sio', required=False, 
                            help='Salmon index options as a single string', 
                            default='--keepDuplicates -k 31')
    
    # Salmon quant arguments
    salmon_quant_group = run_parser.add_argument_group('Salmon quant arguments', 'Salmon quant settings')
    salmon_quant_group.add_argument('--quant_options', '-qo', required=False,
                            help='Salmon quant options as a single string',
                            default='--noLengthCorrection -l U -p 1')
    salmon_quant_group.add_argument('--library-type', choices=['SE', 'PE'], default='SE',
                            help='Library type: SE (single-end) or PE (paired-end) (default: SE)')
    salmon_quant_group.add_argument('--r1-pattern', default='_R1',
                            help='Pattern to identify R1/forward reads in paired-end mode (default: _R1)')
    salmon_quant_group.add_argument('--r2-pattern', default='_R2',
                            help='Pattern to identify R2/reverse reads in paired-end mode (default: _R2)')
    
    # Miscellaneous arguments
    misc_group = run_parser.add_argument_group('Miscellaneous arguments', 'Miscellaneous settings')
    misc_group.add_argument('--threads', '-t', type=int, required=False, help='Number of threads to use', default=1)
    misc_group.add_argument('--chrom_level', '-c', action='store_true', 
                        help='If set, remove scaffolds and contigs from the genomes (default: keep all sequences)')
    misc_group.add_argument('--memory', '-m', type=int, required=False, 
                        help='Memory to use in the cluster for individual quantification jobs', default=2)
    misc_group.add_argument('--clean', '-cl', action='store_true', 
                        help='Clean the temporal directory after the run', default=False)
    misc_group.add_argument('--email', required=False, 
                        help='Email address for SLURM job notifications (optional)', default=None)
    misc_group.add_argument('--partition', required=False,
                        help='SLURM partition to use', default='sixhour,eeb,kucg,kelly')
    misc_group.add_argument('--conda_env', required=False, 
                        help='Conda environment name to activate', default='salmon')
    misc_group.add_argument('--time_limit', required=False, 
                        help='Time limit for SLURM jobs', default='05:59:00')
    misc_group.add_argument('--module_load_cmd', required=False, 
                        help='Module load command for conda (use "none" to skip)', default='module load conda')
    misc_group.add_argument('--submit_retry_interval', type=int, required=False,
                        help='Seconds between sbatch attempts when the cluster job submission limit is reached (default: 60)', default=60)
    misc_group.add_argument('--submit_max_wait', type=int, required=False,
                        help='Maximum total seconds to wait for free job submission slots before giving up on the remaining samples; '
                             'their scripts are listed in <temporal_directory>/Jobs/unsubmitted_jobs.txt (default: 3600)', default=3600)

    # Create the process subcommand parser (from Salmon_output_processor.py)
    process_parser = subparsers.add_parser('ProcessSalmonOut', help='Process Salmon output into a combined table')
    process_parser.add_argument('-o', '--output', required=True, help='Directory with the output of the Salmon pipeline')
    process_parser.add_argument('--result_name', '--rn', default='table.txt', 
                            help='Name of the output file to store the combined results')
    process_parser.add_argument('--mode', '-m', default='python', 
                            help='Mode to run the commands. Options are "cmd" for command line and "python" (default) for Python code.')
    process_parser.add_argument('--includes_alternative_genome', action='store_true', 
                            help='If True, the alternative genome was included in the analysis.')
    
    # --- PCA Based QC Subcommand ---
    pca_qc_parser = subparsers.add_parser('PCA_QC', help='Perform PCA based quality control on expression data using an R script.')
    pca_qc_parser.add_argument('--input-data', required=True, help="Path to the input data file (e.g., combined counts table).")
    pca_qc_parser.add_argument('--label-rules-file', required=True, help="Path to a JSON file defining label grouping rules for 'Source' and 'Group' categorization.")
    pca_qc_parser.add_argument('--iqr-multiplier', type=float, default=1.5, help="Multiplier for IQR outlier detection (default: 1.5).")
    pca_qc_parser.add_argument('--output-filtered-data-name', required=True, help="Filename for the output filtered data table (e.g., 'filtered_counts.tsv').")
    pca_qc_parser.add_argument('--genes-as-rows', action='store_true', help="If set, transpose final filtered data to have genes as rows.")
    pca_qc_parser.add_argument('--output-dir', required=True, help="Directory to save output plots and the filtered data file.")
    pca_qc_parser.add_argument('--pc-to-retain', type=int, default=5, help="Number of principal components to retain for analysis (default: 5).")
    pca_qc_parser.add_argument('--rscript-executable', default='Rscript', help="Path to the Rscript executable (default: Rscript on your PATH).")

    # Create the voom subcommand parser (from voom_from_salmon.py)
    voom_parser = subparsers.add_parser('Voom', help='Preprocess Salmon output for voom analysis')
    # Add arguments for voom analysis as needed

    voom_parser.add_argument('-o', '--output', required=True, help='Directory with the output of the Salmon pipeline') # PLACEHOLDER
    
    # --- Add QTL Runner Subcommand ---
    qtl_parser = subparsers.add_parser('RunQTL', help='Run QTL analysis on expression data')
    
    # Required file paths
    qtl_parser.add_argument('--phenofile-path', nargs="+", required=True, 
                            help="Path to phenotypes file or files (expression data)")
    qtl_parser.add_argument('--genfile-path', nargs="+", required=True, 
                            help="Path to genotypes file or files. Note that if multiple files are provided, is responsibility of the user to pass them in the same order as the previous entries")
    qtl_parser.add_argument('--outdir-base', required=True, 
                            help="Base output directory for QTL results")
    
    # Optional analysis parameters
    qtl_parser.add_argument('--covfile-path', nargs='+', required=False, 
                            help="Path to covariates file (optional) or files. Notice that if multiple files are provided, is responsibility of the user to pass them in the same order as the previous entries. Also, if a given input does to have covariates associates, you still need to pass `None`")
    qtl_parser.add_argument('--qtlmethod', default='mr',
                            help="QTL mapping method to use in R/qtl (default: mr)")
    qtl_parser.add_argument('--modeltype', default='normal',
                            help="Model type for scanone (default: normal)")
    qtl_parser.add_argument('--permnum', type=int, default=1000,
                            help="Number of permutations for significance testing (default: 1000)")
    qtl_parser.add_argument('--crosstype', default='f2',
                            help="Cross type for R/qtl (default: f2)")
    
    # SLURM job settings
    qtl_parser.add_argument('--rscript-executable', default='Rscript',
                            help="Path to the Rscript executable (default: Rscript on your PATH)")
    qtl_parser.add_argument('--partition', default='sixhour,eeb,kucg,kelly',
                            help="SLURM partition to use (default: sixhour,eeb,kucg,kelly)")
    qtl_parser.add_argument('--nodes', type=int, default=1,
                            help="Number of nodes per job (default: 1)")
    qtl_parser.add_argument('--ntasks-per-node', type=int, default=1,
                            help="Number of tasks per node (default: 1)")
    qtl_parser.add_argument('--cpus-per-task', type=int, default=1,
                            help="Number of CPUs per task (default: 1)")
    qtl_parser.add_argument('--mem-per-cpu', default='4G',
                            help="Memory per CPU (default: 4G)")
    qtl_parser.add_argument('--time-limit', default='05:59:00',
                            help="Time limit for jobs (default: 05:59:00)")
    
    # Job control parameters
    qtl_parser.add_argument('--max-jobs', type=int, default=100,
                            help="Maximum number of jobs to submit at once (default: 100)")
    qtl_parser.add_argument('--job-submission-delay', type=float, default=0.5,
                            help="Delay between job submissions in seconds (default: 0.5)")
    
    # Advanced SLURM job management parameters
    qtl_parser.add_argument('--max-concurrent-jobs', type=int, default=4900,
                            help="Maximum active SLURM jobs allowed (default: 4900)")
    qtl_parser.add_argument('--submission-batch-size', type=int, default=50,
                            help="Number of jobs to submit in each batch (default: 50)")
    qtl_parser.add_argument('--submission-wait-time', type=int, default=10,
                            help="Seconds to wait between job submission batches (default: 10)")
    qtl_parser.add_argument('--poll-interval', type=int, default=60,
                            help="Seconds between SLURM status checks (default: 60)")
    qtl_parser.add_argument('--wait-for-completion', action='store_true',
                            help="Wait for all jobs to complete before exiting (default: False)")
    qtl_parser.add_argument('--max-wait-time', type=int, default=86400,
                            help="Maximum seconds to wait for job completion (default: 86400 = 24h)")
    qtl_parser.add_argument('--job-completion-stringency', type=float, default=0.75,
                            help="Required fraction of successful jobs (default: 0.75)")
    
    # --- Add MakeTxp2Gene Subcommand ---
    txp2gene_parser = subparsers.add_parser('MakeTxp2Gene',
                                          help='Derive a transcript-to-gene map from a GFF3, for a '
                                               'transcriptome that already exists (ExtractTranscriptome '
                                               '--txp2gene emits one directly when building a new transcriptome)')
    make_txp2gene_arguments(txp2gene_parser)

    # --- Add ParalogGroups Subcommand ---
    paralog_parser = subparsers.add_parser('ParalogGroups',
                                          help='Group genes into paralog sets from Salmon equivalence classes '
                                               '(requires quant run with --dumpEq --hardFilter)')
    paralog_groups_arguments(paralog_parser)

    # --- Add ParalogTreeCheck Subcommand ---
    paralog_tree_parser = subparsers.add_parser('ParalogTreeCheck',
                                          help='Ground-truth paralog groups against Newick gene trees and '
                                               'calibrate the ambiguity cutoff')
    paralog_tree_check_arguments(paralog_tree_parser)

    # --- Add ParalogMerge Subcommand ---
    paralog_merge_parser = subparsers.add_parser('ParalogMerge',
                                          help='Collapse paralogous genes into single features to make a '
                                               'DE analysis paralog-aware')
    paralog_merge_arguments(paralog_merge_parser)

    # --- Add ParalogTximport Subcommand ---
    paralog_tximport_parser = subparsers.add_parser('ParalogTximport',
                                          help='Aggregate Salmon quantifications to paralog-aware '
                                               'features with tximport (keeps transcript-length offsets)')
    paralog_tximport_arguments(paralog_tximport_parser)

    # --- Add ParalogTracks Subcommand ---
    paralog_tracks_parser = subparsers.add_parser('ParalogTracks',
                                          help='Write IGV tracks and loci from a paralog group table '
                                               'so groups can be checked against the alignments')
    paralog_tracks_arguments(paralog_tracks_parser)

    # --- Add TranslateSalmon Subcommand ---
    translate_parser = subparsers.add_parser('TranslateSalmon', help='Translate Salmon outputs and organize read counts by allele')
    translate_parser.add_argument('cross', help='Cross identifier (e.g., SWB, SF)')
    translate_parser.add_argument('--genes-file', required=True, 
                                 help='Path to genes mapping file (e.g., Genes_to_updated_767_assembly.txt)')
    translate_parser.add_argument('--quant-results-file', required=True,
                                 help='Path to QUANT results file (e.g., QUANT_RESULTS_767_vs_SWB)')
    translate_parser.add_argument('--output-file', 
                                 help='Output file path (default: Salmon_outputs.IMlines.updated767.[cross].txt)')
    
    # --- Add CalculateRawReads Subcommand ---
    raw_reads_parser = subparsers.add_parser('CalculateRawReads', help='Calculate raw reads per plant from Salmon outputs')
    raw_reads_parser.add_argument('--salmon-files', nargs='+', required=True,
                                 help='List of Salmon output files (e.g., Salmon_outputs.IMlines.updated767.SWB.txt)')
    raw_reads_parser.add_argument('--output-file', default='raw.reads.per.plant.txt',
                                 help='Output file path (default: raw.reads.per.plant.txt)')
    
    # --- Add CalculateCPM Subcommand ---
    cpm_parser = subparsers.add_parser('CalculateCPM', help='Calculate CPM for PCA analysis')
    cpm_parser.add_argument('--raw-reads-file', required=True,
                           help='Path to raw reads per plant file (e.g., raw.reads.per.plant.txt)')
    cpm_parser.add_argument('--salmon-files', nargs='+', required=True,
                           help='List of Salmon output files (e.g., Salmon_outputs.IMlines.updated767.SWB.txt)')
    cpm_parser.add_argument('--cpm-min', type=float, default=5.0,
                           help='Minimum CPM threshold (default: 5.0)')
    cpm_parser.add_argument('--output-file', default='RawSamples_forPCA',
                           help='Output file path (default: RawSamples_forPCA)')
    
    # --- Add ProcessPost Subcommand (Combined pipeline) ---
    process_post_parser = subparsers.add_parser('ProcessPost', help='Run complete post-processing pipeline (TranslateSalmon + CalculateRawReads + CalculateCPM)')
    process_post_parser.add_argument('--crosses', nargs='+', required=True,
                                    help='List of cross identifiers (e.g., SWB SF)')
    process_post_parser.add_argument('--genes-file', required=True,
                                    help='Path to genes mapping file (e.g., Genes_to_updated_767_assembly.txt)')
    process_post_parser.add_argument('--quant-results-files', nargs='+', required=True,
                                    help='List of QUANT results files (in same order as crosses)')
    process_post_parser.add_argument('--cpm-min', type=float, default=5.0,
                                    help='Minimum CPM threshold (default: 5.0)')
    process_post_parser.add_argument('--output-dir', default='.',
                                    help='Output directory (default: current directory)')
    
    # --- Add ProcessGenotypes Subcommand ---
    genotypes_parser = subparsers.add_parser('ProcessGenotypes', help='Process genotypes from transcript mapping data')
    genotypes_parser.add_argument('--cross', required=True,
                                 help='Cross identifier (e.g., SWB, SF, 1034)')
    genotypes_parser.add_argument('--allele-counts-file', required=True,
                                 help='Path to allele counts file (e.g., allele_counts.combined.updated767.CROSS.txt)')
    genotypes_parser.add_argument('--samples-file', required=True,
                                 help='Path to samples file (e.g., CROSS.combined.samples.txt)')
    genotypes_parser.add_argument('--genes-file', required=True,
                                 help='Path to genes mapping file (e.g., Genes_to_updated_767_assembly.txt)')
    genotypes_parser.add_argument('--min-parental-lines', type=int, default=5,
                                 help='Minimum parental lines called (default: 5)')
    genotypes_parser.add_argument('--mapping-threshold', type=float, default=0.95,
                                 help='Minimum frequency of mapping to correct allele (default: 0.95)')
    genotypes_parser.add_argument('--min-reads-per-plant', type=int, default=100000,
                                 help='Minimum reads per plant (default: 100000)')
    genotypes_parser.add_argument('--min-reads-per-call', type=int, default=6,
                                 help='Minimum reads to count an F2 call (default: 6)')
    genotypes_parser.add_argument('--f2-fraction-threshold', type=float, default=0.5,
                                 help='Fraction of F2s required (default: 0.5)')
    genotypes_parser.add_argument('--homozygous-threshold', type=float, default=0.95,
                                 help='Homozygous calling threshold (default: 0.95)')
    genotypes_parser.add_argument('--het-maf', type=float, default=0.25,
                                 help='Heterozygous calling MAF threshold (default: 0.25)')
    genotypes_parser.add_argument('--output-dir', default='.',
                                 help='Output directory (default: current directory)')
    
    # --- Add MakePhenotypes Subcommand ---
    phenotypes_parser = subparsers.add_parser('MakePhenotypes', help='Generate phenotype files from expression data')
    phenotypes_parser.add_argument('--genes-by-cross-file', required=True,
                                  help='Path to genes by cross file (e.g., Genes_by_cross.txt)')
    phenotypes_parser.add_argument('--total-reads-files', nargs='+', required=True,
                                  help='List of total reads files for each cross (e.g., Total_reads_byplant.SF)')
    phenotypes_parser.add_argument('--readcounts-files', nargs='+', required=True,
                                  help='List of readcounts files for each cross')
    phenotypes_parser.add_argument('--f2-lists', nargs='+', required=True,
                                  help='List of F2 inclusion files (e.g., SF.included.f2s.txt)')
    phenotypes_parser.add_argument('--crosses', nargs='+', required=True,
                                  help='List of cross identifiers')
    phenotypes_parser.add_argument('--im-lines', nargs='+', 
                                  default=["62","155","444","502","541","664","909","1034","1192"],
                                  help='List of inbred line identifiers')
    phenotypes_parser.add_argument('--output-dir', default='pfiles',
                                  help='Output directory for phenotype files (default: pfiles)')
    phenotypes_parser.add_argument('--summary-file', default='f2summaries_by_gene.txt',
                                  help='Summary output file (default: f2summaries_by_gene.txt)')
    
    # --- Add PrepareQTLInputs Subcommand ---
    qtl_inputs_parser = subparsers.add_parser('PrepareQTLInputs', help='Prepare inputs for QTL analysis')
    qtl_inputs_parser.add_argument('--cross', required=True,
                                  help='Cross identifier (e.g., SWB, SF, 1034)')
    qtl_inputs_parser.add_argument('--genotype-pp-file', required=True,
                                  help='Path to genotype posterior probabilities file (e.g., CROSS.F2_geno_PP.txt)')
    qtl_inputs_parser.add_argument('--estimates-files', nargs='+', required=True,
                                  help='List of estimates files for each chromosome')
    qtl_inputs_parser.add_argument('--genes-by-cross-file', required=True,
                                  help='Path to genes by cross file')
    qtl_inputs_parser.add_argument('--phenotype-group', required=True,
                                  help='Phenotype group identifier (e.g., gene.group1)')
    qtl_inputs_parser.add_argument('--phenotype-files-dir', default='pfiles',
                                  help='Directory containing phenotype files (default: pfiles)')
    qtl_inputs_parser.add_argument('--output-dir', default='rQTL_files',
                                  help='Output directory for R/qtl files (default: rQTL_files)')
    qtl_inputs_parser.add_argument('--chromosomes', nargs='+', type=int, default=list(range(1, 15)),
                                  help='List of chromosome numbers (default: 1-14)')
    
    # --- Add ParentalDE Subcommand ---
    parental_de_parser = subparsers.add_parser('ParentalDE', 
                                               help='Test for differential expression between parental lines')
    parental_de_parser.add_argument('--expression-file', required=True,
                                   help='Path to expression data file (tab-delimited, genes in rows)')
    parental_de_parser.add_argument('--parent1-samples', nargs='+', required=True,
                                   help='Sample IDs or patterns for parent 1 (space-separated)')
    parental_de_parser.add_argument('--parent2-samples', nargs='+', required=True,
                                   help='Sample IDs or patterns for parent 2 (space-separated)')
    parental_de_parser.add_argument('--parent1-name', required=True,
                                   help='Name for parent 1 (e.g., IM767)')
    parental_de_parser.add_argument('--parent2-name', required=True,
                                   help='Name for parent 2 (e.g., SF, SWB)')
    parental_de_parser.add_argument('--test-method', choices=['ttest', 'mannwhitney'], default='ttest',
                                   help='Statistical test method (default: ttest)')
    parental_de_parser.add_argument('--fdr-threshold', type=float, default=0.05,
                                   help='FDR threshold for significance (default: 0.05)')
    parental_de_parser.add_argument('--output-dir', default='./DE_results',
                                   help='Output directory for results (default: ./DE_results)')
    
    # --- Add EdgeRDE Subcommand ---
    edger_de_parser = subparsers.add_parser(
        'EdgeRDE',
        help='Differential expression analysis using the edgeR quasi-likelihood pipeline'
    )
    edger_de_parser.add_argument(
        '--expression-file', required=True,
        help='Tab-separated count matrix (genes x samples, first column = gene IDs).'
    )
    edger_de_parser.add_argument(
        '--output-dir', required=True,
        help='Directory for all output files.'
    )
    edger_de_parser.add_argument(
        '--metadata-file', default=None,
        help=(
            'Tab-separated sample metadata. '
            'Required columns: sample_name, group (or species + tissue). '
            'Takes priority over --group-samples.'
        )
    )
    edger_de_parser.add_argument(
        '--group-samples', nargs='+', default=None, metavar='GROUP:s1,s2,...',
        help=(
            'Inline group specification used when no metadata file is available. '
            'Format: GroupLabel:sample1,sample2,... (one entry per group). '
            'Example: --group-samples SpeciesA:s1,s2 SpeciesB:s3,s4'
        )
    )
    edger_de_parser.add_argument(
        '--fdr-threshold', type=float, default=0.05,
        help='FDR significance cutoff (default: 0.05).'
    )
    edger_de_parser.add_argument(
        '--logfc-threshold', type=float, default=1.0,
        help='|log2FC| threshold for significance categories (default: 1.0).'
    )
    edger_de_parser.add_argument(
        '--sample-suffix', default=None,
        help=(
            'Regex pattern stripped from count matrix column names before '
            'matching to metadata sample_name values '
            "(e.g. '_R1_filtered$'). Optional."
        )
    )
    edger_de_parser.add_argument(
        '--collapse-replicates-by', default=None, metavar='COLUMN',
        help=(
            "Metadata column naming the biological unit each library came from (e.g. 'individual'). Libraries sharing a value are summed into one column before the analysis, as edgeR's sumTechReps does. Use it whenever several libraries come from one individual: left as separate columns they are counted as independent replicates and the p-values are too small. Requires --metadata-file."
        )
    )
    edger_de_parser.add_argument(
        '--export-normalized-expression', action='store_true',
        help=(
            'Export the TMM-normalized expression matrices (CPM and log2-CPM) '
            'plus per-sample normalization factors to the output directory '
            'for manual inspection.'
        )
    )
    edger_de_parser.add_argument(
        '--normalized-expression-format', choices=['tsv', 'csv'], default='tsv',
        help=(
            'Output format for the TMM-normalized expression matrices '
            'when --export-normalized-expression is set (default: tsv).'
        )
    )
    edger_de_parser.add_argument(
        '--rscript-executable',
        default='Rscript',
        help='Path to the Rscript executable (default: Rscript on your PATH).'
    )

    # --- Add EdgeRDEFromNormalized Subcommand ---
    edger_de_norm_parser = subparsers.add_parser(
        'EdgeRDEFromNormalized',
        help=('Differential expression on a pre-normalized expression matrix '
              '(limma-trend; use after collapsing paralogs in TMM-normalized data)')
    )
    edger_de_norm_parser.add_argument(
        '--expression-file', required=True,
        help='Tab-separated normalized expression matrix (genes x samples, first column = TranscriptID).'
    )
    edger_de_norm_parser.add_argument(
        '--output-dir', required=True,
        help='Directory for all output files.'
    )
    edger_de_norm_parser.add_argument(
        '--metadata-file', default=None,
        help=(
            'Tab-separated sample metadata. Required columns: sample_name, group '
            '(or species + tissue). Takes priority over --group-samples.'
        )
    )
    edger_de_norm_parser.add_argument(
        '--group-samples', nargs='+', default=None, metavar='GROUP:s1,s2,...',
        help=(
            'Inline group specification when no metadata file is available. '
            "Format: 'GroupLabel:sample1,sample2,...' (one entry per group)."
        )
    )
    edger_de_norm_parser.add_argument(
        '--input-scale', choices=['auto', 'logcpm', 'cpm'], default='auto',
        help=(
            "Scale of the input matrix. 'logcpm' = use as-is; "
            "'cpm' = apply log2(x + prior_count); "
            "'auto' = detect from the data (default)."
        )
    )
    edger_de_norm_parser.add_argument(
        '--prior-count', type=float, default=0.25,
        help="Pseudo-count added before log2 when --input-scale is 'cpm' (default: 0.25)."
    )
    edger_de_norm_parser.add_argument(
        '--fdr-threshold', type=float, default=0.05,
        help='FDR significance cutoff (default: 0.05).'
    )
    edger_de_norm_parser.add_argument(
        '--logfc-threshold', type=float, default=1.0,
        help='|log2FC| threshold for significance categories (default: 1.0).'
    )
    edger_de_norm_parser.add_argument(
        '--sample-suffix', default=None,
        help=(
            'Regex pattern stripped from expression matrix column names before '
            "matching to metadata sample_name values (e.g. '_R1_filtered$'). Optional."
        )
    )
    edger_de_norm_parser.add_argument(
        '--rscript-executable',
        default='Rscript',
        help='Path to the Rscript executable (default: Rscript on your PATH).'
    )

    # --- Add ASEIntegrate Subcommand ---
    ase_integrate_parser = subparsers.add_parser(
        'ASEIntegrate',
        help='Integrate ASE read counts with EdgeRDE differential expression results'
    )
    ase_integrate_parser.add_argument(
        '--de-results-dir', required=True,
        help='Directory containing *_DE_results.tsv files from EdgeRDE.'
    )
    ase_integrate_parser.add_argument(
        '--ase-counts-file', required=True,
        help=("Per-gene ASE table: an ASErtain <prefix>.gene_ase.tsv (preferred; bias = ASErtain's ase_call) or the legacy ase_counts_per_gene.txt summary (bias = bias_ratio > 0.5, not a test).")
    )
    ase_integrate_parser.add_argument(
        '--output-dir', required=True,
        help='Directory for all output files.'
    )
    ase_integrate_parser.add_argument(
        '--parent1-label', default='parent1',
        help=(
            "Label of parent 1: the 'predominant_bias' value and '<label>_ratio' "
            "column prefix in a legacy table, or the lineage label used in the "
            "ASErtain config. Default: 'parent1'."
        )
    )
    ase_integrate_parser.add_argument(
        '--parent2-label', default='parent2',
        help="Value in the 'predominant_bias' column representing parent 2. Default: 'parent2'."
    )
    ase_integrate_parser.add_argument(
        '--fdr-threshold', type=float, default=0.05,
        help='FDR significance cutoff for DE genes (default: 0.05).'
    )
    ase_integrate_parser.add_argument(
        '--expression-file', default=None,
        help='Count matrix TSV for advanced Ad/Ed regulatory classification (optional).'
    )
    ase_integrate_parser.add_argument(
        '--metadata-file', default=None,
        help='Sample metadata TSV (required when --expression-file is provided).'
    )
    ase_integrate_parser.add_argument(
        '--hybrid-group', default=None,
        help="Group label in metadata identifying hybrid/F1 samples (e.g. 'F1_hybrid')."
    )
    ase_integrate_parser.add_argument(
        '--parent1-group', default=None,
        help=("Group label for parent 1 in the DE results (e.g. 'P_barbatus_Leaf'). With --parent2-group it names the parental comparison to classify and fixes its direction; without the pair the comparison is inferred from the parent labels occurring in the group names. Required for Ad/Ed.")
    )
    ase_integrate_parser.add_argument(
        '--parent2-group', default=None,
        help="Group label for parent 2 in the DE results (e.g. 'P_virgatus_Leaf')."
    )
    ase_integrate_parser.add_argument(
        '--rscript-executable',
        default='Rscript',
        help='Path to the Rscript executable (default: Rscript on your PATH).'
    )

    # Parse arguments
    args = parser.parse_args()
    
    # Execute the appropriate subcommand
    if args.command == 'AnnTransfer':
        ann_transfer_main(args)
    elif args.command == 'GenerateTranscriptome':
        # Call the function to generate the transcriptome
        generate_transcriptome(args)
    elif args.command == 'ExtractTranscriptome':
        # Call the function to extract transcriptome from single genome
        extract_transcriptome(args)
    elif args.command == 'RunSalmonQuant':
        run_salmon_main(args)
    elif args.command == 'ProcessSalmonOut':
        process_salmon_out_main(args)
    elif args.command == 'PCA_QC':
        run_pca_qc_main(args)
    elif args.command == 'Voom':
        voom_main(args)
    elif args.command == 'RunQTL':
        qtl_runner_main(args)  # Call the QTL runner main function
    elif args.command == 'TranslateSalmon':
        translate_salmon_main(args)
    elif args.command == 'CalculateRawReads':
        calculate_raw_reads_main(args)
    elif args.command == 'CalculateCPM':
        calculate_cpm_main(args)
    elif args.command == 'ProcessPost':
        # Run the complete post-processing pipeline
        process_post_pipeline(args)
    elif args.command == 'ProcessGenotypes':
        process_genotypes_main(args)
    elif args.command == 'MakePhenotypes':
        make_phenotypes_main(args)
    elif args.command == 'PrepareQTLInputs':
        prepare_qtl_inputs_main(args)
    elif args.command == 'ParentalDE':
        parental_de_main(args)
    elif args.command == 'EdgeRDE':
        edger_de_main(args)
    elif args.command == 'EdgeRDEFromNormalized':
        edger_de_from_normalized_main(args)
    elif args.command == 'ASEIntegrate':
        ase_integrate_main(args)
    elif args.command == 'ParalogGroups':
        paralog_groups_main(args)
    elif args.command == 'ParalogTreeCheck':
        paralog_tree_check_main(args)
    elif args.command == 'ParalogMerge':
        paralog_merge_main(args)
    elif args.command == 'ParalogTximport':
        sys.exit(paralog_tximport_main(args))
    elif args.command == 'ParalogTracks':
        paralog_tracks_main(args)
    elif args.command == 'MakeTxp2Gene':
        sys.exit(make_txp2gene_main(args))
    else:
        parser.print_help()

if __name__ == "__main__":
    main()