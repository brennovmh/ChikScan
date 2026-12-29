#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { CHIKSCAN } from './workflows/chikscan'

workflow {
    if (params.help) {
        log.info """
        ChikScan v${workflow.manifest.version}

        Usage:
          nextflow run brennovmh/ChikScan -r v0.2.0 --input samplesheet.csv --outdir results -profile docker

        Required arguments:
          --input    CSV samplesheet with columns: sample,fastq_1,fastq_2
          --outdir   Output directory

        Reference arguments:
          --reference_fasta  FASTA reference panel used by downstream CHIKV modules
          --reference_gff    Optional GFF annotation for reference panel records
          --genotype_references  Optional FASTA used for nearest-reference genotype assignment
          --phylogeny_references Optional FASTA dataset used as the batch phylogeny reference panel

        Optional arguments:
          --skip_fastqc   Skip FastQC before and after trimming
          --skip_fastp    Skip fastp trimming
          --skip_multiqc  Skip MultiQC aggregation
          --skip_reference_prep  Skip reference panel validation
          --skip_alignment  Skip BWA-MEM alignment and BAM processing
          --skip_coverage   Skip per-base depth and coverage summary
          --skip_consensus  Skip variant calling and consensus FASTA generation
          --skip_genotyping  Skip nearest-reference genotype comparison and C1 interpretation
          --skip_phylogeny   Skip batch distance tree generation
          --skip_report      Skip final batch HTML/PDF report
          --min_consensus_depth  Minimum depth for unmasked consensus bases
          --min_phylogeny_depth  Minimum mean depth required to include a sample in phylogeny

        Genotype output preserves the raw nearest-reference prediction and
        reports a genotype only when all four frozen C1 evidence criteria pass.
        The 50% and 70% absolute ACGT phylogeny screens are exploratory guidance,
        never automatic filters or guarantees of topology stability.
        """.stripIndent()
        return
    }

    if (!params.input) {
        error "Missing required parameter: --input"
    }
    if (!params.outdir) {
        error "Missing required parameter: --outdir"
    }
    if (!params.skip_reference_prep && !params.reference_fasta) {
        error "Missing required parameter: --reference_fasta"
    }

    CHIKSCAN()
}
