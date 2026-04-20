# Wading Amongst Wolffia: Mapping the Wolffia-Associated Microbiome Using 16S Amplicon Sequencing

## Overview

This project investigated the microbiome associated with Wolffia globosa duckweed cultured in a number of environments by 16S rRNA amplicon sequencing.

## Objectives

To identify the top, or dominant, taxa in the duckweed-associated microbiome by 16S rRNA amplicon sequencing, and infer functional roles of these taxa from known or implicated environmental roles.

## IMPORTANT NOTE

Nextflow nf-core ampliseq v2.17.0, released 15/04/2026, already integrates decontam as an optional inclusion, rendering this obsolete for actual usage. Project data was analysed using nf-core ampliseq v2.16.1.

## Repository structure

16S_microbiome_Capstone/  
├─ README.md  
├─ .gitignore  
├─ LICENSE  
├─ requirements.txt  
├─ data/ (raw sequencing data in fastq.gz format)  
├─ results/
├─ scripts/  
├─ params.yaml  
├─ custom.config
├─ fix_samplesheet.sh

## Requirements

Nextflow 25.10.3 build 10983
Docker version 27.5.1, build 27.5.1-0ubuntu3~24.04.2
R version 4.3.3
(Required R packages are checked for in the scripts, and installed if required)
Python 3.12.9
nf-core ampliseq 2.16.1

## How to reproduce

Scripts should be run from the project root.
custom.config and params.yaml need to be adjusted for 16S primers used, and adjusted based on computing system resources available.

Start by running Nextflow nf-core ampliseq pipeline v2.16.1.
This is run using the following, and this same command will work to resume analysis after a failure has been fixed:

nextflow run nf-core/ampliseq \
  -r 2.16.1 \
  -profile docker \
  -params-file params.yaml \
  -c custom.config \
  --max_memory 14.GB \
  -resume

The parameter files and custom.config are configured and essential for systems with 16Gb memory limits.

Note: The required inputs are based on Nextflow nf-core ampliseq pipeline, which is the starting point for data analysis. The metadata and samplesheets tsv files have been included as an example of the format required.

The fix_samplesheet.sh script can be used to build a samplesheet from the sequencing data files. It is essential that the samples listed in the samplesheet and metadata match.

Scripts run off Nextflow nf-core ampliseq intermediate outputs to integrate decontam package usage to identify and remove contaminants, and to generate graphs of the dominant bacterial taxa post-decontamination. The scripts are run in the numbered order, and automatically generate output folders as required.

## Data availability

Omitted. This repository contains the analysis code and project structure only.

## Outputs

Script 2_run_decontam_from_feature_table.R produces tsv files of ASV counts after de-contamination, especially without blanks left in for Script 3.
Script 3_top30_taxa_output_decontam.R produces the graphs found in the report.
