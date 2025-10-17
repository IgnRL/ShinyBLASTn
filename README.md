Local BLASTN Shiny App

Overview
This Shiny app provides a user-friendly interface to run local nucleotide BLAST (blastn) searches directly on your computer. It allows you to:

Upload a query FASTA file (unknown sequences).

Upload a reference FASTA file (your curated database).

Customize BLAST search parameters through the UI, including the choice of algorithm for short or long sequences.

View and download the results as a detailed CSV table with full metadata.
This app is ideal for researchers curating custom reference databases or running quick sequence similarity checks locally — without needing the NCBI web interface.

Included Database
Included in the project is the current Fungal ITS database from UNITE (February 2025):
Abarenkov, Kessy; Zirk, Allan; Piirmann, Timo; Pöhönen, Raivo; Ivanov, Filipp; Nilsson, R. Henrik; Kõljalg, Urmas (2025): UNITE general FASTA release for Fungi. Version 19.02.2025. UNITE Community.

Requirements

Install NCBI BLAST+
Download and install NCBI BLAST+ for Windows from:
https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/

During installation:

Add the installation directory (for example, C:\Program Files\NCBI\blast-2.17.0+\bin) to your PATH environment variable, or

Use the full path to the blastn and makeblastdb executables if PATH is not set.

You can test your installation by opening Command Prompt and typing:
blastn -version
You should see something like:
blastn: 2.17.0+

R Packages
Make sure these R packages are installed:
install.packages(c("shiny", "shinycssloaders", "DT", "dplyr", "shinyBS"))

How to Run

Save the app code in a file named app.R.

Open R or RStudio and run:
shiny::runApp("path/to/app.R")

Your browser will open automatically to a local address such as:
http://127.0.0.1:5299

Use the interface as described below.

Using the App

Step 1 — Upload Files

Query FASTA: The nucleotide sequence(s) you want to identify or compare.

Reference FASTA: A FASTA file containing one or more known reference sequences. This file will be automatically converted into a BLAST database.

Note: The app automatically truncates overly long FASTA headers (>50 characters) to prevent database creation errors.

Step 2 — Choose Algorithm and Adjust BLAST Parameters

Algorithm selection:

blastn-short: Optimized for short sequences (<50 bp, such as primers or barcodes). More sensitive for short hits but slower for large databases.

blastn: Default nucleotide BLAST for longer sequences (>50 bp). Suitable for genes, contigs, or full-length ITS sequences.

Other parameters include word size, match/mismatch scoring, gap penalties, E-value threshold, and maximum hits per query.

Tooltips are available in the UI to explain each parameter and its effect.

Step 3 — View and Download Results
After running:

The app shows a data table with your BLAST results, including:
Query ID
Subject ID
Percent identity
Alignment length
Mismatches
Gap openings
Query/subject start–end coordinates
E-value
Bit score
Subject title

You can sort, search, or scroll within the table interactively.

Click “Download Results as CSV” to save your results locally.

Output Files
The app temporarily creates a working directory:
C:/BLAST_temp/

This folder contains:
custom_db.* — BLAST database files created from your reference FASTA.
blast_results.csv — Raw BLAST output in CSV format.
blast_results_full.rds — Internal RDS file used by the app.

You can safely delete the folder between runs if needed.

Notes

All computations happen locally; no internet connection is needed.

The app supports Windows paths (C:/...) by default but can be adapted for Mac or Linux easily.

License
This app is free for research and educational use.
NCBI BLAST+ is distributed under the Public Domain — see NCBI BLAST License: https://www.ncbi.nlm.nih.gov/books/NBK279690/