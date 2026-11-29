# ShinyBLASTn

A small R Shiny app for running nucleotide BLAST (`blastn`) locally against your own database, viewing the hits in a table and exporting them as CSV or TSV. Everything runs on your computer; no internet connection is needed.

## Requirements

1. **NCBI BLAST+** (provides `blastn` and `makeblastdb`): download from
   <https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/>
   (Windows installer, macOS `.dmg`, or `sudo apt install ncbi-blast+` / `conda install -c bioconda blast` on Linux).
   Check it works with `blastn -version`.
   If BLAST+ is not on your PATH, tell the app where it is before starting it:
   ```r
   Sys.setenv(BLAST_BIN = "C:/Program Files/NCBI/blast-2.17.0+/bin")
   ```
2. **R** (4.0 or newer) with two packages:
   ```r
   install.packages(c("shiny", "DT"))
   ```

## Run

```r
shiny::runApp("path/to/ShinyBLASTn")
```

The app opens in your browser.

## Use

1. **Database**: pick one of
   - *Upload a FASTA file*: a reference FASTA from anywhere.
   - *FASTA file on this computer*: type its path (handy for big files, e.g. the included `Fungal_ITS.fasta`).
   - *Existing BLAST database*: the path prefix of a database made with `makeblastdb`, without the extension (e.g. `C:/blastdb/mydb`).

   A FASTA is turned into a BLAST database the first time it is used and cached, so later runs with the same file start immediately. Long FASTA headers are kept in full.
2. **Query sequences**: paste FASTA (one or many sequences, or a bare sequence) or upload a FASTA file.
3. **Settings**: choose the algorithm (`megablast` for near-identical matches such as ITS identification, `blastn` for more distant ones, `blastn-short` for primers and other queries under 50 bp), the maximum E-value and the number of hits per query. *Advanced* has minimum identity, word size, HSPs per hit and threads; empty fields use BLAST's defaults.
4. Press **Run BLAST**. Results show in a sortable, searchable table (long names are shortened on screen; hover to see them in full). Use **Download CSV** or **Download TSV** to save them with full names.

Result columns: query, subject, % identity, alignment length, mismatches, gap opens, query/subject start and end, E-value, bit score, query and subject length, and query cover.

## Included database

`Fungal_ITS.fasta` is the UNITE general FASTA release for Fungi (19 February 2025):
Abarenkov K, Zirk A, Piirmann T, Pöhönen R, Ivanov F, Nilsson RH, Kõljalg U (2025). UNITE general FASTA release for Fungi. Version 19.02.2025. UNITE Community.

## License

Free for research and educational use. NCBI BLAST+ is public domain: <https://www.ncbi.nlm.nih.gov/books/NBK279690/>.
