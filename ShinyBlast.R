library(shiny)
library(shinycssloaders)
library(DT)
library(dplyr)
library(shinyBS)

ui <- fluidPage(
  titlePanel("Local BLASTN Interface"),
  sidebarLayout(
    sidebarPanel(
      fileInput("query_fasta", "Upload Query FASTA", accept = ".fasta"),
      fileInput("ref_fasta", "Upload Reference FASTA (Database)", accept = ".fasta"),
      tags$hr(),
      
      selectInput("blast_task", "BLAST Algorithm:",
                  choices = c("Short sequences (<50bp)" = "blastn-short",
                              "Long sequences (>50bp)" = "blastn"),
                  selected = "blastn-short"),
      numericInput("word_size", "Word size:", value = 7, min = 4, max = 50),
      numericInput("reward", "Match reward:", value = 2),
      numericInput("penalty", "Mismatch penalty:", value = -3),
      numericInput("gapopen", "Gap open penalty:", value = 5),
      numericInput("gapextend", "Gap extend penalty:", value = 2),
      numericInput("evalue", "E-value threshold:", value = 10, min = 1e-10, step = 0.1),
      numericInput("max_target_seqs", "Maximum hits per query:", value = 50, min = 1, max = 1000),
      
      actionButton("run_blast", "Run BLAST", class = "btn-primary"),
      tags$hr(),
      downloadButton("download_results", "Download Results as CSV")
    ),
    mainPanel(
      h4("BLAST Results"),
      withSpinner(DTOutput("blast_table"))
    )
  ),
  
  # Tooltips
  bsTooltip("blast_task", "Choose blastn-short for very short sequences (<50 bp, like primers), blastn for longer sequences (>50 bp).", placement = "right"),
  bsTooltip("word_size", "Length of the seed word used for alignments. Smaller = more sensitive, slower.", placement = "right"),
  bsTooltip("reward", "Score for matching bases. Higher = stronger preference for exact matches.", placement = "right"),
  bsTooltip("penalty", "Penalty for mismatched bases. More negative = stricter matching.", placement = "right"),
  bsTooltip("gapopen", "Penalty for opening a new gap. Higher = fewer gaps allowed.", placement = "right"),
  bsTooltip("gapextend", "Penalty for extending an existing gap. Higher = shorter gaps.", placement = "right"),
  bsTooltip("evalue", "Maximum expected value for a hit to be reported. Lower = more stringent filtering.", placement = "right"),
  bsTooltip("max_target_seqs", "Maximum number of hits reported per query sequence. Default = 50.", placement = "right")
)

server <- function(input, output, session) {
  observeEvent(input$run_blast, {
    req(input$query_fasta, input$ref_fasta)
    
    withProgress(message = "Running BLAST...", value = 0, {
      incProgress(0.1, detail = "Preparing input files...")
      
      temp_dir <- "C:/BLAST_temp"
      if (!dir.exists(temp_dir)) dir.create(temp_dir)
      
      query_file <- file.path(temp_dir, basename(input$query_fasta$name))
      ref_file <- file.path(temp_dir, basename(input$ref_fasta$name))
      file.copy(input$query_fasta$datapath, query_file, overwrite = TRUE)
      file.copy(input$ref_fasta$datapath, ref_file, overwrite = TRUE)
      
      # Truncate long FASTA headers
      incProgress(0.2, detail = "Checking FASTA headers...")
      ref_lines <- readLines(ref_file)
      ref_lines <- gsub("^>(.{1,50}).*$", ">\\1", ref_lines)
      writeLines(ref_lines, ref_file)
      
      # Build database
      incProgress(0.4, detail = "Building BLAST database...")
      db_path <- file.path(temp_dir, "custom_db")
      makeblastdb_cmd <- sprintf('makeblastdb -in "%s" -dbtype nucl -out "%s" -parse_seqids', ref_file, db_path)
      system(makeblastdb_cmd, intern = TRUE)
      
      if (!file.exists(paste0(db_path, ".nsq"))) {
        showNotification("ERROR: Database creation failed. Check FASTA headers.", type = "error")
        return(NULL)
      }
      
      # Run BLAST
      incProgress(0.6, detail = "Running BLAST search...")
      output_file <- file.path(temp_dir, "blast_results.csv")
      
      blast_cmd <- sprintf(
        paste(
          'blastn -query "%s" -db "%s" -out "%s"',
          '-task %s -word_size %d -reward %d -penalty %d',
          '-gapopen %d -gapextend %d -evalue %f -max_target_seqs %d',
          '-max_hsps 1 -outfmt "10 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle"'
        ),
        query_file, db_path, output_file,
        input$blast_task, input$word_size, input$reward, input$penalty,
        input$gapopen, input$gapextend, input$evalue,
        input$max_target_seqs
      )
      
      shell(blast_cmd)
      
      # Load results
      incProgress(0.8, detail = "Reading results...")
      if (!file.exists(output_file) || file.info(output_file)$size == 0) {
        showNotification("No BLAST hits found or BLAST failed.", type = "warning")
        return(NULL)
      }
      
      colnames <- c("Query_ID", "Subject_ID", "Percent_Identity", "Alignment_Length",
                    "Mismatches", "Gap_Openings", "Query_Start", "Query_End",
                    "Subject_Start", "Subject_End", "E_value", "Bit_Score", "Subject_Title")
      
      blast_results <- read.csv(output_file, header = FALSE)
      colnames(blast_results) <- colnames
      saveRDS(blast_results, file.path(temp_dir, "blast_results_full.rds"))
      
      incProgress(1, detail = "Done!")
      
      output$blast_table <- renderDT({
        datatable(blast_results, options = list(pageLength = 10, scrollX = TRUE))
      })
    })
  })
  
  # Download CSV
  output$download_results <- downloadHandler(
    filename = function() paste0("blast_results_", Sys.Date(), ".csv"),
    content = function(file) {
      temp_dir <- "C:/BLAST_temp"
      res_file <- file.path(temp_dir, "blast_results_full.rds")
      if (file.exists(res_file)) {
        res <- readRDS(res_file)
        write.csv(res, file, row.names = FALSE)
      } else {
        write.csv(data.frame(Message = "No results available"), file, row.names = FALSE)
      }
    }
  )
}
options(shiny.maxRequestSize = 100 * 1024^2)# CHange the max file size to 100MB
shinyApp(ui, server)
