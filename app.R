# ShinyBLASTn: a small Shiny interface for running local nucleotide BLAST (blastn).
# Requires NCBI BLAST+ (blastn, makeblastdb) on the PATH, or set the folder below.
# Run with: shiny::runApp("path/to/ShinyBLASTn")

library(shiny)
library(DT)

options(shiny.maxRequestSize = 1024^3)  # allow uploads up to 1 GB

# Folder containing blastn/makeblastdb if they are not on the PATH, e.g.
# Sys.setenv(BLAST_BIN = "C:/Program Files/NCBI/blast-2.17.0+/bin")
blast_tool <- function(name) {
  bin_dir <- Sys.getenv("BLAST_BIN")
  if (nzchar(bin_dir)) {
    exe <- file.path(bin_dir, if (.Platform$OS.type == "windows") paste0(name, ".exe") else name)
    if (file.exists(exe)) return(exe)
  }
  exe <- Sys.which(name)
  if (!nzchar(exe)) stop(name, " not found. Install NCBI BLAST+ and add it to your PATH, ",
                         "or set the BLAST_BIN environment variable.", call. = FALSE)
  unname(exe)
}

# Run a BLAST+ program inside `dir` (avoids problems with spaces in paths).
run_tool <- function(name, args, dir) {
  old <- setwd(dir)
  on.exit(setwd(old))
  out <- suppressWarnings(system2(blast_tool(name), args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  if (!is.null(status) && status != 0)
    stop(name, " failed:\n", paste(out, collapse = "\n"), call. = FALSE)
  invisible(out)
}

# Build (or reuse a cached) BLAST database from a FASTA file. Returns the db path prefix.
cache_dir <- file.path(tools::R_user_dir("ShinyBLASTn", "cache"), "db")
build_db <- function(fasta) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  key <- unname(tools::md5sum(fasta))
  db_dir <- file.path(cache_dir, key)
  if (!file.exists(file.path(db_dir, "done"))) {
    dir.create(db_dir, showWarnings = FALSE)
    file.copy(fasta, file.path(db_dir, "db.fasta"), overwrite = TRUE)
    run_tool("makeblastdb", c("-in", "db.fasta", "-dbtype", "nucl", "-out", "db"), db_dir)
    unlink(file.path(db_dir, "db.fasta"))
    file.create(file.path(db_dir, "done"))
  }
  file.path(db_dir, "db")
}

out_cols <- c("qseqid", "stitle", "pident", "length", "mismatch", "gapopen",
              "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen", "qcovhsp")
col_names <- c("Query", "Subject", "Identity (%)", "Align length", "Mismatches", "Gap opens",
               "Q start", "Q end", "S start", "S end", "E-value", "Bit score",
               "Query length", "Subject length", "Query cover (%)")

ui <- fluidPage(
  tags$head(tags$style(HTML("
    .well h4 { margin-top: 18px; } .well h4:first-child { margin-top: 0; }
    details summary { display: list-item; cursor: pointer; margin-bottom: 8px; font-weight: bold; }
    #log { white-space: pre-wrap; max-height: 200px; overflow-y: auto; }
  "))),
  titlePanel("Local BLASTn"),
  sidebarLayout(
    sidebarPanel(
      width = 4,
      h4("1. Database"),
      radioButtons("db_mode", NULL, c(
        "Upload a FASTA file" = "upload",
        "FASTA file on this computer" = "fasta_path",
        "Existing BLAST database" = "db_path")),
      conditionalPanel("input.db_mode == 'upload'",
        fileInput("db_file", NULL, accept = c(".fasta", ".fa", ".fna", ".fas", ".txt"))),
      conditionalPanel("input.db_mode == 'fasta_path'",
        textInput("db_fasta_path", NULL, placeholder = "e.g. C:/data/Fungal_ITS.fasta")),
      conditionalPanel("input.db_mode == 'db_path'",
        textInput("db_prefix", NULL, placeholder = "e.g. C:/blastdb/mydb (no file extension)")),
      helpText("FASTA databases are built once and reused on later runs."),

      h4("2. Query sequences"),
      textAreaInput("query_text", NULL, rows = 6, resize = "vertical",
                    placeholder = ">seq1\nACGT...\n\n(paste FASTA or a bare sequence)"),
      fileInput("query_file", "...or upload a FASTA file",
                accept = c(".fasta", ".fa", ".fna", ".fas", ".txt")),

      h4("3. Settings"),
      selectInput("task", "Algorithm", c(
        "megablast (highly similar, fastest)" = "megablast",
        "dc-megablast (somewhat similar)" = "dc-megablast",
        "blastn (more dissimilar)" = "blastn",
        "blastn-short (queries < 50 bp)" = "blastn-short")),
      fluidRow(
        column(6, numericInput("evalue", "Max E-value", 1e-5, min = 0)),
        column(6, numericInput("max_hits", "Hits per query", 10, min = 1, step = 1))),
      tags$details(
        tags$summary("Advanced"),
        fluidRow(
          column(6, numericInput("perc_identity", "Min identity (%)", NA, min = 0, max = 100)),
          column(6, numericInput("word_size", "Word size", NA, min = 4))),
        fluidRow(
          column(6, numericInput("max_hsps", "HSPs per hit", 1, min = 1, step = 1)),
          column(6, numericInput("threads", "Threads", max(1, min(4, parallel::detectCores())),
                                 min = 1, step = 1))),
        helpText("Leave a field empty to use the BLAST default.")),
      actionButton("run", "Run BLAST", class = "btn-primary btn-block", icon = icon("play"))
    ),
    mainPanel(
      width = 8,
      uiOutput("status"),
      uiOutput("downloads"),
      br(),
      DTOutput("results")
    )
  )
)

server <- function(input, output, session) {
  res <- reactiveVal(NULL)
  msg <- reactiveVal(list(type = "info", text = "Choose a database, add query sequences and press Run BLAST."))

  observeEvent(input$run, {
    res(NULL)
    work <- tempfile("blast_")
    dir.create(work)
    on.exit(unlink(work, recursive = TRUE))

    tryCatch({
      withProgress(message = "Running BLAST", value = 0.1, {
        # Query: uploaded file wins, otherwise pasted text
        if (!is.null(input$query_file)) {
          query <- readLines(input$query_file$datapath, warn = FALSE)
        } else {
          query <- trimws(strsplit(input$query_text, "\r?\n")[[1]])
          query <- query[nzchar(query)]
          if (length(query) && !startsWith(query[1], ">")) query <- c(">query_1", query)
        }
        if (!length(query)) stop("Please paste or upload at least one query sequence.")
        writeLines(query, file.path(work, "query.fasta"))

        # Database
        setProgress(0.3, detail = "Preparing database")
        db <- switch(input$db_mode,
          upload = {
            if (is.null(input$db_file)) stop("Please upload a FASTA file for the database.")
            build_db(input$db_file$datapath)
          },
          fasta_path = {
            p <- normalizePath(trimws(input$db_fasta_path), "/", mustWork = FALSE)
            if (!file.exists(p)) stop("FASTA file not found: ", p)
            build_db(p)
          },
          db_path = {
            p <- trimws(input$db_prefix)
            if (!nzchar(p)) stop("Please enter the path of the BLAST database.")
            p <- normalizePath(sub("\\.(n[a-z]{2}|[0-9]+\\.n[a-z]{2})$", "", p), "/", mustWork = FALSE)
            if (!dir.exists(dirname(p))) stop("Folder not found: ", dirname(p))
            p
          })

        # Search
        setProgress(0.6, detail = "Searching")
        args <- c("-query", shQuote(file.path(work, "query.fasta")),
                  "-db", basename(db), "-task", input$task,
                  "-outfmt", shQuote(paste(6, paste(out_cols, collapse = " "))),
                  "-out", shQuote(file.path(work, "hits.tsv")))
        opt <- function(flag, value) if (isTRUE(!is.na(value))) c(flag, format(value))
        args <- c(args,
                  opt("-evalue", input$evalue), opt("-max_target_seqs", input$max_hits),
                  opt("-max_hsps", input$max_hsps), opt("-perc_identity", input$perc_identity),
                  opt("-word_size", input$word_size), opt("-num_threads", input$threads))
        run_tool("blastn", args, dirname(db))

        setProgress(0.9, detail = "Reading results")
        hits_file <- file.path(work, "hits.tsv")
        hits <- if (file.exists(hits_file) && file.size(hits_file) > 0) {
          read.delim(hits_file, header = FALSE, quote = "", comment.char = "",
                     col.names = col_names, check.names = FALSE, stringsAsFactors = FALSE)
        } else NULL
      })

      n_q <- sum(startsWith(query, ">"))
      if (is.null(hits)) {
        msg(list(type = "warning", text = sprintf("No hits found for %d query sequence(s).", n_q)))
      } else {
        res(hits)
        msg(list(type = "success", text = sprintf("%d hit(s) for %d of %d query sequence(s).",
                                                   nrow(hits), length(unique(hits$Query)), n_q)))
      }
    }, error = function(e) msg(list(type = "danger", text = conditionMessage(e))))
  })

  output$status <- renderUI({
    m <- msg()
    div(class = paste0("alert alert-", m$type), id = "log", m$text)
  })

  output$downloads <- renderUI({
    req(res())
    tagList(downloadButton("dl_csv", "Download CSV"), downloadButton("dl_tsv", "Download TSV"))
  })

  output$results <- renderDT({
    req(res())
    # Long names are shortened on screen (hover to see them); exports keep them in full
    datatable(res(), rownames = FALSE,
              options = list(pageLength = 25, scrollX = TRUE, columnDefs = list(list(
                targets = 0:1, render = JS(
                  "function(d, type) {",
                  "  if (type !== 'display' || d.length <= 45) return d;",
                  "  var e = $('<div>').text(d).html();",
                  "  return '<span title=\"' + e + '\">' + $('<div>').text(d.substr(0, 45)).html() + '&hellip;</span>';",
                  "}")))))
  })

  stamp <- function(ext) function() paste0("blast_results_", format(Sys.time(), "%Y%m%d_%H%M%S"), ext)
  output$dl_csv <- downloadHandler(stamp(".csv"), function(file) write.csv(res(), file, row.names = FALSE))
  output$dl_tsv <- downloadHandler(stamp(".tsv"), function(file)
    write.table(res(), file, sep = "\t", quote = FALSE, row.names = FALSE))
}

shinyApp(ui, server)
