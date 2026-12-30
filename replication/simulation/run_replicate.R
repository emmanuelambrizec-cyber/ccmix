## One Monte Carlo replicate of the complete procedure (Algorithm 2); the stages are in replicate_body.R.
## Usage:  Rscript run_replicate.R <SET> <n> <r> [<cores>]
## The body is read with source(), which parses the whole file before running it, so editing files while jobs run cannot corrupt a running job.
.self <- local({ x <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(x)) dirname(normalizePath(sub("^--file=", "", x))) else getwd() })
source(file.path(.self, "replicate_body.R"))
