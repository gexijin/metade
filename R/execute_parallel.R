#!/usr/bin/env Rscript

# Parallel execution of validated stored designs. Keep worker counts conservative:
# each worker can hold a full unit count matrix and one or more DESeqDataSets.

suppressPackageStartupMessages(library(parallel))
source("R/execute_deseq2.R")

execute_parallel_main<-function(args=commandArgs(trailingOnly=TRUE)){
  workers<-if(length(args)&&grepl("^[0-9]+$",args[[1]]))as.integer(args[[1]])else 6L
  limit<-if("--limit"%in%args)as.integer(args[match("--limit",args)+1L])else Inf
  con<-dbConnect(SQLite(),STAGE2_DB);init_execution_store(con)
  ids<-dbGetQuery(con,"SELECT s.analysis_id FROM de_script s
    JOIN de_codegen_run r ON r.run_id=s.run_id WHERE s.status='validated'
    AND r.design_src=? AND r.model=? AND r.effort=? AND r.prompt_hash=? AND r.snapshot=?",
    params=list(DESIGN_SRC,STAGE2_MODEL,STAGE2_EFFORT,CURRENT_STAGE2_PROMPT_HASH,
                GEOMETADB_SNAPSHOT))$analysis_id
  dbDisconnect(con);if(length(ids)>limit)ids<-ids[seq_len(limit)]
  msg("=== parallel Stage-3 execution: %d units, %d workers ===",length(ids),workers)
  worker<-function(id){
    geo<-open_geometadb();con<-dbConnect(SQLite(),STAGE2_DB);dbExecute(con,"PRAGMA busy_timeout=180000")
    on.exit({dbDisconnect(geo);dbDisconnect(con)},add=TRUE)
    # A reused unit returns list(reused=TRUE,...) with NO $status, so the old
    # `execute_one(...)$status` handed back NULL and the tally below aborted the
    # whole sweep on the first already-executed unit.
    tryCatch({r<-execute_one(con,geo,id)
              isTRUE(r$reused)||identical(r$status,"ok")},
             error=function(e){msg("%s: ERROR: %s",id,conditionMessage(e));FALSE})
  }
  res<-mclapply(ids,worker,mc.cores=workers,mc.preschedule=FALSE)
  # isTRUE() also covers a worker that died and returned a try-error. Matching only
  # an "error:" prefix, as before, reported "failed"/"partial" units as fine.
  ok<-vapply(res,isTRUE,logical(1))
  msg("=== %d/%d unit(s) ok ===",sum(ok),length(ok))
  invisible(ok)
}

if(sys.nframe()==0L&&!all(execute_parallel_main()))quit(status=1L,save="no")
