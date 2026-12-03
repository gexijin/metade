#!/usr/bin/env Rscript

# Stage 3: execute validated Stage-2 declarative designs.  This program has no
# model client dependency and never calls an LLM.

source("R/stage2_common.R")

STAGE2_LFC_SHRINK_TYPE <- "ashr"

load_unit_counts <- function(u) {
  a4 <- archs4_counts(u$h5file,u$gse)
  if (is.null(a4)) stop("analysis unit is absent from its ARCHS4 matrix",call.=FALSE)
  keep <- u$samples$gsm[u$samples$gsm%in%colnames(a4$counts)]
  if (!identical(keep,u$samples$gsm))
    stop("matrix membership changed: not every validated GSM is present",call.=FALSE)
  counts <- a4$counts[,keep,drop=FALSE]
  symbols <- as.character(rhdf5::h5read(u$h5file,"meta/genes/symbol"))
  genes <- as.character(rhdf5::h5read(u$h5file,"meta/genes/ensembl_gene"))
  rhdf5::H5close()
  symbol <- symbols[match(rownames(counts),genes)]
  list(counts=counts,symbol=setNames(symbol,rownames(counts)),
       matrix_hash=execution_matrix_hash(counts,setNames(symbol,rownames(counts))))
}

# Result CSVs contain both statistics derived from counts and ARCHS4's gene-symbol
# annotation. Both therefore participate in execution reuse provenance.
execution_matrix_hash <- function(counts, symbol)
  digest(list(counts=counts,symbol=symbol),algo="sha256")

canonical_coldata <- function(canonical,u) {
  cd <- data.frame(.gsm=u$samples$gsm,stringsAsFactors=FALSE)
  for(f in canonical$factors) {
    raw <- switch(f$source_kind,
      characteristic=attr_column(u$attrs,f$source_field),
      title=flatten_ws(u$samples$title),
      source_name=flatten_ws(u$samples$source_name_ch1),
      treatment_protocol=flatten_ws(u$samples$treatment_protocol_ch1),
      sample_column=flatten_ws(u$samples[[f$source_field]]),
      stop("invalid canonical source",call.=FALSE))
    mr <- vapply(f$map,function(z)z$raw,character(1))
    ml <- vapply(f$map,function(z)z$level,character(1))
    cd[[f$name]] <- factor(ml[match(raw,mr)],levels=f$levels)
    if (anyNA(cd[[f$name]])) stop("canonical map no longer covers ",f$name,call.=FALSE)
  }
  rownames(cd)<-cd$.gsm
  cd
}

stage2_build_dds <- function(counts,cd,formula_text,group) {
  if (!requireNamespace("DESeq2",quietly=TRUE)) stop("DESeq2 is not installed",call.=FALSE)
  if (nrow(cd)<STAGE2_MIN_N) stop("fewer than four included samples",call.=FALSE)
  if (!identical(rownames(cd),colnames(counts))) stop("counts/colData GSM order differs",call.=FALSE)
  if (anyNA(cd)) stop("colData contains an unmapped value",call.=FALSE)
  formula <- as.formula(formula_text)
  mm <- model.matrix(formula,cd)
  if (qr(mm)$rank<ncol(mm)) stop("execution model matrix is rank deficient",call.=FALSE)
  # The pre-filter adapts to this contrast's own replication (stage2_gene_filter).
  # "No genes pass" is a more likely real outcome under it than under an absolute
  # threshold, so this stays a caught per-contrast failure rather than a crash.
  m <- counts[stage2_gene_filter(counts,group),,drop=FALSE]
  if (!nrow(m)) stop("no genes pass the count filter",call.=FALSE)
  if (any(m<0) || any(m!=round(m))) stop("ARCHS4 input is not non-negative integer counts",call.=FALSE)
  set.seed(1)
  dds <- DESeq2::DESeqDataSetFromMatrix(m,cd,design=formula)
  # poscounts, not the default "ratio". Median-of-ratios needs a gene with NO zero
  # in any sample; the more samples a contrast includes the less likely one exists,
  # and at 1,676 samples none did -- "every gene contains at least one zero".
  # Uniform rather than a fallback: a fallback would normalise large studies one way
  # and small ones another, and the meta-analysis pools them. EXECUTION_SRC versions
  # the choice.
  DESeq2::DESeq(dds,quiet=TRUE,sfType="poscounts")
}

interaction_contrast_vector <- function(dds,c) {
  cd <- as.data.frame(SummarizedExperiment::colData(dds))
  formula <- DESeq2::design(dds)
  vars <- all.vars(formula)
  template <- cd[1,vars,drop=FALSE]
  refs <- lapply(cd[,vars,drop=FALSE],function(x) if(is.factor(x))levels(x)[1] else x[[1]])
  row_for <- function(primary,modifier) {
    z<-template
    for(nm in vars) if(is.factor(cd[[nm]]))
      z[[nm]]<-factor(refs[[nm]],levels=levels(cd[[nm]])) else z[[nm]]<-refs[[nm]]
    z[[c$factor]]<-factor(primary,levels=levels(cd[[c$factor]]))
    z[[c$modifier_factor]]<-factor(modifier,levels=levels(cd[[c$modifier_factor]]))
    model.matrix(formula,z)[1,]
  }
  v <- row_for(c$numerator,c$modifier_numerator)-row_for(c$denominator,c$modifier_numerator)-
       row_for(c$numerator,c$modifier_denominator)+row_for(c$denominator,c$modifier_denominator)
  if (length(v)!=ncol(model.matrix(formula,cd)))
    stop("interaction contrast vector does not match fitted coefficients",call.=FALSE)
  unname(v)
}

stage2_run_contrast <- function(dds,c,symbol,out_path) {
  if (!requireNamespace("ashr",quietly=TRUE))
    stop("ashr is required for DESeq2 log2-fold-change shrinkage",call.=FALSE)
  raw <- if (c$type=="main")
    DESeq2::results(dds,contrast=c(c$factor,c$numerator,c$denominator)) else
    DESeq2::results(dds,contrast=interaction_contrast_vector(dds,c))
  shrunk <- DESeq2::lfcShrink(dds=dds,res=raw,type=STAGE2_LFC_SHRINK_TYPE,quiet=TRUE)
  df <- as.data.frame(raw); sdf <- as.data.frame(shrunk)
  if (!identical(rownames(df),rownames(sdf)))
    stop("shrunken and raw DESeq2 results have different gene order",call.=FALSE)
  out <- data.frame(
    ensembl_gene=rownames(df),
    archs4_gene_symbol=unname(symbol[rownames(df)]),
    base_mean=df$baseMean,
    fold_change=2^df$log2FoldChange,
    log2_fold_change=df$log2FoldChange,
    standard_error=df$lfcSE,
    shrunken_fold_change=2^sdf$log2FoldChange,
    shrunken_log2_fold_change=sdf$log2FoldChange,
    shrunken_lfc_posterior_sd=sdf$lfcSE,
    statistic=df$stat,
    p_value=df$pvalue,
    adjusted_p_value=df$padj,
    stringsAsFactors=FALSE)
  dir.create(dirname(out_path),recursive=TRUE,showWarnings=FALSE)
  tmp<-paste0(out_path,".tmp-",Sys.getpid())
  write.csv(out,tmp,row.names=FALSE,na="")
  if (!file.rename(tmp,out_path)) { unlink(tmp); stop("could not atomically publish result CSV",call.=FALSE) }
  ok<-!is.na(df$padj); sig<-ok & df$padj<0.05
  top<-if(any(ok))which(ok)[which.min(df$padj[ok])] else NA_integer_
  list(n_genes=nrow(df),n_deg=sum(sig),n_up=sum(sig & df$log2FoldChange>0),
       n_down=sum(sig & df$log2FoldChange<0),
       top_gene=if(is.na(top))NA_character_ else rownames(df)[top],
       top_padj=if(is.na(top))NA_real_ else df$padj[top],result_path=out_path)
}

record_execution_result <- function(con,u,c,status,canonical_hash,matrix_fingerprint,
                                    matrix_hash,summary=NULL,error=NA_character_) {
  dbExecute(con,"INSERT OR REPLACE INTO de_result
    (contrast_id,analysis_id,gse,status,contrast_type,factor,numerator,denominator,
     n_samples,n_genes,n_deg,n_up,n_down,top_gene,top_padj,result_path,
     canonical_hash,matrix_fingerprint,matrix_hash,execution_src,error,run_at)
    VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",params=list(c$contrast_id,
      u$analysis_id,u$gse,status,c$type,c$factor,c$numerator,c$denominator,
      length(c$included_gsms),summary$n_genes%||%NA,summary$n_deg%||%NA,
      summary$n_up%||%NA,summary$n_down%||%NA,summary$top_gene%||%NA,
      summary$top_padj%||%NA,summary$result_path%||%NA,canonical_hash,
      matrix_fingerprint,matrix_hash,EXECUTION_SRC,error,stage2_now()))
}

execution_attempt_start <- function(con,u,row) {
  id<-stage2_id("execute")
  dbExecute(con,"INSERT INTO de_execution_attempt
    (attempt_id,run_id,analysis_id,platform,organism,design_src,execution_src,snapshot,
     canonical_hash,code_hash,brief_hash,matrix_fingerprint,worker_pid,started_at,status)
     VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
    params=list(id,Sys.getenv("GEOMINE_RUN_ID",""),u$analysis_id,
      u$platform,u$organism,row$run_design_src,EXECUTION_SRC,row$run_snapshot,row$canonical_hash,
      row$code_hash,row$brief_hash,
      row$matrix_fingerprint,Sys.getpid(),stage2_now(),"in_progress"))
  list(id=id,started=Sys.time())
}

execution_attempt_finish <- function(con,a,status,matrix_hash=NA_character_,stdout="",
                                     stderr="",error=NA_character_) {
  dbExecute(con,"UPDATE de_execution_attempt SET finished_at=?,elapsed_s=?,status=?,
    matrix_hash=?,stdout=?,stderr=?,error=? WHERE attempt_id=?",params=list(stage2_now(),
      as.numeric(difftime(Sys.time(),a$started,units="secs")),status,matrix_hash,
      stdout,stderr,error,a$id))
}

execute_one <- function(store_con,geo_con,analysis_id,force=FALSE,counts_loader=load_unit_counts) {
  row<-dbGetQuery(store_con,"SELECT s.*,r.model AS run_model,r.effort AS run_effort,
    r.design_src AS run_design_src,r.prompt_hash AS run_prompt_hash,r.snapshot AS run_snapshot
    FROM de_script s JOIN de_codegen_run r ON r.run_id=s.run_id
    WHERE s.analysis_id=?",params=list(analysis_id))
  if(nrow(row)!=1L || row$status[[1]]!="validated") stop("no validated stored design for ",analysis_id,call.=FALSE)
  if(row$run_design_src[[1]]!=DESIGN_SRC) stop("stored design schema is stale",call.=FALSE)
  if(row$run_model[[1]]!=STAGE2_MODEL || row$run_effort[[1]]!=STAGE2_EFFORT ||
     row$run_snapshot[[1]]!=GEOMETADB_SNAPSHOT ||
     row$run_prompt_hash[[1]]!=CURRENT_STAGE2_PROMPT_HASH)
    stop("stored codegen provenance is stale",call.=FALSE)
  p<-parse_analysis_id(analysis_id)
  if(row$gse[[1]]!=p$gse || row$platform[[1]]!=p$platform || row$organism[[1]]!=p$organism)
    stop("analysis_id disagrees with stored routing fields",call.=FALSE)
  unit<-data.frame(gse=p$gse,organism=p$organism,platform=p$platform,analysis_id=analysis_id,
                   gsms_json=row$gsms_json[[1]],stringsAsFactors=FALSE)
  u<-prepare_analysis_unit(geo_con,unit)
  if(u$brief_hash!=row$brief_hash[[1]]) stop("brief hash changed; regenerate design",call.=FALSE)
  if(u$matrix_fingerprint!=row$matrix_fingerprint[[1]]) stop("matrix fingerprint changed; regenerate design",call.=FALSE)
  code<-row$script[[1]]
  if(stage2_hash(code)!=row$code_hash[[1]]) stop("stored code hash mismatch",call.=FALSE)
  canonical<-validate_stored_design(code,u)
  ch<-attr(canonical,"canonical_hash")
  if(ch!=row$canonical_hash[[1]]) stop("canonical design hash mismatch",call.=FALSE)
  materialize_execution_plan(store_con,canonical)
  a<-execution_attempt_start(store_con,u,row)
  logs<-character(); warns<-character()
  message_lines<-character()
  message_con<-textConnection("message_lines","w",local=TRUE)
  sink(message_con,type="message")
  stdout_lines<-capture.output(result<-tryCatch(withCallingHandlers({
    loaded<-counts_loader(u)
    mh<-loaded$matrix_hash
    prior<-dbGetQuery(store_con,"SELECT status,canonical_hash,matrix_fingerprint,matrix_hash,
      execution_src
      FROM de_study WHERE analysis_id=?",params=list(analysis_id))
    reused <- !force && nrow(prior)==1L && prior$status[[1]]=="ok" &&
      prior$canonical_hash[[1]]==ch && prior$matrix_fingerprint[[1]]==u$matrix_fingerprint &&
      prior$matrix_hash[[1]]==mh && identical(prior$execution_src[[1]],EXECUTION_SRC)
    if(reused) list(reused=TRUE,matrix_hash=mh) else {
      cd<-canonical_coldata(canonical,u)
      cache<-new.env(parent=emptyenv())
      for(c in canonical$contrasts) {
      already<-dbGetQuery(store_con,"SELECT status,canonical_hash,matrix_fingerprint,matrix_hash,
        execution_src
        FROM de_result WHERE contrast_id=?",params=list(c$contrast_id))
      if(!force && nrow(already)==1L && already$status[[1]]=="ok" &&
         already$canonical_hash[[1]]==ch && already$matrix_fingerprint[[1]]==u$matrix_fingerprint &&
         already$matrix_hash[[1]]==mh && identical(already$execution_src[[1]],EXECUTION_SRC)) next
      one<-tryCatch({
        ids<-as.character(unlist(c$included_gsms,use.names=FALSE))
        subcd<-droplevels(cd[ids,,drop=FALSE]); subcounts<-loaded$counts[,ids,drop=FALSE]
        # The group enters the key: the pre-filter now depends on it, so two
        # contrasts sharing a sample set and formula but keyed on different groups
        # no longer describe the same fit.
        key<-stage2_hash(paste(c$raw_execution$formula,stage2_group_key(c),
                               paste(ids,collapse=",")))
        if(!exists(key,envir=cache,inherits=FALSE)) {
          logs<-c(logs,sprintf("fit %s (%d samples)",c$contrast_id,length(ids)))
          assign(key,stage2_build_dds(subcounts,subcd,c$raw_execution$formula,
                                      stage2_filter_group(subcd,c)),envir=cache)
        }
        dds<-get(key,envir=cache,inherits=FALSE)
        out_path<-file.path(STAGE2_RESULTS,u$analysis_id,paste0(c$contrast_id,".csv"))
        summary<-stage2_run_contrast(dds,c,loaded$symbol,out_path)
        record_execution_result(store_con,u,c,"ok",ch,u$matrix_fingerprint,mh,summary)
        logs<-c(logs,paste("ok",c$contrast_id)); TRUE
      },error=function(e){
        err<-conditionMessage(e)
        record_execution_result(store_con,u,c,"failed",ch,u$matrix_fingerprint,mh,error=err)
        warns<<-c(warns,paste(c$contrast_id,err)); FALSE
      })
      }
      rs<-dbGetQuery(store_con,"SELECT contrast_id,status FROM de_result WHERE analysis_id=?
        AND canonical_hash=? AND matrix_fingerprint=? AND matrix_hash=? AND execution_src=?",
        params=list(analysis_id,ch,u$matrix_fingerprint,mh,EXECUTION_SRC))
      planned<-vapply(canonical$contrasts,function(z)z$contrast_id,character(1))
      good<-rs$contrast_id[rs$status=="ok"]
      all_ok<-setequal(planned,good)
      status<-if(all_ok)"ok" else if(length(intersect(planned,good)))"partial" else "failed"
      dbExecute(store_con,"INSERT OR REPLACE INTO de_study
        (analysis_id,gse,platform,organism,status,n_samples,n_contrasts_planned,
         n_contrasts_ok,canonical_hash,code_hash,brief_hash,matrix_fingerprint,
         matrix_hash,execution_src,output,error,run_at) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        params=list(analysis_id,u$gse,u$platform,u$organism,status,nrow(u$samples),
          length(planned),length(intersect(planned,good)),ch,row$code_hash[[1]],u$brief_hash,
          u$matrix_fingerprint,mh,EXECUTION_SRC,paste(logs,collapse="\n"),
          if(length(warns))paste(warns,collapse="\n") else NA,stage2_now()))
      list(status=status,matrix_hash=mh,reused=FALSE)
    }
  },warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart("muffleWarning")}),
  error=function(e)e),type="output")
  sink(type="message");close(message_con)
  captured_out<-paste(c(logs,stdout_lines),collapse="\n")
  captured_err<-paste(c(message_lines,warns),collapse="\n")
  if(inherits(result,"error")) {
    err<-conditionMessage(result)
    execution_attempt_finish(store_con,a,"failed",stdout=captured_out,
                             stderr=captured_err,error=err)
    for(c in canonical$contrasts) {
      old<-dbGetQuery(store_con,"SELECT status,canonical_hash,matrix_fingerprint,execution_src
        FROM de_result
        WHERE contrast_id=?",params=list(c$contrast_id))
      if(!nrow(old)||old$status[[1]]!="ok"||old$canonical_hash[[1]]!=ch||
         old$matrix_fingerprint[[1]]!=u$matrix_fingerprint||
         !identical(old$execution_src[[1]],EXECUTION_SRC))
        record_execution_result(store_con,u,c,"failed",ch,u$matrix_fingerprint,NA,error=err)
    }
    dbExecute(store_con,"INSERT OR REPLACE INTO de_study
      (analysis_id,gse,platform,organism,status,n_samples,n_contrasts_planned,
       n_contrasts_ok,canonical_hash,code_hash,brief_hash,matrix_fingerprint,
       matrix_hash,execution_src,output,error,run_at) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
      params=list(analysis_id,u$gse,u$platform,u$organism,"failed",nrow(u$samples),
        length(canonical$contrasts),0L,ch,row$code_hash[[1]],u$brief_hash,
        u$matrix_fingerprint,NA,EXECUTION_SRC,captured_out,err,stage2_now()))
    stop(err,call.=FALSE)
  }
  execution_attempt_finish(store_con,a,if(isTRUE(result$reused))"reused" else result$status,
    result$matrix_hash,captured_out,captured_err)
  msg("%s: execution %s",analysis_id,if(isTRUE(result$reused))"reused" else toupper(result$status))
  invisible(result)
}

EXEC_USAGE<-paste("Usage:",
  "  Rscript R/execute_deseq2.R --all",
  "  Rscript R/execute_deseq2.R GSE123 [GSE456 ...]",
  "  Rscript R/execute_deseq2.R --analysis-id GSE123__archs4_rnaseq__human",
  "  [--limit N] [--force]",sep="\n")

execute_main<-function(args=commandArgs(trailingOnly=TRUE)){
  if(!length(args)){cat(EXEC_USAGE,"\n");return(invisible())}
  force<-"--force"%in%args; limit<-if("--limit"%in%args)as.integer(args[match("--limit",args)+1L])else Inf
  con<-dbConnect(SQLite(),STAGE2_DB); geo<-open_geometadb()
  on.exit({dbDisconnect(con);dbDisconnect(geo)},add=TRUE)
  dbExecute(con,"PRAGMA journal_mode=WAL");dbExecute(con,"PRAGMA busy_timeout=180000");init_execution_store(con)
  ids<-if("--analysis-id"%in%args)args[match("--analysis-id",args)+1L] else {
    q<-dbGetQuery(con,"SELECT s.analysis_id,s.gse FROM de_script s
      JOIN de_codegen_run r ON r.run_id=s.run_id WHERE s.status='validated'
      AND r.design_src=? AND r.model=? AND r.effort=? AND r.prompt_hash=? AND r.snapshot=?",
      params=list(DESIGN_SRC,STAGE2_MODEL,STAGE2_EFFORT,CURRENT_STAGE2_PROMPT_HASH,
                  GEOMETADB_SNAPSHOT))
    if("--all"%in%args)q$analysis_id else q$analysis_id[q$gse%in%toupper(args[grepl("^GSE[0-9]+$",toupper(args))])]
  }
  ids<-unique(ids);if(length(ids)>limit)ids<-ids[seq_len(limit)]
  msg("=== Stage 3 execute: %d analysis unit(s) ===",length(ids))
  # A unit fails two ways: execute_one() throws for setup/provenance problems, or it
  # returns normally with a per-contrast failure as status "failed"/"partial". Only
  # the throwing kind was noticed here and neither reached the exit code, so a unit
  # that emitted no contrast at all looked identical to a clean one at the shell.
  ok<-vapply(ids,function(id) tryCatch({
    r<-execute_one(con,geo,id,force)
    isTRUE(r$reused)||identical(r$status,"ok")
  },error=function(e){msg("%s: ERROR: %s",id,conditionMessage(e));FALSE}),logical(1))
  msg("=== %d/%d unit(s) ok ===",sum(ok),length(ok))
  invisible(ok)
}

# Sourcing this file (tests, deg/, execute_parallel.R) must stay inert, so the exit
# code is set here rather than inside execute_main().
if(sys.nframe()==0L&&!all(execute_main()))quit(status=1L,save="no")
