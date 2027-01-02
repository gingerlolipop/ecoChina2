# EcoChina2 | Niche novelty: losing the last joint analogue
# RStudio Console: setwd("H:/Jing/ecoChina2")
# source("script/EcoChina2_niche_novelty.R", encoding="UTF-8")
# Read-only inputs. First reconstruct logical bounds from the checked Git tables
# (base R). Then use terra to pair the original scores on the prediction drive.
# No Top-k labels, no refitting. All areas are cell-area weighted, in km^2.
# Each future window is compared independently with 1961-1990. "New" does
# not mean the first time a site crossed a threshold or a permanent change.
local({
  root <- normalizePath(Sys.getenv("ECOCHINA2_DIR", unset=getwd()), "/", mustWork=TRUE)
  if (basename(root) == "script") root <- dirname(root)
  path <- function(...) file.path(root, ...)
  prior <- path("figures","soil_overlay_checked")
  out <- path("figures","niche_novelty")
  if (!dir.exists(out) && !dir.create(out, recursive=TRUE)) stop("Cannot create ",out)
  done <- file.path(out,"SUCCESS.txt")
  if (file.exists(done) && !file.remove(done)) stop("Close SUCCESS.txt and rerun.")
  msg <- function(...) { message(format(Sys.time(), "%H:%M:%S"), "  ", ...); flush.console() }
  save_table <- function(d,n) write.csv(d,file.path(out,paste0(n,".csv")),row.names=FALSE,na="")
  check <- function(x,y,tol=1e-4,what="check") {
    if(length(x)!=length(y) || !length(x) || any(!is.finite(x)) || any(!is.finite(y)) ||
       any(abs(as.vector(x)-as.vector(y))>tol)) stop("Failed ",what,". Check input versions, grids and thresholds.",call.=FALSE)
  }
  pct <- function(x,y) ifelse(y>1e-8, 100*x/y, NA_real_)
  ids <- c(1:7,9:50,52:55)
  K <- length(ids)
  periods <- c("2011-2040","2041-2070","2071-2100")
  sc <- c("normal",paste0(periods,"SSP245"),paste0(periods,"SSP585"))
  gates <- c(.1,.15,.2,.25,.3,.4,.5)
  main <- match(.2,gates)
  late <- c(4L,7L)
  expected_n <- 12374320
  expected_area <- 8487854.50016239
  archive <- file.path(prior,c("common_grid_counts.csv","coverage_by_zone.csv","no_analogue.csv"))
  if (!all(file.exists(archive))) stop("Missing checked inputs. Restore the soil_overlay_checked outputs from clean:\n",
                                        paste(archive[!file.exists(archive)],collapse="\n"))
  tab <- read.csv(archive[1],stringsAsFactors=FALSE)
  valid <- read.csv(archive[2],stringsAsFactors=FALSE)
  total <- read.csv(archive[3],stringsAsFactors=FALSE)
  stopifnot(nrow(tab)==2968L,nrow(valid)==371L,nrow(total)==56L,
            all(table(tab$scenario,tab$gate,tab$zone)==1),
            all(table(total$scenario,total$soil_gate)==1),
            all(table(valid$scenario,valid$zone)==1),
            setequal(tab$scenario,sc),setequal(tab$gate,c(0,gates)),setequal(tab$zone,ids),
            setequal(valid$scenario,sc),setequal(valid$zone,paste0("Z",ids)),
            all(tab$unmatched_km2>=0),all(tab$unmatched_km2<=tab$km2+1e-6))
  tab <- tab[order(match(tab$scenario,sc),tab$gate,tab$zone),]
  valid <- valid[order(match(valid$scenario,sc),match(valid$zone,paste0("Z",ids))),]
  total <- total[order(match(total$scenario,sc),total$soil_gate),]
  stopifnot(identical(total$scenario,rep(sc,each=8L)),all(total$soil_gate==rep(c(0,gates),7L)))
  at <- function(name) array(tab[[name]],c(K,8,7))
  V <- at("cells"); A <- at("km2"); U <- at("unmatched_km2"); M <- at("mean_count")
  area <- A[,1,1]
  check(sum(area),expected_area,.05,"published area")
  check(sum(V[,1,1]),expected_n,0,"published cell count")
  check(A,rep(area,56),1e-4,"constant zone areas")
  check(V,rep(V[,1,1],56),0,"constant zone counts")
  check(A[,1,],valid$retained_km2,1e-4,"complete-case area")
  check(V[,1,],valid$retained_cells,0,"complete-case count")
  check(colSums(U),total$all_unmatched_km2,.001,"unmatched areas")
  check(colSums(M*A)/sum(area),total$mean_count,1e-7,"match counts")
  stopifnot(all(U[,2:8,]>=U[,1:7,]-1e-5),all(M[,2:8,]<=M[,1:7,]+1e-9))

  # Area bounds. A zone has area A and reference-unmatched area B.
  # For a future class of area X, its portion that had a reference match
  # is in [max(0,X-B), min(X,A-B)]. Bound the numerator and its disjoint
  # complement within zones, sum areas, THEN take ratios. Not a CI.
  bound_one <- function(s,g) {
    b <- U[,g+1,1]; f <- U[,g+1,s]; c0 <- U[,1,s]; m <- pmax(f-c0,0)
    lo <- function(x) pmax(0,x-b)
    hi <- function(x) pmax(0,pmin(x,area-b))
    v <- cbind(grid_km2=area,reference_zero_km2=b,target_zero_km2=f,
               target_no_climate_km2=c0,target_climate_pass_joint_zero_km2=m,
               new_min_km2=lo(f),new_max_km2=hi(f),
               new_mismatch_min_km2=lo(m),new_mismatch_max_km2=hi(m),
               new_no_climate_min_km2=lo(c0),new_no_climate_max_km2=hi(c0))
    v <- as.data.frame(rbind(colSums(v),v))
    v$new_mismatch_min_pct <- with(v,pct(new_mismatch_min_km2,new_mismatch_min_km2+new_no_climate_max_km2))
    v$new_mismatch_max_pct <- with(v,pct(new_mismatch_max_km2,new_mismatch_max_km2+new_no_climate_min_km2))
    # If a zone can have zero losses, percentages are conditional on a positive loss.
    v$new_mismatch_min_pct[v$new_max_km2>1e-8 & v$new_no_climate_max_km2<=1e-8] <- 100
    v$new_mismatch_max_pct[v$new_max_km2>1e-8 & v$new_mismatch_max_km2<=1e-8] <- 0
    v$new_no_climate_min_pct <- 100-v$new_mismatch_max_pct
    v$new_no_climate_max_pct <- 100-v$new_mismatch_min_pct
    data.frame(scenario=sc[s],soil_gate=gates[g],reference_zone=c("All",paste0("Z",ids)),v)
  }
  bounds <- do.call(rbind,lapply(2:7,function(s)
    do.call(rbind,lapply(seq_along(gates),function(g) bound_one(s,g)))))
  save_table(bounds,"novelty_bounds")
  msg("Logical bounds computed from the archived zone areas (not confidence intervals).")
  print(subset(bounds,soil_gate==.2 & reference_zone=="All",
               select=c(scenario,new_min_km2,new_max_km2,new_mismatch_min_pct,new_mismatch_max_pct)),
        digits=6,row.names=FALSE)
# Maps use a regular sample. All bar lengths and labels use full-resolution cell areas.
draw_novelty <- function(nat, zone, maps, out) {
  nat <- as.data.frame(nat)
  zone <- as.data.frame(zone)
  periods <- c("2011-2040","2041-2070","2071-2100")
  ids <- c(paste0(periods,"SSP245"), paste0(periods,"SSP585"))
  stopifnot(length(maps)==2L, all(vapply(maps,is.matrix,logical(1))),
            identical(dim(maps[[1]]),dim(maps[[2]])),
            nrow(nat)==6L, setequal(nat$scenario,ids))
  nat <- nat[match(ids,nat$scenario),,drop=FALSE]
  late <- ids[c(3,6)]
  foc <- zone[zone$scenario %in% late & zone$zone %in% c(2L,29L),,drop=FALSE]
  key <- paste(rep(c(2,29),each=2), rep(late,2))
  zkey <- paste(foc$zone,foc$scenario)
  stopifnot(nrow(foc)==4L,setequal(zkey,key))
  foc <- foc[match(key,zkey),,drop=FALSE]
  a <- c(nat$new_no_climate_km2, foc$new_no_climate_km2)
  b <- c(nat$new_mismatch_km2, foc$new_mismatch_km2)
  stopifnot(length(a)==10L,length(b)==10L,all(is.finite(c(a,b))),all(c(a,b)>=0))
  area <- a+b
  share <- ifelse(area>0,100*b/area,NA_real_)
  fmt <- function(p) {
    ifelse(is.na(p), "\u2013", ifelse(p>0 & p<.05,"<0.1%",
      ifelse(p>=99.95 & p<100,">99.9%",sprintf("%.1f%%",p))))
  }
  nd <- "\u2013"
  yr <- sub("-",nd,periods,fixed=TRUE)
  ssp <- paste0("SSP",c(2,5),nd,c("4.5","8.5"))
  W <- 520; H <- 453
  ink <- "#172E3B"; muted <- "#455D69"; grid <- "#D9E2E6"
  blue <- "#344E6B"; red <- "#C34817"; other <- "#D9DFE2"
  txt <- function(x,y,s,sz=8,col=ink,bold=FALSE,adj=0)
    text(x,H-y,s,cex=sz/10,col=col,font=if(bold)2 else 1,adj=c(adj,.5))
  line <- function(x,y,u,v,col=grid,lw=.7)
    segments(x,H-y,u,H-v,col=col,lwd=lw,lend=1)
  box <- function(x,y,u,v,col) rect(x,H-y,u,H-v,col=col,border=NA)
  headp <- function(x,y,letter,title,sub) {
    txt(x,y,letter,11,ink,TRUE); txt(x+15,y,title,9.3,ink,TRUE)
    txt(x+15,y+13,sub,7.7,muted)
  }
  draw <- function() {
    par(mar=rep(0,4),family="sans",xaxs="i",yaxs="i",xpd=NA)
    plot.new(); plot.window(xlim=c(0,W),ylim=c(0,H))
    for (j in 1:2) {
      x <- c(5,270)[j]
      total <- format(round(area[j*3]),big.mark=",",scientific=FALSE,trim=TRUE)
      headp(x,11,LETTERS[j],paste0(ssp[j],", ",yr[3]),
            paste0(total," km\u00b2 newly unmatched"))
      m <- maps[[j]]
      stopifnot(all(is.na(m) | m %in% 1:5))
      cols <- c(other,blue,red,other,other)[as.integer(m)]
      cols[is.na(cols)] <- "#FFFFFF"
      img <- as.raster(matrix(cols,nrow=nrow(m),ncol=ncol(m)))
      # Row one is north. Preserve the aspect ratio of the sampled grid.
      scale <- min(243/ncol(m),151/nrow(m))
      hw <- ncol(m)*scale/2; hh <- nrow(m)*scale/2
      cx <- x+122.5; cy <- H-109
      rasterImage(img,cx-hw,cy-hh,cx+hw,cy+hh,interpolate=FALSE)
    }
    # The same two colours represent the two pathways in all four panels.
    leg <- c("No climatic match",paste0("Climate",nd,"soil mismatch"),"Other evaluated cells")
    len <- 11+strwidth(leg,cex=.81)
    lx <- (W-sum(len)-50)/2+c(0,cumsum(len[1:2]+25))
    box(lx,194,lx+7,201,c(blue,red,other)); txt(lx+11,197.5,leg,8.1)
    headp(5,222,"C","Area losing all joint matches","Area by period and scenario (thousand km\u00b2)")
    headp(270,222,"D","Pathways in two reference zones",
          paste0("Share of newly unmatched area in ",yr[3]," (%)"))
    # National totals, in thousands of square kilometres.
    X0 <- 61; X1 <- 205
    tick <- pretty(c(0,max(.001,area[1:6]/1000)),n=4)
    tick <- tick[tick>=0]
    X <- function(x) X0+(X1-X0)*x/max(tick)
    cy <- c(275,295,315,352,372,392)
    line(X(tick),262,X(tick),399)
    txt(X(tick),252,format(tick,trim=TRUE,scientific=FALSE),7.2,muted,adj=.5)
    txt(254,252,"Mismatch",7.2,red,TRUE,1)
    txt(7,c(260,337),ssp,7.8,ink,TRUE)
    txt(54,cy,rep(yr,2),7.6,muted,adj=1)
    box(X0,cy-6,X(a[1:6]/1000),cy+6,blue)
    box(X(a[1:6]/1000),cy-6,X(area[1:6]/1000),cy+6,red)
    txt(254,cy,fmt(share[1:6]),8,red,TRUE,1)
    # Two scenarios per fixed reference zone. Undefined fractions have no bar.
    dx <- function(p) 328+1.41*p
    dy <- c(286,307,363,384)
    txt(dx(seq(0,100,25)),252,seq(0,100,25),7.2,muted,adj=.5)
    txt(514,252,"Mismatch",7.2,red,TRUE,1)
    txt(272,c(267,344),c("Z2   Cold-temperate and montane needleleaf forests",
                         "Z29   Dwarf semi-arboreous deserts"),7.8,ink,TRUE)
    for (y in c(277,354)) line(dx(seq(0,100,25)),y,dx(seq(0,100,25)),y+39)
    txt(321,dy,rep(ssp,2),7.6,muted,adj=1)
    for (k in 1:4) {
      p <- share[k+6L]
      if (!is.finite(p)) next
      y <- dy[k]; mid <- dx(100-p)
      box(dx(0),y-6,mid,y+6,blue); box(mid,y-6,dx(100),y+6,red)
    }
    txt(514,dy,fmt(share[7:10]),8,red,TRUE,1)
    line(6,407,514,407)
    txt(6,418,paste0("Newly unmatched cells had at least one ecotype meeting both criteria in 1961",nd,
                      "1990 and none in the future period."),7.55,ink,TRUE)
    txt(6,430,"Mismatch means that climate and soil each match at least one ecotype, but no ecotype meets both criteria.",7.55,muted)
    txt(6,442,"Climate cutoff 0.40, soil suitability > 0.20. White marks missing data and areas outside the comparison grid.",7.55,muted)
  }
  for (ext in c("pdf","png")) {
    f <- file.path(out,paste0("Niche_novelty.",ext))
    if (ext=="pdf") {
      if (capabilities("cairo")) cairo_pdf(f,width=W/72,height=H/72,pointsize=10,family="sans")
      else pdf(f,width=W/72,height=H/72,pointsize=10,family="Helvetica",
               encoding="WinAnsi.enc",useDingbats=FALSE)
    } else {
      png(f,width=W/72,height=H/72,units="in",res=450,bg="white",pointsize=10,
          type=if(capabilities("cairo")) "cairo" else getOption("bitmapType"))
    }
    tryCatch(draw(),finally=dev.off())
  }
  invisible(NULL)
}

  # Original model outputs used by script/audit_soil_domain.R. Read only.
  rf <- Sys.getenv("ECOCHINA2_REFERENCE_RASTER",path("raster","ecosys_ori.tif"))
  sr <- Sys.getenv("ECOCHINA2_AUDIT_SOIL_SUITABILITY_DIR",path("soil suitability","plain_mf","normal"))
  cr <- Sys.getenv("ECOCHINA2_AUDIT_CLIMATE_SUITABILITY_DIR",path("clim suitability","mf_var"))
  sf <- file.path(sr,paste0("soil_suit_zone",ids,".tif"))
  cf <- lapply(sc,function(s) file.path(cr,s,paste0("clim_suit_zone",ids,".tif")))
  all_inputs <- c(rf,sf,unlist(cf))
  missing <- all_inputs[!file.exists(all_inputs)]
  if(length(missing)) stop("Bounds only. Exact pairing requires the original project drive. Missing ",
                           length(missing)," files, starting with:\n",paste(head(missing,5),collapse="\n"),
                           "\nDo not push a partial run.",call.=FALSE)
  if (!suppressMessages(requireNamespace("terra",quietly=TRUE)))
    stop("For paired results, run install.packages('terra') once in R, then source again.")
  ref <- terra::rast(rf)
  if(terra::nlyr(ref)!=1 || !nzchar(terra::crs(ref))) stop("Review reference raster and CRS.")
  read_grid <- function(files) {
    r <- terra::rast(files)
    if(terra::nlyr(r)!=K || !terra::compareGeom(ref,r,stopOnError=FALSE) ||
       !isTRUE(all.equal(as.vector(terra::ext(ref)),as.vector(terra::ext(r)),tolerance=1e-10)))
      stop("Expected one aligned band for each ecotype. Check ",files[1])
    r
  }
  # Five mutually exclusive states at the two endpoints. A match at
  # both endpoints need not be the same ecotype. Zero at both endpoints
  # says nothing about the years between them.
  classes <- c("matched_both","new_no_climate","new_mismatch","zero_both","gained")
  bands <- c("0","1","2","3+")
  # Return a matrix of grouped counts and km2 with empty categories retained.
  grouped <- function(group,w,n) {
    outm <- matrix(0,n,2L)
    if(length(group)){
      stopifnot(length(group)==length(w),!anyNA(group),min(group)>0,max(group)<=n)
      z <- rowsum(cbind(1,w),group,reorder=FALSE)
      outm[as.integer(rownames(z)),] <- z
    }
    outm
  }
  valid_scores <- function(v) {
    ok <- rowSums(is.finite(v))==K
    if(any(v<0 | v>1,na.rm=TRUE)) stop("Scores must be in [0,1] or NA.")
    ok
  }
  # Cache sufficient cell-level statistics, not copies of the full raster stacks.
  # Columns are C and the seven J counts. C includes all ecotypes meeting
  # the climate cutoff, even if the soil score is exactly zero.
  counts <- function(v,soil) {
    n <- nrow(v)
    ok <- valid_scores(v)
    hit <- which(v>=.40)
    i <- (hit-1L) %% n + 1L
    b <- as.integer(soil[hit])
    z <- matrix(0L,n,8L)
    z[,1] <- tabulate(i,nbins=n)
    for(g in 1:7) z[,g+1L] <- tabulate(i[b>=g],nbins=n)
    z[!ok,] <- 255L
    as.raw(z)
  }
  # The same soil map is used for both dates. A reference joint match
  # guarantees at least one soil-qualified ecotype in the target period.
  # In a new mismatch the climate and soil sets are nonempty but disjoint.
  classify <- function(j0,jt,ct) {
    a <- rep.int(1L,length(j0))
    a[j0>0 & ct==0] <- 2L
    a[j0>0 & ct>0 & jt==0] <- 3L
    a[j0==0 & jt==0] <- 4L
    a[j0==0 & jt>0] <- 5L
    a
  }
  stopifnot(identical(classify(c(1,2,1,0,0),c(1,0,0,0,1),c(1,0,1,1,2)),1:5),
            identical(findInterval(c(0,.2,.200001),gates,left.open=TRUE),c(0L,2L,3L)))
  run <- function() {
    start <- Sys.time()
    cache <- tempfile("ec2_novelty_",tmpdir=Sys.getenv("ECOCHINA2_NOVELTY_TMP",tempdir()))
    if(!dir.create(cache,recursive=TRUE)) stop("Cannot create temporary folder: ",cache)
    on.exit(unlink(cache,recursive=TRUE),add=TRUE)
    msg("1/9  Reading soil scores and fixed reference zones. Cache: ",cache)
    nr <- nrow(ref); nc <- ncol(ref)
    step <- max(1L,floor(60000/nc))
    first <- seq.int(1L,nr,by=step)
    rows <- pmin(step,nr-first+1L)
    chunks <- seq_along(first)
    fn <- function(i,id) file.path(cache,paste0(id,"_",i,".rds"))
    show_progress <- function(i) {
      if(i%%max(1,floor(length(chunks)/4))==0L || i==length(chunks))
        msg("     ",round(100*i/length(chunks)),"%")
    }
    read_block <- function(x,i) terra::readValues(x,row=first[i],nrows=rows[i],mat=TRUE)
    soil_pass <- function() {
      r <- c(ref,terra::cellSize(ref,unit="km"),read_grid(sf))
      terra::readStart(r)
      on.exit(terra::readStop(r))
      for(i in chunks) {
        v <- read_block(r,i)
        ix <- which(v[,1] %in% ids & is.finite(v[,2]) & v[,2]>0)
        if(length(ix)) {
          soil <- v[ix,2L+seq_len(K),drop=FALSE]
          ix <- ix[valid_scores(soil)]
        }
        if(length(ix)){
          # The soil test is strictly greater. left.open treats equality
          # with the threshold as failing. No rounding or zero imputation.
          b <- findInterval(as.vector(v[ix,2L+seq_len(K),drop=FALSE]),gates,left.open=TRUE)
          saveRDS(as.raw(b),fn(i,"soil"),compress=FALSE)
          soil_n <- rowSums(matrix(b,nrow=length(ix))>=main)
        } else soil_n <- integer()
        saveRDS(list(ix=ix,z=match(v[ix,1],ids),w=v[ix,2],soil_n=soil_n),
                fn(i,"geo"),compress=FALSE)
        show_progress(i)
      }
    }
    soil_pass()
    climate_pass <- function(s) {
      msg(s+1L,"/9  ",sc[s])
      r <- read_grid(cf[[s]])
      terra::readStart(r)
      on.exit(terra::readStop(r))
      for(i in chunks) {
        m <- readRDS(fn(i,"geo"))
        if(length(m$ix)){
          v <- read_block(r,i)[m$ix,,drop=FALSE]
          soil <- readRDS(fn(i,"soil"))
          stopifnot(length(soil)==length(v))
          saveRDS(counts(v,soil),fn(i,s),compress=FALSE)
        }
        show_progress(i)
      }
    }
    for(s in 1:7) climate_pass(s)
    msg("9/9  Pairing cells, auditing all 2,968 zone-period-gate records and drawing maps.")
    # Marginal controls, all five paired states, starting abundance bands,
    # and separate diagnostics for those already unmatched at baseline.
    controls <- array(0,c(K,8,7,4))
    totals <- array(0,c(K,5,2,7,6))
    initial <- array(0,c(4,5,2,6))
    diag <- array(0,c(K,5,2,6))
    diag_names <- c("zero_both_now_no_climate","zero_both_now_no_soil_only",
                    "zero_both_now_disjoint","new_mismatch_climate_count_stable_or_up",
                    "new_mismatch_climate_count_up")
    local_map <- file.path(cache,"novelty_2071_2100.tif")
    map_pass <- function() {
      dest <- terra::rast(ref,nlyrs=2)
      names(dest) <- c("SSP245","SSP585")
      terra::writeStart(dest,filename=local_map,overwrite=TRUE,datatype="INT1U",
                        NAflag=255,gdal=c("COMPRESS=LZW"))
      on.exit(terra::writeStop(dest))
      for(i in chunks) {
        a <- readRDS(fn(i,"geo"))
        map <- matrix(NA_integer_,rows[i]*nc,2L)
        if(length(a$ix)) {
          data <- lapply(1:7,function(s) matrix(as.integer(readRDS(fn(i,s))),ncol=8))
          # Exclude the union of incomplete cells across all dates from both
          # comparisons. Reconcile this intersection with EACH archived mask.
          ok <- Reduce("&",lapply(data,function(v) v[,1]!=255L))
          if(any(ok)) {
            z <- a$z[ok]; w <- a$w[ok]; st <- a$soil_n[ok]; loc <- a$ix[ok]
            data <- lapply(data,function(v) v[ok,,drop=FALSE])
            for(s in 1:7){
              x <- data[[s]]
              stopifnot(all(x[,2:8]<=x[,1:7]),all(x[,1]<=K),all(x[,main+1]<=st))
              q <- rowsum(cbind(1,w,x*w,(x==0)*w),z,reorder=FALSE)
              h <- as.integer(rownames(q))
              for(g in 1:8) controls[h,g,s,] <<- controls[h,g,s,]+q[,c(1,2,2+g,10+g),drop=FALSE]
            }
            r <- data[[1]]
            for(t in 1:6) {
              f <- data[[t+1L]]
              for(g in 1:7){
                type <- classify(r[,g+1],f[,g+1],f[,1])
                counts_by_zone <- grouped(z+K*(type-1L),w,K*5L)
                totals[,,,g,t] <<- totals[,,,g,t]+array(counts_by_zone,c(K,5,2))
                if(g!=main) next
                if((t+1L) %in% late) map[loc,match(t+1L,late)] <- type
                stopifnot(!any(type==3L & (f[,1]==0 | st==0)),!any(type==2L & st==0))
                group0 <- 1L+pmin(3L,r[,g+1])
                initial[,,,t] <<- initial[,,,t]+array(grouped(group0+4L*(type-1L),w,20),c(4,5,2))
                # Only primary threshold. These extra diagnostics are not five
                # mutually exclusive pathways. The last column is a subset of the fourth.
                flags <- list(type==4L & f[,1]==0, type==4L & f[,1]>0 & st==0,
                              type==4L & f[,1]>0 & st>0, type==3L & f[,1]>=r[,1],
                              type==3L & f[,1]>r[,1])
                for(j in 1:5) {
                  keep <- flags[[j]]
                  diag[,j,,t] <<- diag[,j,,t]+grouped(z[keep],w[keep],K)
                }
              }
            }
          }
        }
        terra::writeValues(dest,map,first[i],rows[i])
        show_progress(i)
      }
    }
    map_pass()
    check(controls[,,,1],V,0,"complete cells by zone")
    check(controls[,,,2],A,.002,"cell areas by zone")
    check(controls[,,,3]/A,M,1e-6,"mean qualifying ecotype counts by zone")
    check(controls[,,,4],U,.002,"unmatched areas by zone")
    # Tables use full-resolution cells. The five state areas add to the
    # grid area, and new + zero_both equals the previously published stock.
    summarize <- function(n,a) {
      n <- as.matrix(n); a <- as.matrix(a)
      colnames(n) <- paste0(classes,"_cells")
      colnames(a) <- paste0(classes,"_km2")
      d <- data.frame(n,a,check.names=FALSE)
      d$grid_km2 <- rowSums(a)
      d$reference_matched_km2 <- rowSums(a[,1:3,drop=FALSE])
      d$target_zero_km2 <- rowSums(a[,2:4,drop=FALSE])
      d$new_zero_km2 <- a[,2]+a[,3]
      d$new_mismatch_pct <- pct(a[,3],d$new_zero_km2)
      d$new_no_climate_pct <- pct(a[,2],d$new_zero_km2)
      d$new_loss_pct_of_reference_matched <- pct(d$new_zero_km2,d$reference_matched_km2)
      d$new_pct_of_target_zero <- pct(d$new_zero_km2,d$target_zero_km2)
      d
    }
    allrows <- function(x) rbind(colSums(x),x)
    report <- function(t,g) {
      n <- totals[,,1,g,t]; a <- totals[,,2,g,t]
      check(rowSums(n),V[,1,1],0,"partition by cell")
      check(rowSums(a),area,.002,"partition by area")
      check(a[,4]+a[,5],U[,g+1,1],.002,"reference zeros")
      check(rowSums(a[,2:4]),U[,g+1,t+1],.002,"target zeros")
      data.frame(scenario=sc[t+1],soil_gate=gates[g],reference_zone=c("All",paste0("Z",ids)),
                 summarize(allrows(n),allrows(a)),row.names=NULL)
    }
    by_gate <- do.call(rbind,lapply(1:6,function(t)
      do.call(rbind,lapply(1:7,function(g) report(t,g)))))
    stopifnot(identical(by_gate$scenario,bounds$scenario),
              identical(by_gate$reference_zone,bounds$reference_zone),
              identical(by_gate$soil_gate,bounds$soil_gate))
    in_range <- function(x,l,u,tol=.002) {
      i <- is.finite(x)
      if(!all(is.finite(l[i]) & is.finite(u[i]) & x[i]>=l[i]-tol & x[i]<=u[i]+tol))
        stop("Paired estimate outside the area bounds. Check the source rasters.")
    }
    in_range(by_gate$new_zero_km2,bounds$new_min_km2,bounds$new_max_km2)
    in_range(by_gate$new_mismatch_km2,bounds$new_mismatch_min_km2,bounds$new_mismatch_max_km2)
    in_range(by_gate$new_no_climate_km2,bounds$new_no_climate_min_km2,bounds$new_no_climate_max_km2)
    in_range(by_gate$new_mismatch_pct,bounds$new_mismatch_min_pct,bounds$new_mismatch_max_pct,.01)
    primary <- subset(by_gate,soil_gate==gates[main])
    extra <- do.call(rbind,lapply(1:6,function(t) {
      a <- allrows(diag[,,2,t]);colnames(a) <- paste0(diag_names,"_km2")
      check(rowSums(a[,1:3]),allrows(totals[,,2,main,t])[,4],.002,"zero at both endpoints")
      check(a[,1]+allrows(totals[,,2,main,t])[,2],c(sum(U[,1,t+1]),U[,1,t+1]),.002,"climate zeros")
      a
    }))
    primary <- cbind(primary,extra)
    primary$stable_or_up_pct_of_new_mismatch <- with(primary,
      pct(new_mismatch_climate_count_stable_or_up_km2,new_mismatch_km2))
    primary$up_pct_of_new_mismatch <- with(primary,
      pct(new_mismatch_climate_count_up_km2,new_mismatch_km2))
    zone <- subset(primary,reference_zone!="All")
    zone$zone <- as.integer(sub("^Z","",zone$reference_zone))
    nat <- subset(primary,reference_zone=="All")
    loss <- do.call(rbind,lapply(1:6,function(t) {
      a <- initial[,,2,t]
      check(colSums(a),colSums(totals[,,2,main,t]),.002,"initial match counts")
      d <- summarize(initial[,,1,t],a)
      d$share_of_all_new_losses_pct <- pct(d$new_zero_km2,rep(sum(d$new_zero_km2),nrow(d)))
      data.frame(scenario=sc[t+1],ref_joint_count=bands,d)
    }))
    # Fixed view for the two late periods. Same systematic sample in
    # both maps. No smoothing, interpolation, or area estimation from maps.
    raster_result <- terra::rast(local_map)
    sample_maps <- function() {
      stride <- max(1L,ceiling(max(nr,nc)/1550))
      rr <- seq.int(1+floor(stride/2),nr,by=stride)
      cc <- seq.int(1+floor(stride/2),nc,by=stride)
      m <- array(NA_integer_,c(length(rr),length(cc),2))
      terra::readStart(raster_result)
      on.exit(terra::readStop(raster_result))
      for(i in chunks) {
        sel <- which(rr>=first[i] & rr<first[i]+rows[i])
        if(!length(sel)) next
        val <- read_block(raster_result,i)
        for(j in 1:2) m[sel,,j] <- matrix(val[,j],ncol=nc,byrow=TRUE)[rr[sel]-first[i]+1,cc,drop=FALSE]
      }
      take <- !is.na(m[,,1])
      stopifnot(any(take),identical(take,!is.na(m[,,2])))
      r <- range(which(rowSums(take)>0)); c <- range(which(colSums(take)>0))
      lapply(1:2,function(j) m[r[1]:r[2],c[1]:c[2],j])
    }
    maps <- sample_maps()
    # Full-resolution classes stay local in a Git-ignored directory.
    local_dir <- path("tmp_niche_novelty")
    dir.create(local_dir,recursive=TRUE,showWarnings=FALSE)
    if(!file.copy(local_map,local_dir,overwrite=TRUE)) stop("Cannot save the local map. Close other map viewers and retry.")
    save_table(nat,"national")
    save_table(zone,"by_zone")
    save_table(loss,"by_reference_match_count")
    save_table(by_gate,"paired_by_threshold")
    save_table(data.frame(code=1:5,state=classes),"map_key")
    draw_novelty(nat,zone,maps,out)
    msg("Paired results at soil > 0.20. Percentages use newly unmatched area.")
    print(nat[,c("scenario","new_zero_km2","new_no_climate_km2","new_mismatch_km2",
                 "new_mismatch_pct","stable_or_up_pct_of_new_mismatch")],row.names=FALSE,digits=6)
    files <- c("novelty_bounds.csv","national.csv","by_zone.csv","by_reference_match_count.csv",
               "paired_by_threshold.csv","map_key.csv","Niche_novelty.pdf","Niche_novelty.png")
    stopifnot(all(file.info(file.path(out,files))$size>0))
    writeLines(c("PASS: paired climate and soil checks",
                 paste("Cells:",expected_n),sprintf("Area_km2: %.2f",sum(area)),
                 "Reference: 1961-1990. Climate >= 0.40. Soil > 0.20 (main).",
                 "All 53 ecotypes. 2968 marginal records checked. 42 paired comparisons.",
                 "The two-band local GeoTIFF uses SSP245 then SSP585 for 2071-2100.",
                 "Missing cells are NA. Gray combines classes 1, 4 and 5.",
                 "Percentages of pathways use only the newly unmatched area. Blank = undefined.",
                 "Bounds are logical bounds from zone areas, not confidence intervals.",
                 "One soil threshold is used at both endpoints of each sensitivity comparison.",
                 paste("R",getRversion(),"terra",as.character(utils::packageVersion("terra")))),
               done)
    msg("PASS. Results: ",out,". Elapsed minutes: ",round(as.numeric(difftime(Sys.time(),start,units="mins")),1))
    invisible(nat)
  }
  run()
})
