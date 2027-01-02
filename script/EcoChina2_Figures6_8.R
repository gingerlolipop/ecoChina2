# EcoChina2 | Figures 6 and 8 and Tables 6-7, working paper
# From the project root in RStudio, source("script/EcoChina2_Figures6_8.R").
# Reads the user's R outputs on clean. Creates new files, preserving the originals.
# Map cells are for display only. Every statistic comes from the original CSV files.
local({
  root <- normalizePath(Sys.getenv("ECOCHINA2_DIR", getwd()), "/", mustWork=TRUE)
  if (basename(root) == "script") root <- dirname(root)
  prev <- file.path(root, "figures", "niche_novelty")
  out <- file.path(root, "figures", "soil_ecotypes")
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  done <- file.path(out,"FIGURES_6_8_OK.txt")
  if (file.exists(done) && !file.remove(done)) stop("Close FIGURES_6_8_OK.txt first.")
  readprev <- function(n) read.csv(file.path(prev,paste0(n,".csv")),stringsAsFactors=FALSE)
  nat <- readprev("national")
  zone <- readprev("by_zone")
  key <- readprev("map_key")
  stopifnot(identical(key$code,1:5), identical(key$state,c("matched_both","new_no_climate",
    "new_mismatch","zero_both","gained")),any(grepl("^PASS",readLines(file.path(prev,"SUCCESS.txt")))))
  periods <- c("2011-2040","2041-2070","2071-2100")
  ssp <- c("SSP245","SSP585")
  scenarios <- paste0(periods,rep(ssp,each=3))
  zz <- c(1:7,9:50,52:55)
  stopifnot(nrow(nat)==6,nrow(zone)==318,all(nat$soil_gate==.2),all(zone$soil_gate==.2),
            setequal(nat$scenario,scenarios),setequal(zone$zone,zz),all(table(zone$zone,zone$scenario)==1))
  nat <- nat[match(scenarios,nat$scenario),]
  for(n in c("grid_km2","new_no_climate_km2","new_mismatch_km2","new_zero_km2")) {
    check <- tapply(zone[[n]],zone$scenario,sum)[scenarios]
    stopifnot(max(abs(nat[[n]]-check))<.002)
  }
  stopifnot(all(abs(nat$grid_km2-8487854.50016239)<.01),
            all(abs(nat$new_zero_km2-nat$new_no_climate_km2-nat$new_mismatch_km2)<.001),
            all(round(nat$new_zero_km2[c(3,6)])==c(428702,918176)),
            all(round(nat$new_mismatch_pct[c(3,6)],1)==c(77.1,81.6)))

  # The previous R run saved a local two-band raster. Use the very same
  # systematic sample as EcoChina2_niche_novelty.R when that file is available.
  local_map <- file.path(root,"tmp_niche_novelty","novelty_2071_2100.tif")
  tif_maps <- function(f) {
    r <- terra::rast(f)
    stopifnot(terra::nlyr(r)==2L,identical(names(r),ssp))
    nr <- nrow(r); nc <- ncol(r)
    step <- max(1L,ceiling(max(nr,nc)/1550))
    rr <- seq.int(1+floor(step/2),nr,by=step)
    cc <- seq.int(1+floor(step/2),nc,by=step)
    a <- array(NA_integer_,c(length(rr),length(cc),2))
    terra::readStart(r); on.exit(terra::readStop(r))
    for(i in seq.int(1,nr,by=96L)){
      m <- min(96L,nr-i+1L)
      k <- which(rr>=i & rr<i+m)
      if (!length(k)) next
      v <- terra::readValues(r,row=i,nrows=m,mat=TRUE)
      for(j in 1:2) a[k,,j] <- matrix(v[,j],ncol=nc,byrow=TRUE)[rr[k]-i+1L,cc,drop=FALSE]
    }
    ok <- !is.na(a[,,1])
    stopifnot(any(ok),identical(ok,!is.na(a[,,2])),all(is.na(a)|a %in% 1:5))
    y <- range(which(rowSums(ok)>0)); x <- range(which(colSums(ok)>0))
    lapply(1:2,function(j) {
      z <- a[y[1]:y[2],x[1]:x[2],j]
      z[z %in% c(4,5)] <- 1L
      z
    })
  }
  # Portable fallback for a clean checkout. Recover only the two original,
  # losslessly embedded R display matrices (no digitizing or resampling).
  # This reader is deliberately restricted to the verified source PDF.
  pdf_maps <- function(f) {
    if (!file.exists(f) || unname(tools::md5sum(f))!="0eb8e539c8c46cd7122c6b9a64baf2b6")
      stop("Need the archived Niche_novelty.pdf from clean or the local paired GeoTIFF.")
    bytes <- readBin(f,"raw",n=file.size(f))
    pos <- function(what) { i <- grepRaw(what,bytes,fixed=TRUE,all=TRUE);stopifnot(length(i)==1L);i }
    getmap <- function(obj,n) {
      i <- pos(paste0("\n",obj," 0 obj\n"))
      marker <- charToRaw("stream\n")
      start <- grepRaw(marker,bytes,offset=i,fixed=TRUE) + length(marker)
      rgb <- as.integer(memDecompress(bytes[start:(start+n-1L)],"gzip"))
      stopifnot(length(rgb)==1478L*849L*3L)
      k <- seq.int(1L,length(rgb),by=3L)
      code <- rgb[k]*65536L + rgb[k+1L]*256L + rgb[k+2L]
      classes <- match(code,c(0xD9DFE2,0x344E6B,0xC34817,0xFFFFFF))
      stopifnot(!anyNA(classes),length(unique(classes))==4L)
      classes[classes==4L] <- NA_integer_
      matrix(classes,ncol=1478L,byrow=TRUE)
    }
    list(getmap(9,75064L),getmap(10,89744L))
  }
  archive <- file.path(prev,"Niche_novelty.pdf")
  original <- if(file.exists(archive) && unname(tools::md5sum(archive))=="0eb8e539c8c46cd7122c6b9a64baf2b6") pdf_maps(archive)
  if (file.exists(local_map) && requireNamespace("terra",quietly=TRUE)) {
    maps <- tif_maps(local_map)
    if (!is.null(original)) for(j in 1:2) stopifnot(identical(dim(maps[[j]]),dim(original[[j]])),
      identical(is.na(maps[[j]]),is.na(original[[j]])),all(maps[[j]]==original[[j]],na.rm=TRUE))
    map_source <- "Original R paired GeoTIFF"
  } else {
    if (is.null(original)) stop("Missing original R maps. Restore the unmodified Niche_novelty.pdf on clean.")
    maps <- original
    map_source <- "Original R display matrices in Niche_novelty.pdf"
  }
  stopifnot(identical(is.na(maps[[1]]),is.na(maps[[2]])),
            sum(maps[[1]]==3,na.rm=TRUE)<sum(maps[[2]]==3,na.rm=TRUE))
  message(map_source)

  # Recreate the seven mutually exclusive area shares in Table 6.
  # Calculate from the unrounded R areas (not the percentages printed in Table S7).
  source_tbl <- file.path(root,"assessment","topk","tables","analogue_availability.csv")
  a <- read.csv(source_tbl,stringsAsFactors=FALSE)
  ids <- c("normal",scenarios)
  stopifnot(nrow(a)==35L, setequal(a$scenario,ids),all(table(a$scenario,a$minimum_analogues)==1),
            all(a$total_pixels==12374320),all(abs(a$total_area_km2-8487854.50016239)<.001),
            all(a$dual_threshold==.4),all(a$domain_version=="observed_modeled_common_v1"))
  aa <- a[a$minimum_analogues==1,]
  aa <- aa[match(ids,aa$scenario),]
  val <- function(k) {
    az <- a[a$minimum_analogues==k,]
    az$area_below_km2[match(ids,az$scenario)]
  }
  zero <- val(1); below3 <- val(3)
  stopifnot(max(abs(zero[-1]-nat$target_zero_km2))<.001)
  areas <- cbind(zero,below3-zero,aa$total_area_km2-below3)
  percentages <- 100*areas/aa$total_area_km2
  stopifnot(all(is.finite(percentages)),all(percentages>=0),
            max(abs(rowSums(percentages)-100))<1e-9)
  table6 <- data.frame(period=aa$period,scenario=aa$ssp,none_pct=percentages[,1],
       one_or_two_pct=percentages[,2],at_least_three_pct=percentages[,3])
  write.csv(table6,file.path(out,"Table6_area_pct.csv"),row.names=FALSE)
  writeLines(vapply(seq_along(ids),function(i)
    paste0(sub("-","--",aa$period[i],fixed=TRUE)," & ",aa$ssp[i]," & ",
      paste(sprintf("%.2f", percentages[i,]),collapse=" & ")," ",intToUtf8(c(92,92))),
    character(1)),file.path(out,"Table6_rows.tex"))

  # Table 7. The unit of comparison is a reference zone. All 53 fitted
  # ecotypes contribute to the count at a cell. Only the summary of changes
  # across vegetated reference zones excludes the non-vegetated zone Z19.
  pal <- read.csv(file.path(root,"color_palette_China.csv"),stringsAsFactors=FALSE)
  stopifnot(!anyDuplicated(pal$zoneID),all(c(zz,99L) %in% pal$zoneID))
  key7 <- pal[match(zz,pal$zoneID),]
  suitable_zone <- key7$category2!="no_vegetation"
  stopifnot(identical(as.integer(zz[!suitable_zone]),19L),sum(suitable_zone)==52)
  zone_id <- paste0("Z",zz)
  late <- scenarios[c(3,6)]
  gates <- c(.1,.15,.2,.25,.3,.4,.5)
  z <- read.csv(file.path(root,"figures","soil_overlay_checked","zone_contrasts.csv"),
                stringsAsFactors=FALSE)
  z <- z[z$contrast=="future_minus_reference" & z$from=="normal" &
         z$to %in% late & z$soil_gate %in% gates,]
  stopifnot(nrow(z)==2*length(gates)*length(zz),all(table(z$reference_zone,z$to,z$soil_gate)==1),
            setequal(z$reference_zone,zone_id),all(z$area_km2>0),
            max(abs(z$climate_delta-z$climate_to+z$climate_from))<1e-8,
            max(abs(z$screened_delta-z$screened_to+z$screened_from))<1e-8)
  pair <- function(s,g=.20) {
    a <- z[z$to==s & z$soil_gate==g,]
    a <- a[match(zone_id,a$reference_zone),]
    stopifnot(all(a$reference_zone==zone_id),
              abs(sum(a$area_km2)-8487854.50016239)<.01,
              all(is.finite(a$climate_delta)),all(is.finite(a$screened_delta)))
    a
  }
  x <- pair(late[1]); y <- pair(late[2])
  stopifnot(max(abs(x$area_km2-y$area_km2))<.001)
  index <- suitable_zone & (x$climate_delta>0 | y$climate_delta>0)
  forests <- which(key7$category2=="forest")
  benchmark <- forests[which.max(x$area_km2[forests])]
  stopifnot(sum(index)==9L,identical(zz[forests[index[forests]]],c(10L,39L)),
            zz[benchmark]==30, !index[benchmark],
            all(c(x$climate_delta[benchmark],x$screened_delta[benchmark],
                  y$climate_delta[benchmark],y$screened_delta[benchmark])<0))
  # Check unrounded changes at all seven positive thresholds.
  checks <- do.call(rbind,lapply(seq_along(late),function(j){
    rows <- lapply(gates,function(g) pair(late[j],g))
    a <- rows[[3]]
    increase <- suitable_zone & a$climate_delta>0
    revs <- vapply(rows,function(b) {
      stopifnot(max(abs(b$climate_delta-a$climate_delta))<1e-8)
      increase & b$screened_delta<0
    },logical(nrow(a)))
    main <- revs[,3]
    always <- rowSums(revs)==length(gates)
    stopifnot(sum(increase)==c(9,8)[j],sum(main)==c(4,7)[j],
              sum(always)==c(4,6)[j],
              !any(suitable_zone & a$climate_delta<0 & a$screened_delta>=0),
              setequal(zz[main & !always],if(j==2) 31L else integer(0)))
    data.frame(scenario=ssp[j],vegetated_zones=sum(suitable_zone),
      climate_increase=sum(increase),reversals_at_020=sum(main),
      reversals_at_all_positive_thresholds=sum(always))
  }))
  print(checks,row.names=FALSE)
  use <- c(which(index),benchmark)
  short <- c(Z10="Montane needleleaf forests", Z16="High-cold meadows",
    Z18="Subalpine deciduous scrubs", Z20="Alpine sparse vegetation",
    Z31="High-cold steppes", Z39="Sclerophyllous evergreen broadleaf forests",
    Z43="High-cold marshes", Z45="Subalpine needleleaf evergreen scrubs",
    Z46="Subalpine sclerophyllous scrubs", Z30="Subtropical needleleaf forests")
  m <- cbind(x$climate_delta,x$screened_delta,y$climate_delta,y$screened_delta)[use,,drop=FALSE]
  stopifnot(identical(zone_id[use],names(short)))
  table7 <- data.frame(zone=zone_id[use],vegetation=key7$zone[use],
    category=key7$category2[use],area_km2=x$area_km2[use],
    SSP245_climate=m[,1],SSP245_dual=m[,2],SSP585_climate=m[,3],SSP585_dual=m[,4],
    selection=ifelse(index[use],"climate_increase","largest_forest_comparison"))
  write.csv(table7,file.path(out,"Table7_vegetation.csv"),row.names=FALSE)
  slash <- intToUtf8(92)
  lines7 <- vapply(seq_along(use),function(i)
    paste0(names(short)[i]," & ",short[i]," & ",paste(sprintf("$%+.2f$",m[i,]),collapse=" & "),
           " ",slash,slash),character(1))
  writeLines(append(lines7,paste0(slash,"midrule"),after=sum(index)),
             file.path(out,"Table7_rows.tex"))
  # A, B and D share the same colour key.
  # Use the original Zone 99 colour for the climate-limited subset. Panel C is a total.
  soil_col <- "#A36B31"; dark <- toupper(pal$COLOR[pal$zoneID==99]); total <- "#7E7E7E"; other <- "#EBEBE9"
  stopifnot(identical(dark,"#1A1A1A"))
  ink <- "#191F23"; muted <- "#354048"
  nd <- "\u2013"; yr <- sub("-",nd,periods,fixed=TRUE)
  area <- nat$new_zero_km2
  # Panel D: the two zones are masks from the reference vegetation map.
  # Entries partition sites changing from >=1 to zero suitable ecotypes.
  # The baseline is the reference period, not the previous projection period.
  scope <- do.call(rbind,lapply(c(2,29),function(id) {
    d <- zone[zone$zone==id,]
    d[match(late,d$scenario),]
  }))
  stopifnot(all(scope$reference_zone==rep(c("Z2","Z29"),each=2)),
            identical(scope$scenario,rep(late,2)),
            all(abs(scope$grid_km2-rep(scope$grid_km2[c(1,3)],each=2))<.001),
            all(abs(scope$grid_km2-rep(x$area_km2[match(c("Z2","Z29"),x$reference_zone)],each=2))<.001),
            all(abs(scope$new_zero_km2+scope$zero_both_km2-scope$target_zero_km2)<.001),
            all(abs(scope$new_zero_km2-scope$new_no_climate_km2-scope$new_mismatch_km2)<.001),
            all(scope$new_zero_km2<scope$reference_matched_km2),
            all(scope$reference_matched_km2<=scope$grid_km2))
  panel <- data.frame(reference_map_zone=scope$reference_zone,
    period=periods[3],scenario=rep(ssp,2),evaluated_km2=scope$grid_km2,
    newly_zero_km2=scope$new_zero_km2,
    none_climatically_suitable_km2=scope$new_no_climate_km2,
    all_climatic_candidates_fail_soil_km2=scope$new_mismatch_km2)
  write.csv(panel,file.path(out,"Figure6D_areas.csv"),row.names=FALSE)
  vals <- as.matrix(panel[,5:7])
  shown <- round(10*vals)
  stopifnot(all(shown[,1]==shown[,2]+shown[,3]))
  afmt <- function(x,dp=1L) formatC(x,format="f",digits=dp,big.mark=",",decimal.mark=".")
  tab <- matrix(afmt(as.vector(vals)),nrow=nrow(panel))
  rowtext <- vapply(seq_len(nrow(tab)),function(i)
    paste0(panel$scenario[i]," & ",paste(tab[i,],collapse=" & ")," ",slash,slash),character(1))
  writeLines(rowtext,file.path(out,"Figure6D_rows.tex"))
  ztitle <- c("Needleleaf forests (Z2)","Dwarf semi-arboreous deserts (Z29)")
  domain <- paste0(afmt(panel$evaluated_km2[c(1,3)],0)," km\u00b2 evaluated")
  W <- 544; H <- 427
  render <- function() {
    par(mar=rep(0,4),family="sans",xaxs="i",yaxs="i",xpd=NA)
    plot.new();plot.window(xlim=c(0,W),ylim=c(0,H))
    tx <- function(x,y,s,size=9,col=ink,bold=FALSE,adj=0)
      text(x,H-y,s,cex=size/10,col=col,font=if(bold)2 else 1,adj=c(adj,.5))
    block <- function(x,y,u,v,col) rect(x,H-y,u,H-v,col=col,border=NA)
    headp <- function(x,y,letter,title){
      tx(x,y,letter,12,ink,TRUE)
      tx(x+17,y,title,10.1,ink,TRUE)
    }
    for(j in 1:2) {
      x <- c(4,281)[j]
      headp(x,10,LETTERS[j],paste0(ssp[j],", ",yr[3]))
      tx(x+257,10,paste0(format(round(area[j*3]),big.mark=",",trim=TRUE)," km\u00b2"),9.6,ink,FALSE,1)
      m <- maps[[j]]
      cols <- c(other,dark,soil_col)[as.integer(m)]
      cols[is.na(cols)] <- "white"
      img <- as.raster(matrix(cols,nrow=nrow(m)))
      w <- 257; h <- nrow(m)*w/ncol(m)
      rasterImage(img,x,H-22-h,x+w,H-22,interpolate=FALSE)
    }
    lab <- c("No climatically suitable ecotype","Soil unsuitable for all climatically suitable ecotypes","Other evaluated cells")
    widths <- strwidth(lab,cex=.875)+13
    gap <- (W-sum(widths))/4
    stopifnot(gap>0)
    lx <- gap+c(0,cumsum(widths[1:2]+gap))
    block(lx,182,lx+9,191,c(dark,soil_col,other))
    tx(lx+13,186.5,lab,8.75)
    headp(4,214,"C","Potential niches for novel ecosystems")
    headp(281,214,"D","Within reference vegetation zones")
    tx(21,229,"New area across China (thousand km\u00b2)",9,muted)
    tx(298,229,paste0("New area with no suitable ecotype, ",yr[3]," (km\u00b2)"),8.7,muted)
    xl <- function(a) 66+.154*a
    ticks <- seq(0,1000,250)
    tx(xl(ticks),247,ticks,8.2,muted,adj=.5)
    tx(5,c(263,347),ssp,9.2,ink,TRUE)
    yy <- c(284,305,326,368,389,410)
    segments(xl(0),H-256,xl(1000),H-256,col=ink,lwd=.8,lend=1)
    segments(xl(ticks),H-256,xl(ticks),H-252.5,col=ink,lwd=.8,lend=1)
    tx(59,yy,rep(yr,2),8.7,muted,adj=1)
    block(xl(0),yy-6.5,xl(area/1000),yy+6.5,total)
    tx(xl(area/1000)+5,yy,sprintf("%.1f",area/1000),8.8)
    # All data columns are areas, in km2. The map keys identify the two components.
    hline <- function(v,colour="#BEBEBE",weight=.75)
      segments(281,H-v,540,H-v,col=colour,lwd=weight,lend=1)
    xval <- c(372,449,532)
    hline(241,ink,1)
    tx(285,257,"Scenario",8.6,ink)
    tx(xval[1],257,"Total",8.6,ink,adj=1)
    block(c(386,461),248,c(393,468),255,c(dark,soil_col))
    tx(c(396,472),252,c("All 53 below","Soil excludes"),8.35)
    tx(c(396,472),263,c("climate cutoff","all candidates"),8.35)
    hline(273)
    for (j in 1:2){
      y0 <- c(286,356)[j]
      fsize <- min(1,241/(strwidth(ztitle[j],cex=.86,font=2)+strwidth(domain[j],cex=.81)))
      tx(284,y0,ztitle[j],8.6*fsize,ink,TRUE)
      tx(537,y0,domain[j],8.1*fsize,muted,adj=1)
      for(k in 1:2){
        i <- (j-1)*2+k
        y1 <- y0+21*k
        tx(285,y1,ssp[k],8.75,muted)
        tx(xval,y1,tab[i,],9,ink,adj=1)
      }
      hline(y0+56,if(j==2)ink else "#BEBEBE",if(j==2)1 else .75)
    }
  }
  for (ext in c("pdf","png")) {
    path <- file.path(out,paste0("Novel_ecosystem_niches_soil.",ext))
    if(ext=="pdf"){
      if(capabilities("cairo")) cairo_pdf(path,width=W/72,height=H/72,pointsize=10,family="sans")
      else pdf(path,width=W/72,height=H/72,pointsize=10,family="Helvetica",encoding="WinAnsi.enc",useDingbats=FALSE)
    }else png(path,width=W/72,height=H/72,units="in",res=450,bg="white",pointsize=10,
              type=if(capabilities("cairo"))"cairo" else getOption("bitmapType"))
    tryCatch(render(),finally=dev.off())
  }
  # Figure 8a. Use the unrounded area differences, keeping empty
  # species-source combinations separate from small or zero changes.
  ids8 <- c("lariGme","robiPse","querVar","pinuYun","phylPub","chamFor")
  sp8 <- c("Larix gmelinii","Robinia pseudoacacia","Quercus variabilis",
           "Pinus yunnanensis","Phyllostachys edulis","Chamaecyparis formosensis")
  out8 <- file.path(root,"figures","six_species")
  datasets <- function(name) do.call(rbind,lapply(ids8,function(id){
    f <- file.path(out8,"population_dynamics",id,paste0(name,".csv"))
    if(!file.exists(f)) stop("Missing R output: ",f)
    z <- read.csv(f, stringsAsFactors=FALSE)
    stopifnot(nrow(z)>0,all(z$Species==id))
    z
  }))
  d8 <- datasets("population_change")
  s8 <- "2071-2100SSP585"
  ch <- d8[d8$scenario==s8,]
  zids <- sort(unique(ch$source_zone))
  iy <- match(ch$Species,ids8); ix <- match(ch$source_zone,zids)
  stopifnot(length(zids)==29L, nrow(ch)==62L,!anyNA(iy),!anyNA(ix),
            !anyDuplicated(ch[c("Species","source_zone")]),
            all(tabulate(iy)==c(8,7,17,15,8,7)),
            all(abs(ch$paired_area_km2-9235275.8227)<.01),
            max(abs(ch$net_km2-(ch$future_suitable_km2-ch$normal_suitable_km2)))<1e-5,
            max(abs(ch$net_km2-(ch$gain_km2-ch$loss_km2)))<1e-5,
            sum(ch$net_km2<0)==47L,sum(ch$net_km2>0)==15L,
            all(tabulate(iy[ch$net_km2<0],6)==c(8,6,14,8,6,5)))
  # Figure 8b. Means use only the area with at least one suitable source
  # for the species in the period in question.
  ov <- datasets("suitability_overlap")
  by_period <- function(period) vapply(seq_along(ids8),function(i){
    rows <- ov[ov$Species==ids8[i] & ov$scenario==period,]
    stopifnot(abs(sum(rows$area_km2)-9235275.8227)<.01,all(rows$area_km2>=0),
              !anyDuplicated(rows$n_suitable))
    take <- rows$n_suitable>0
    numerator <- sum(rows$n_suitable*rows$area_km2)
    area_field <- if(period=="normal") ch$normal_suitable_km2 else ch$future_suitable_km2
    stopifnot(abs(numerator-sum(area_field[iy==i]))<.001)
    numerator/sum(rows$area_km2[take])
  },numeric(1))
  before <- by_period("normal"); after <- by_period(s8)
  stopifnot(all(before>after),all(after>=1),all(before<3.8))
  export8 <- data.frame(species=sp8[iy],source=paste0("Z",ch$source_zone),
                         net_change_km2=ch$net_km2)
  write.csv(export8[order(iy,ix),],file.path(out8,"Figure8a_net_change.csv"),row.names=FALSE)
  write.csv(data.frame(species=sp8,mean_reference=before,mean_SSP585_2071_2100=after),
            file.path(out8,"Figure8b_mean_sources.csv"),row.names=FALSE)

  # Use the same linear magnitude scale on the two sides of zero.
  # The lightest tones distinguish small losses and gains from empty cells.
  delta <- ch$net_km2/1e6
  limit <- .90
  stopifnot(all(abs(delta)<limit),all(delta!=0))
  loss <- grDevices::colorRamp(c("#F4D8B6","#D6935C","#A04B20"),space="Lab")
  gain <- grDevices::colorRamp(c("#B9DEDA","#509F99","#005D60"),space="Lab")
  shade <- function(v) {
    stopifnot(all(is.finite(v)),all(abs(v)<=limit))
    a <- abs(v)/limit
    mat <- loss(a)
    if(any(v>0)) mat[v>0,] <- gain(a[v>0])
    if(any(v==0)) mat[v==0,] <- 238
    rgb(mat[,1],mat[,2],mat[,3],maxColorValue=255)
  }
  cells8 <- shade(delta)
  stopifnot(!any(cells8=="#FFFFFF"),all(cells8[delta<0] %in% shade(delta[delta<0])),
            !any(cells8[delta<0] %in% cells8[delta>0]))
  height8 <- 479
  width8 <- 544
  render8 <- function(){
    H <- height8
    par(mar=rep(0,4),family="sans",xaxs="i",yaxs="i",xpd=NA)
    plot.new();plot.window(xlim=c(0,width8),ylim=c(0,H))
    tx <- function(x,y,t,size=9,col=ink,face=1,adj=0,rot=0)
      text(x,H-y,t,cex=size/10,col=col,font=face,adj=c(adj,.5),srt=rot)
    line <- function(x,y,u,v,col=ink,w=.9)
      segments(x,H-y,u,H-v,col=col,lwd=w,lend=1)
    header <- function(y,l,t){
      tx(4,y,l,12,ink,2);tx(21,y,t,10.5,ink,2)
    }
    header(11,"a","Net change in suitable area by source ecotype")
    labels <- min(9.3,119/strwidth(sp8[6],font=3,cex=1)*10)
    left <- 130; right <- 539
    unit <- (right-left)/length(zids)
    cx <- function(i) left+(i-.5)*unit
    cy <- function(i) 35+(i-1)*24
    tx(124,cy(1:6),sp8,labels,ink,3,1)
    x <- cx(ix); y <- cy(iy); half <- unit*.46
    rect(x-half,H-y-10.6,x+half,H-y+10.6,col=cells8,border=NA)

    tx(cx(seq_along(zids)),170,paste0("Z",zids),8.15,ink,1,1,90)
    # A single, centred scale. The join between ramps is at zero.
    tx(124,207,"Net change (million km\u00b2)",9,ink,1,1)
    gx <- function(v) left+4+(v+limit)*(right-left-8)/(2*limit)
    edges <- seq(-limit,limit,length.out=1441)
    grad <- shade((edges[-1]+edges[-length(edges)])/2)
    rasterImage(as.raster(matrix(grad,nrow=1)),gx(-limit),H-211,gx(limit),H-202,
                interpolate=TRUE)
    ticks <- (-3:3)*.3
    line(gx(ticks),212,gx(ticks),215,ink,.65)
    tx(gx(ticks),222,c("\u22120.9","\u22120.6","\u22120.3","0","0.3","0.6","0.9"),8.1,ink,1,.5)
    header(250,"b","Simultaneously suitable sources within the species niche")
    yi <- 277+(0:5)*28
    xpos <- function(v) 134+(v-1)*142
    edge <- "#24465A"
    tx(124,yi,sp8,labels,ink,3,1)
    line(xpos(after),yi,xpos(before),yi,"#748A95",1.35)
    marker <- function(x,y,bg) symbols(x,H-y,circles=rep(3.55,length(x)),inches=FALSE,
        add=TRUE,fg=edge,bg=bg,lwd=1.19)
    marker(xpos(before),yi,"white");marker(xpos(after),yi,edge)
    ticks <- seq(1,3.5,.5)
    line(xpos(1),432,xpos(3.8),432,ink,.82)
    line(xpos(ticks),432,xpos(ticks),435,ink,.82)
    tx(xpos(ticks),442,sprintf("%.1f",ticks),8.2,ink,1,.5)
    tx(333,455,"Mean number of suitable source populations",9.2,ink,1,.5)
    marker(242,470,"white");tx(251,470,"1961\u20131990",8.7,ink)
    marker(322,470,edge);tx(331,470,"2071\u20132100, SSP585",8.7,ink)
  }
  for(ext in c("pdf","png")){
    path <- file.path(out8,paste0("Source_niche_change.",ext))
    if(ext=="pdf"){
      if(capabilities("cairo")) cairo_pdf(path,width=width8/72,height=height8/72,
                                          pointsize=10,family="sans")
      else pdf(path,width=width8/72,height=height8/72,pointsize=10,family="Helvetica",
               encoding="WinAnsi.enc",useDingbats=FALSE)
    }else png(path,width=width8/72,height=height8/72,units="in",res=450,
              bg="white",pointsize=10,type=if(capabilities("cairo"))"cairo" else getOption("bitmapType"))
    tryCatch(render8(),finally=dev.off())
  }

  writeLines(c("PASS: Figures 6 and 8 and Tables 6-7",map_source,
    "Panel D shows areas by reference map zone in km2. No percentages.",
    "Both maps use the same display cells. Areas are from full-resolution R summaries.",
    paste("Colours (climate below threshold / failed soil threshold / total / other):",
      paste(c(dark,soil_col,total,other),collapse=" ")),
    "Table 6 contains the reference period and all six future projections. Percentages use unrounded areas.",
    "Table 7 excludes Z19. The final row (Z30) is a forest comparison only.",
    "Figure 8 palette: apricot to ochre for loss, teal for gain, empty cells white.",
    "Figure 8: 62 area changes, 47 losses, 15 gains, six pairs of area-weighted means.",
    paste("R",getRversion())),done)
  message("PASS: Figures 6 and 8 and Tables 6-7. Files in ",out," and ",out8)
})
