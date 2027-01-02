# EcoChina2 | How soil constraints affect the number of suitable ecotypes
# RStudio Console: setwd("H:/Jing/ecoChina2")
# source("script/EcoChina2_soil_coverage.R", encoding="UTF-8")
# No raw rasters, refitting, Top-k assignment or additional R packages.
# Use in the clean project. Checks the archived coverage by zone before plotting.
local({
  root <- normalizePath(getwd(), winslash="/", mustWork=TRUE)
  if(basename(root)=="script") root <- dirname(root)
  fn <- function(...) file.path(root,...)
  aud <- fn("assessment","soil_domain_audit_20261101_135508")
  zfile <- file.path(aud,"soil_gate_metrics_by_reference_zone.csv")
  gfile <- fn("assessment","soil_gate_sensitivity_common_domain.csv")
  mfile <- file.path(aud,"domain_pattern_change_from_normal.csv")
  out <- fn("figures","soil_overlay_checked")
  dir.create(out,showWarnings=FALSE,recursive=TRUE)
  save_csv <- function(dat,nm) write.csv(dat,file.path(out,nm),row.names=FALSE,na="")
  datfile <- file.path(out,"common_grid_counts.csv")
  gates <- c(0,.1,.15,.2,.25,.3,.4,.5)
  ids <- c(1:7,9:50,52:55)
  periods <- c("2011-2040","2041-2070","2071-2100")
  steps <- c("normal",paste0(periods,"SSP245"),paste0(periods,"SSP585"))
  checked <- function(u,v,tol=.0001) {
    if(length(u)!=length(v) || any(!is.finite(u)) || any(!is.finite(v)) ||
       any(abs(as.vector(u)-as.vector(v))>tol))
      stop("Archive consistency check failed. Check the mask, threshold and input versions.")
  }
  key <- c("scenario","soil_gate")
  # Check the repository's scoring function on explicit missing inputs.
  # At gate zero a climate score can be finite even if soil is missing.
  # That row must still be excluded from BOTH curves on the common grid.
  repair <- fn("assessment","missing_climate_repair_v1")
  input <- c(zfile,gfile,mfile,fn("assessment","soil_gate_sensitivity.csv"),
             file.path(repair,c("analysis_domains.csv","availability_by_reference_zone.csv",
                                "availability_codes.csv")),fn("functions","dual_missing_policy.R"))
  if(!all(file.exists(input))) stop("Required files missing. Check the clean checkout:\n",
                             paste(input[!file.exists(input)],collapse="\n"))
  rules <- new.env(parent=baseenv())
  sys.source(input[8],envir=rules)
  cv <- c(.9,.9,.9,.9,NA_real_,.39)
  sv <- c(NA_real_,.2,.201,0,.65,.35)
  stopifnot(identical(rules$eco_strict_dual(cv,sv,.2),c(NA_real_,0,.9,0,NA_real_,.39)),
            identical(rules$eco_strict_dual(cv,sv,0),cv))
  read <- function(p) read.csv(p,stringsAsFactors=FALSE)
  native <- read(input[4])
  domains <- subset(read(input[5]),method=="mf_var")
  avail <- subset(read(input[6]),method=="mf_var")
  codes <- read(input[7])
  stopifnot(codes$meaning[codes$code==1]=="all_required_climate_and_soil_candidates_available",
            codes$meaning[codes$code==4]=="climate_complete_but_soil_candidates_missing",
            setequal(domains$scenario,steps),nrow(domains)==7L,
            setequal(avail$reference_zone,ids),setequal(avail$scenario,steps),
            all(avail$availability_status %in% 1:4),
            all(native$missing_policy=="complete_climate_soil_candidates_v1"),
            nrow(native)==56L,all(table(native$scenario,native$soil_gate)==1),
            all(domains$complete_cells==domains$new_assigned_cells),
            all(domains$complete_but_missing_old_assignment==0))
  z <- read.csv(zfile,stringsAsFactors=FALSE)
  z <- z[z$domain=="common_all_gates",]
  g <- read.csv(gfile,stringsAsFactors=FALSE)
  d <- read.csv(mfile,stringsAsFactors=FALSE)
  stopifnot(nrow(d)==6L,setequal(d$scenario,steps[-1]),
            all(d$different_from_normal_pixels==0),all(d$different_from_normal_area_km2==0),
            nrow(g)==56L,all(g$domain=="common_all_gates"),
            all(g$missing_policy=="complete_climate_soil_candidates_v1"),
            all(table(g$scenario,g$soil_gate)==1))
  fields <- c("valid_pixels","valid_area_km2","below_0.4_pixels",
              "below_0.4_area_km2","sum_area_max_dual")
  audit <- merge(aggregate(z[fields],z[key],sum),g[c(key,fields)],
                 by=key,all=TRUE,suffixes=c(".zones",".national"))
  stopifnot(nrow(audit)==56L)
  for(nm in fields) checked(audit[[paste0(nm,".zones")]],audit[[paste0(nm,".national")]])
  checked(z$sum_area_suitable_ecotypes/z$valid_area_km2,z$area_weighted_mean_suitable_ecotypes,1e-9)
  tab <- data.frame(scenario=z$scenario,gate=z$soil_gate,zone=z$reference_zone,
                    cells=z$valid_pixels,km2=z$valid_area_km2,
                    mean_count=z$area_weighted_mean_suitable_ecotypes,
                    unmatched_km2=z$below_0.4_area_km2)
  mode <- "Repository CSVs. All 56 national totals reconciled with reference-zone sums."
  # The old gate tables were tabulated separately. Test each zone rather
  # than accepting agreement on national totals as a coverage check.
  ok <- subset(avail,availability_status==1)
  stopifnot(nrow(ok)==53*7,all(table(ok$scenario,ok$reference_zone)==1))
  zones_ok <- merge(z,ok,by=c("scenario","reference_zone"),all=TRUE)
  if(nrow(zones_ok)!=2968L || !isTRUE(all(zones_ok$valid_pixels==zones_ok$pixels)) ||
       !isTRUE(all(abs(zones_ok$valid_area_km2-zones_ok$area_km2)<.0001)))
    stop("Coverage mismatch: the figure must include only availability class 1 at EVERY gate.")
  # Use the native climate-only results only to describe excluded cells.
  # Never use full-coverage climate area as the comparator for joint matches.
  native <- native[order(match(native$scenario,steps),native$soil_gate),]
  common <- g[order(match(g$scenario,steps),g$soil_gate),]
  stopifnot(identical(native$scenario,common$scenario),identical(native$soil_gate,common$soil_gate))
  positive <- common$soil_gate>0
  for(col in fields[1:4]) checked(native[positive,col],common[positive,col])
  count_by_zone <- function(s,states,field){
    v <- avail[avail$scenario==s & avail$availability_status %in% states,]
    vapply(ids,function(id) sum(v[v$reference_zone==id,field]),numeric(1))
  }
  zone_audit <- do.call(rbind,lapply(steps,function(s){
    px <- function(states) count_by_zone(s,states,"pixels")
    km <- function(states) count_by_zone(s,states,"area_km2")
    data.frame(scenario=s,zone=paste0("Z",ids),eligible_cells=px(1:4),eligible_km2=km(1:4),
      climate_incomplete_cells=px(2:3),climate_incomplete_km2=km(2:3),
      climate_complete_soil_incomplete_cells=px(4),climate_complete_soil_incomplete_km2=km(4),
      retained_cells=px(1),retained_km2=km(1),retained_pct_area=100*km(1)/km(1:4))
  }))
  rollup <- aggregate(zone_audit[3:10],list(scenario=zone_audit$scenario),sum)
  rollup <- rollup[match(steps,rollup$scenario),]
  domains <- domains[match(steps,domains$scenario),]
  co <- common[!positive,]; full <- native[!positive,]
  checked(rollup$eligible_cells,domains$eligible_cells)
  checked(rollup$eligible_km2,domains$eligible_area_km2)
  checked(rollup$retained_cells,domains$complete_cells)
  checked(rollup$retained_km2,domains$complete_area_km2)
  checked(co$valid_pixels,rollup$retained_cells)
  checked(co$valid_area_km2,rollup$retained_km2)
  checked(full$valid_pixels,domains$climate_complete_cells)
  checked(full$valid_area_km2,domains$climate_complete_area_km2)
  checked(full$valid_pixels-co$valid_pixels,rollup$climate_complete_soil_incomplete_cells)
  checked(full$valid_area_km2-co$valid_area_km2,rollup$climate_complete_soil_incomplete_km2)
  rollup$excluded_soil_gap_with_climate_match_cells <- full$analogue_pixels-
    (co$valid_pixels-co$below_0.4_pixels)
  rollup$excluded_soil_gap_with_climate_match_km2 <- full$analogue_area_km2-
    (co$valid_area_km2-co$below_0.4_area_km2)
  stopifnot(all(rollup$excluded_soil_gap_with_climate_match_cells>=0),
            all(rollup$excluded_soil_gap_with_climate_match_cells<=rollup$climate_complete_soil_incomplete_cells),
            all(rollup$excluded_soil_gap_with_climate_match_km2>=0),
            all(rollup$excluded_soil_gap_with_climate_match_km2<=rollup$climate_complete_soil_incomplete_km2+.0001))
  save_csv(rollup,"coverage_exclusions.csv")
  save_csv(zone_audit,"coverage_by_zone.csv")
  message("Coverage checks passed for 2,968 rows. Only status 1 is used in BOTH comparisons.")
  print(rollup[c("scenario","climate_complete_soil_incomplete_cells",
                 "excluded_soil_gap_with_climate_match_cells","retained_cells")],row.names=FALSE)

  stopifnot(setequal(tab$scenario,steps),setequal(tab$gate,gates),setequal(tab$zone,ids),
            all(table(tab$zone,tab$scenario,tab$gate)==1L),nrow(tab)==53L*7L*8L)
  tab <- tab[order(match(tab$scenario,steps),tab$gate,tab$zone),]
  at <- function(field) array(tab[[field]],c(53,8,7),
                        dimnames=list(paste0("Z",ids),as.character(gates),steps))
  M <- at("mean_count"); U <- at("unmatched_km2"); A <- at("km2"); N <- at("cells")
  checked(A,rep(A[,1,1],56));checked(N,rep(N[,1,1],56),0)
  area <- sum(A[,1,1]); cells <- sum(N[,1,1])
  if(cells!=12374320 || abs(area-8487854.50016239)>.05)
    stop("The common analysis grid differs from the manuscript version.")
  stopifnot(all(A>0),all(M>=0 & M<=53),all(U>=0 & U<=A+.0001),
            all(U[,2:8,]>=U[,1:7,]-.0001),all(M[,2:8,]<=M[,1:7,]+1e-9))
  save_csv(tab,"common_grid_counts.csv")
  cat(mode,"\n",cells," cells, ",sprintf("%.2f",area)," km2. Gate 0 = climate only.\n",sep="")
  # Historical and same-period scenario contrasts are kept separate.
  cmp <- data.frame(first=c(rep(1,6),2:4),last=c(2:7,5:7),
                    kind=c(rep("future_minus_reference",6),rep("SSP585_minus_SSP245",3)))
  bind <- function(x) { a <- do.call(rbind,x); rownames(a) <- NULL; a }
  zones <- bind(lapply(1:9,function(i) {
    f <- cmp$first[i]; l <- cmp$last[i]
    bind(lapply(1:8,function(g){
      dc <- M[,1,l]-M[,1,f]; dj <- M[,g,l]-M[,g,f]
      data.frame(contrast=cmp$kind[i],from=steps[f],to=steps[l],soil_gate=gates[g],
                 reference_zone=paste0("Z",ids),area_km2=A[,1,1],
                 climate_from=M[,1,f],climate_to=M[,1,l],climate_delta=dc,
                 screened_from=M[,g,f],screened_to=M[,g,l],screened_delta=dj,
                 climate_up_screened_down=dc>0 & dj<0)
    }))
  }))
  counts <- bind(lapply(split(zones,rep(1:72,each=53)),function(x){
    data.frame(x[1,1:4],climate_higher=sum(x$climate_delta>0),
           screened_higher=sum(x$screened_delta>0),screened_lower=sum(x$screened_delta<0),
           climate_higher_screened_lower=sum(x$climate_up_screened_down),
           climate_lower_screened_higher=sum(x$climate_delta<0 & x$screened_delta>0),
           climate_mean_delta=weighted.mean(x$climate_delta,x$area_km2),
           screened_mean_delta=weighted.mean(x$screened_delta,x$area_km2))
  }))
  # For a positive gate, lack of a climate match implies lack of a joint match.
  # Subtraction on the same mask partitions the unmatched area exactly.
  nat <- bind(lapply(1:7,function(s) bind(lapply(1:8,function(g) {
    nc <- sum(U[,1,s]); nd <- sum(U[,g,s]); excl <- nd-nc
    data.frame(scenario=steps[s],soil_gate=gates[g],total_km2=area,
               mean_count=weighted.mean(M[,g,s],A[,g,s]),
               no_climate_match_km2=nc,climate_match_but_no_joint_km2=excl,
               all_unmatched_km2=nd,no_climate_match_pct_area=100*nc/area,
               climate_match_but_no_joint_pct_area=100*excl/area,
               all_unmatched_pct_area=100*nd/area,
               climate_match_pct_of_unmatched=if(g>1L && nd>0) 100*excl/nd else NA_real_)
  }))))
  save_csv(zones,"zone_contrasts.csv")
  save_csv(counts,"direction_counts.csv")
  save_csv(nat,"no_analogue.csv")
  main <- subset(counts,soil_gate==.2)
  two <- subset(main,contrast=="SSP585_minus_SSP245")
  hist <- subset(zones,soil_gate==.2 & from=="normal" & to==steps[7])
  pair <- subset(zones,soil_gate==.2 & to==steps[7] & from==steps[4])
  z16c <- M["Z16",1,c(1,5:7)]; z16d <- M["Z16",4,c(1,5:7)]
  late <- subset(nat,soil_gate==.20 & scenario %in% steps[c(4,7)])
  sens <- subset(counts,from==steps[4] & to==steps[7])
  stopifnot(nrow(hist)==53,nrow(pair)==53,nrow(late)==2,
            all(two$climate_higher==c(7,10,11)),all(two$screened_higher==c(5,3,0)),
            sum(hist$climate_up_screened_down)==8,sum(hist$screened_delta<0)==52,
            sum(pair$climate_up_screened_down)==11,all(pair$screened_delta<0),
            all(sens$screened_lower==c(42,52,52,53,53,53,53,53)))
  checked(late$climate_match_pct_of_unmatched,c(78.747,81.936),.001)
  print(two[,c("from","to","climate_higher","screened_higher","screened_lower")],row.names=FALSE)
  print(late[,c("scenario","all_unmatched_km2","climate_match_pct_of_unmatched")],row.names=FALSE)

  # All graphics below are drawn directly in R from the summaries above.
  # Dimensions in points. PDF uses vector paths and text. PNG is a 450 dpi preview.
  ink <- "#172E3B"; muted <- "#455D69"; pale <- "#D9E2E6"; line <- "#9AABB2"
  blue <- "#3569A1"; green <- "#007666"; rust <- "#B94A20"; sand <- "#FEF0E7"
  navy <- "#354F68"; grey <- "#698796"; white <- "#FFFFFF"
  nd <- "\u2013"; mn <- "\u2212"
  years <- function(x) gsub("-",nd,x,fixed=TRUE)
  SSP <- paste0("SSP",c("2","5"),nd,c("4.5","8.5"))
  ss <- SSP[2]
  tx <- function(x,y,l,s=8,col=ink,b=FALSE,adj=0,rot=0)
    text(x,y,l,cex=s/10,col=col,font=if(b)2 else 1,adj=c(adj,.5),srt=rot)
  seg <- function(x,y,x2,y2,col=line,lw=.8,lt=1)
    segments(x,y,x2,y2,col=col,lwd=lw,lty=lt,lend=1)
  block <- function(x,y,x2,y2,col) rect(x,y,x2,y2,col=col,border=NA)
  dot <- function(x,y,col,r=2.4,edge=white,w=.7){
    symbols(x,y,circles=rep_len(r,length(x)),inches=FALSE,add=TRUE,bg=col,fg=edge,lwd=w)
  }
  headp <- function(x,y,l,lab,sub){
    tx(x,y,l,11,ink,TRUE);tx(x+15,y,lab,9.3,ink,TRUE)
    tx(x+15,y+13,sub,7.6,muted)
  }
  legend_box <- function(x,y,col,l,sz=7.6){
    block(x,y-3.2,x+6.4,y+3.2,col)
    tx(x+10,y,l,sz,muted)
  }
  # R uses the same logical aspect ratio for both graphics devices.
  render <- function(name,W,H,draw){
    for(fmt in c("pdf","png")){
      fname <- file.path(out,paste0(name,".",fmt))
      if(fmt=="pdf"){
        if(capabilities("cairo")) cairo_pdf(fname,width=W/72,height=H/72,family="sans",pointsize=10)
        else pdf(fname,width=W/72,height=H/72,family="Helvetica",pointsize=10,useDingbats=FALSE)
      } else {
        png(fname,width=W/72,height=H/72,units="in",res=450,pointsize=10,bg="white",
            type=if(capabilities("cairo")) "cairo" else getOption("bitmapType"))
      }
      tryCatch({
        par(mar=rep(0,4),family="sans",xaxs="i",yaxs="i",xpd=NA,cex=1)
        plot.new();plot.window(xlim=c(0,W),ylim=c(H,0))
        draw()
      },finally=dev.off())
    }
  }
  scale1 <- function(lo,hi,left,right) function(v) left+(right-left)*(v-lo)/(hi-lo)
  axis_y <- function(x0,x1,y,ticks,label=NULL){
    yy <- y(ticks)
    seg(x0,yy,x1,yy,pale,.65)
    tx(x0-6,yy,if(is.null(label)) ticks else label,7.5,muted,adj=1)
  }
  coverage_note <- function(y){
    seg(6,y-9,512,y-9,pale)
    tx(6,y,"All comparisons use the same 12,374,320 cells with complete climate and soil predictions for all 53 ecotypes.",7.4,ink,TRUE)
    tx(6,y+11,"Cells with incomplete predictions are excluded from both analyses, including the climate-only comparison.",7.4,muted)
  }
  main_figure <- function(){
    coverage_note(426)
    # A. Never derive cell-level classifications from the plotted zone means.
    headp(5,11,"A","Change across 53 reference zones",
          paste0("2071",nd,"2100 minus 1961",nd,"1990 under ",ss))
    X <- scale1(-3.36,3.23,38,255); Y <- scale1(-3.23,.77,183,40)
    block(X(0),Y(0),X(3.23),Y(-3.23),sand)
    axis_y(38,255,Y,-3:0,c(paste0(mn,3:1),"0"))
    seg(38,183,255,183,line,.8)
    seg(X(0),40,X(0),183,"#748893",.85,2); seg(38,Y(0),255,Y(0),"#748893",.85,2)
    tx(X(-3:3),192,c(paste0(mn,3:1),0:3),7.5,muted,adj=.5)
    tx(146.5,206,"Change in mean count, climate only",8,ink,adj=.5)
    tx(10,111,"Change in mean count, climate and soil",8,ink,adj=.5,rot=90)
    clr <- ifelse(hist$climate_up_screened_down,rust,ifelse(hist$screened_delta>0,green,grey))
    dot(X(hist$climate_delta),Y(hist$screened_delta),clr,r=2.65)
    labzone <- function(id,xx,yy,cc){
      r <- hist[hist$reference_zone==id,]
      u <- X(r$climate_delta); v <- Y(r$screened_delta)
      seg(u,v,xx,yy,cc,.8);dot(u,v,cc,r=2.9)
      tx(xx+2,yy,id,7.4,cc,TRUE)
    }
    labzone("Z20",192,44,green);labzone("Z16",226,56,rust)
    labzone("Z43",233,116,rust)
    tx(155,146,paste(sum(hist$climate_up_screened_down),"zones"),9.1,rust,TRUE)
    tx(155,158,"More climate matches,",7.5,rust)
    tx(155,168,"fewer joint matches",7.5,rust)
    # B. Show the actual counts, not a relative scale or an uncertainty band.
    headp(272,11,"B","High-cold meadows (Z16)",
          paste("Mean suitable ecotypes per cell under",ss))
    X <- c(310,369,428,485);Y <- scale1(2.5,6.08,183,40)
    axis_y(301,494,Y,3:6)
    seg(301,183,494,183,line)
    tx(X,193,years(c("1961-1990",periods)),7.1,muted,adj=.5)
    tx(281,111,"Ecotypes per cell",8,ink,adj=.5,rot=90)
    for(l in 1:2){
      vals <- list(z16c,z16d)[[l]]
      cc <- c(blue,green)[l]
      lines(X,Y(vals),col=cc,lwd=2,lend=1)
      if(l==1L) dot(X,Y(vals),cc,2.9) else {
        block(X-2.8,Y(vals)-2.8,X+2.8,Y(vals)+2.8,white)
        block(X-2.25,Y(vals)-2.25,X+2.25,Y(vals)+2.25,cc)
      }
      ypos <- Y(vals[1])+c(-9,11)[l]
      block(X[1]-11,ypos-4.1,X[1]+11,ypos+4.1,white)
      tx(X[1],ypos,sprintf("%.3f",vals[1]),7.5,cc,TRUE,.5)
      tx(X[4]+6,Y(vals[4]),sprintf("%.3f",vals[4]),7.7,cc,TRUE)
    }
    tx(336,Y(z16c[2])-18,"Climate only",8,blue,TRUE)
    tx(340,Y(z16d[2])+20,"Climate and soil",8,green,TRUE)
    tx(441,54,sprintf("+%.1f%%",100*(z16c[4]/z16c[1]-1)),8.4,blue,TRUE,.5)
    tx(450,173,paste0(mn,sprintf("%.1f%%",100*(1-z16d[4]/z16d[1]))),8.4,green,TRUE,.5)
    # C. A same-period comparison rather than a historical change.
    headp(5,232,"C","Zones with a higher mean count",
          paste0("Under ",ss," than under ",SSP[1]," in the same period"))
    legend_box(39,263,blue,"Climate only"); legend_box(119,263,green,"Climate and soil")
    X <- c(75,147,219);Y <- scale1(0,13,391,277)
    axis_y(38,255,Y,seq(0,12,3))
    tx(10,334,"Number of zones (out of 53)",8,ink,adj=.5,rot=90)
    for(j in 1:2){
      n <- list(two$climate_higher,two$screened_higher)[[j]]
      cc <- c(blue,green)[j]; mid <- X+c(-12,12)[j]
      block(mid-10,Y(0),mid+10,Y(n),cc)
      block(mid-7,Y(n)-12,mid+7,Y(n)-3,white)
      tx(mid,Y(n)-7.4,n,8.3,cc,TRUE,.5)
    }
    seg(38,Y(0),255,Y(0),line)
    tx(X,402,years(periods),7.6,muted,adj=.5)
    # D. Mutually exclusive outcomes, in percent of the full common domain.
    headp(272,232,"D","Area without a joint analogue",
          paste0("Share of the common analysis area in 2071",nd,"2100"))
    legend_box(304,262,navy,"No climate match",7.1)
    legend_box(382,262,rust,"Climate match, no joint match",7.1)
    X <- c(360,462); Y <- scale1(0,13,391,277)
    axis_y(310,511,Y,seq(0,12,3))
    tx(281,334,"Share of total area (%)",8,ink,adj=.5,rot=90)
    u <- late$no_climate_match_pct_area
    v <- late$all_unmatched_pct_area
    block(X-28,Y(0),X+28,Y(u),navy)
    block(X-28,Y(u),X+28,Y(v),rust)
    tx(X,Y(u/2),sprintf("%.2f",u),7.1,white,TRUE,.5)
    tx(X,Y((u+v)/2),sprintf("%.2f",v-u),8,white,TRUE,.5)
    block(X-17,Y(v)-12,X+17,Y(v)-3,white)
    tx(X,Y(v)-7.4,sprintf("%.2f%%",v),8.1,ink,TRUE,.5)
    tx(X,402,SSP,7.6,muted,adj=.5)
    seg(310,Y(0),511,Y(0),line)
  }
  render("Climate_soil_overlap",520,448,main_figure)

  # Supplement: the eleven zones selected solely by climate-only increases.
  # Keep Z19 in the original classification and identify it explicitly.
  labels <- c(Z10="Montane needleleaf forests",Z16="High-cold meadows",
              Z18="Subalpine deciduous scrub",Z19="No vegetation",
              Z20="Alpine sparse vegetation",Z22="Alpine cushion vegetation",
              Z31="High-cold steppes",Z38="Annual herb deserts",Z43="High-cold marshes",
              Z45="Subalpine needleleaf scrub",Z46="Subalpine sclerophyllous scrub")
  selected <- pair$reference_zone[pair$climate_delta>0]
  D <- M[selected,,7]-M[selected,,4]
  stopifnot(nrow(D)==11,all(selected %in% names(labels)))
  heat <- function(v){
    if(abs(v)<1e-10) return("#F8FAFB")
    u <- min(1,sqrt(abs(v)/.82))
    cols <- if(v>0) c("#F4F8FB","#21578A") else c("#FEF6F0","#B43E18")
    colorRampPalette(cols)(101)[1L+round(u*100)]
  }
  signed <- function(v){
    if(abs(v)<1e-10) return("0")
    if(abs(v)<.005) return(paste0(if(v<0) mn else "+",sprintf("%.4f",abs(v))))
    paste0(if(v>0) "+" else mn,sprintf("%.2f",abs(v)))
  }
  extra_figure <- function(){
    coverage_note(472)
    headp(5,11,"A","Effect of the soil threshold on the scenario contrast",
          paste0("Mean count under ",ss," minus that under ",SSP[1]," in 2071",nd,"2100. Only zones with a climate-only increase are shown."))
    # A small whitespace break separates the bypass from the seven soil gates.
    xx <- c(180,seq(230,488,by=43))
    tx(10,55,"Reference zone",7.9,ink,TRUE)
    tx(xx[1],44,"Climate",7.5,blue,TRUE,.5); tx(xx[1],54,"only",7.5,blue,TRUE,.5)
    tx(359,39,"Minimum soil suitability (strictly greater than threshold)",7.8,ink,TRUE,.5)
    seg(209,46,509,46,pale)
    tx(xx[-1],55,sprintf("%.2f",gates[-1]),7.8,ink,TRUE,.5)
    yy <- 72+15.7*(seq_along(selected)-1)
    for(i in seq_along(selected)){
      id <- selected[i]
      tx(10,yy[i],id,7.5,ink,TRUE);tx(31,yy[i],labels[id],7.45,muted)
      for(j in 1:8){
        val <- D[i,j]
        block(xx[j]-20.8,yy[i]-7.45,xx[j]+20.8,yy[i]+7.45,heat(val))
        tx(xx[j],yy[i],signed(val),7.7,if(abs(val)>=.345)white else ink,abs(val)>=.345,.5)
      }
    }
    rect(xx[4]-21.15,yy[1]-7.85,xx[4]+21.15,tail(yy,1)+7.85,col=NA,border=ink,lwd=1.2)
    tx(10,248,"Zones with an increase (of 53)",7.7,ink,TRUE)
    tx(xx,248,sens$screened_higher,8.3,ink,TRUE,.5)
    tx(10,263,"Blue indicates a higher count under SSP5-8.5 and orange a lower count. The outline marks the primary threshold of 0.20.",
       7.1,muted)
    headp(5,289,"B","Climate matches within the area lacking a joint analogue",
          paste0("Percentage of the unmatched area with at least one climate match in 2071",nd,"2100, at each soil threshold."))
    X <- scale1(.10,.50,50,408); Y <- scale1(74,86,420,320)
    axis_y(50,408,Y,seq(74,86,by=3))
    tx(12,370,"Share (%)",8,ink,adj=.5,rot=90)
    seg(X(.2),320,X(.2),420,line,.9,2)
    seg(50,420,408,420,line)
    tx(X(gates[-1]),431,sprintf("%.2f",gates[-1]),7.6,muted,adj=.5)
    tx(229,447,"Soil suitability threshold",8,ink,adj=.5)
    for(i in 1:2){
      s <- steps[c(4,7)[i]]
      u <- nat[nat$scenario==s & nat$soil_gate>0,]
      xx <- X(u$soil_gate)
      yy <- Y(u$climate_match_pct_of_unmatched)
      cc <- c(navy,"#873D78")[i]
      lines(xx,yy,col=cc,lty=c(2,1)[i],lwd=1.85)
      dot(xx,yy,cc,2.65);dot(xx[3],yy[3],cc,3.8)
      ypos <- yy[3]+c(12,-12)[i]
      block(xx[3]-17,ypos-4.7,xx[3]+17,ypos+4.7,white)
      tx(xx[3],ypos,
         sprintf("%.2f%%",u$climate_match_pct_of_unmatched[3]),8.2,cc,TRUE,.5)
      tx(417,tail(yy,1),SSP[i],8.2,cc,TRUE)
    }
  }
  render("Soil_threshold_checks",520,494,extra_figure)
  cat("Wrote two PDF figures, two PNG previews and six CSV tables to\n",out,"\n")
})

