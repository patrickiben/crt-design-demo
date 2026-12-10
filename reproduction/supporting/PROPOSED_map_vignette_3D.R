#!/usr/bin/env Rscript
# PROPOSED, SEPARATE deliverable (does NOT touch the manuscript source or its Rmd).
# 3D ELEVATION version of the public-data reproducibility vignette: applies the framework's
# DIRECTED contamination connectedness (net source/sink, NET_i) to fully open Malaria Atlas
# Project (MAP) Pf parasite-rate points for Uganda, rendered over AWS-terrain elevation.
# Outputs (in this directory):
#   PROPOSED_map_vignette_3D_figure.png/.pdf   - static publication figure (persp + trans3d)
#   CCR_MAP_directed_3D_elevation.html         - interactive rotatable 3D map (plotly; self-contained)
# Public, redistributable, citable; cites only published sources. Requires: malariaAtlas, elevatr,
# terra, plotly, htmlwidgets (no pandoc/OpenGL needed). Network needed only on first run.
suppressMessages({library(malariaAtlas); library(elevatr); library(terra); library(plotly); library(htmlwidgets)})
set.seed(20260610); OUT <- "."

## 1. public MAP points -> aggregated sites (identical logic to PROPOSED_map_vignette.R)
pr <- suppressMessages(getPR(country="Uganda", species="Pf")); pr$prev <- pr$positive/pr$examined
pr <- pr[is.finite(pr$latitude)&is.finite(pr$longitude)&is.finite(pr$prev)&pr$examined>0,]
yr <- 2009
v <- pr[is.finite(pr$year_start)&pr$year_start>=yr, c("latitude","longitude","examined","prev","year_start")]
names(v) <- c("lat","lon","mass","prev","year"); v <- v[is.finite(v$prev)&v$mass>0,]
v$key <- paste(round(v$lat,3), round(v$lon,3))
v <- do.call(rbind, lapply(split(v,v$key), function(g) data.frame(
  lat=g$lat[1], lon=g$lon[1], mass=sum(g$mass), prev=sum(g$prev*g$mass)/sum(g$mass), year=max(g$year))))
n <- nrow(v)

## 2. directed contamination connectedness (NET_i = out - in; source = size x prev, sink = size)
hav <- function(a1,o1,a2,o2){R<-6371;t<-pi/180;dp<-(a2-a1)*t;dl<-(o2-o1)*t
  x<-sin(dp/2)^2+cos(a1*t)*cos(a2*t)*sin(dl/2)^2; 2*R*asin(pmin(1,sqrt(x)))}
D <- matrix(0,n,n); for(i in 1:n)for(j in 1:n) if(i!=j) D[i,j]<-hav(v$lat[i],v$lon[i],v$lat[j],v$lon[j])
Df <- pmax(D,0.5); diag(Df)<-Inf
Fx <- outer(v$mass*v$prev, v$mass)/(Df^2); diag(Fx)<-0
v$NET <- rowSums(Fx)-colSums(Fx); v$NETn <- v$NET/max(abs(v$NET)); v$role <- ifelse(v$NET>0,"transmitter","receiver")

## 3. elevation (AWS terrain tiles) + sample at points; downsample to a plotting grid
dem <- rast(get_elev_raster(locations=data.frame(x=v$lon,y=v$lat), prj="EPSG:4326", z=7, clip="bbox", expand=0.25, verbose=FALSE))
v$elev <- terra::extract(dem, cbind(v$lon,v$lat))[,1]
demS <- terra::aggregate(dem, fact=max(1,round(max(dim(dem)[1:2])/180)), fun=mean, na.rm=TRUE)
em <- matrix(values(demS), nrow=nrow(demS), byrow=TRUE)
xs <- xFromCol(demS,1:ncol(demS)); ys <- yFromRow(demS,1:nrow(demS))
ys_asc <- rev(ys); em2 <- em[nrow(em):1,]; em2[is.na(em2)] <- min(em2,na.rm=TRUE)
lo<-as.numeric(quantile(em2,.002)); hi<-as.numeric(quantile(em2,.999)); em2<-pmin(pmax(em2,lo),hi)
zoff <- 130

## 4. static publication figure (persp; no OpenGL)
zmat <- t(em2)
render_static <- function(dev_open,file){ dev_open(file); par(mar=c(1,1.8,3.2,1), bg="white")
  zf<-(zmat[-1,-1]+zmat[-1,-ncol(zmat)]+zmat[-nrow(zmat),-1]+zmat[-nrow(zmat),-ncol(zmat)])/4
  pal<-colorRampPalette(c("#2c6b3f","#6aa84f","#cBb36a","#9c7a4a","#7a5a3a","#efefef"))(100)
  pm<-persp(xs,ys_asc,zmat,theta=-37,phi=28,expand=0.32,col=pal[cut(zf,100,labels=FALSE)],border=NA,
            scale=TRUE,shade=0.45,ltheta=-30,lphi=40,box=TRUE,axes=TRUE,xlab="Longitude",ylab="Latitude",
            zlab="Elevation (m)",ticktype="detailed",nticks=4,cex.axis=0.6)
  pts<-trans3d(v$lon,v$lat,v$elev+zoff,pm); ord<-order(abs(v$NETn))
  points(pts$x[ord],pts$y[ord],pch=21,bg=adjustcolor(ifelse(v$NET>0,"#b2182b","#2166ac"),.85)[ord],
         col="black",cex=(0.5+2.6*abs(v$NETn))[ord],lwd=0.5)
  title(main=sprintf("Directed contamination connectedness on Uganda elevation\nPublic MAP Pf prevalence points (n=%d, year >= %d)",n,yr),cex.main=0.95,font.main=1)
  legend("topright",c("net source","net sink"),pch=21,
         pt.bg=c(adjustcolor("#b2182b",.85),adjustcolor("#2166ac",.85)),col="black",bty="n",cex=0.72,pt.cex=1.2)
  legend("topleft",c("marker size scales with |NET|","points lifted 130 m for legibility"),bty="n",cex=0.6,text.col="grey30")
  dev.off() }
render_static(function(f) png(f,2000,1850,res=300), file.path(OUT,"PROPOSED_map_vignette_3D_figure.png"))
render_static(function(f) pdf(f,width=6.7,height=6.2),   file.path(OUT,"PROPOSED_map_vignette_3D_figure.pdf"))

## 5. interactive 3D (plotly); explicit diverging scale -1->blue(sink) .. +1->red(source)
terrain<-list(c(0,"#2c6b3f"),c(.25,"#6aa84f"),c(.5,"#cBb36a"),c(.72,"#9c7a4a"),c(.88,"#7a5a3a"),c(1,"#f2f2f2"))
netscale<-list(c(0,"#2166ac"),c(.5,"#f7f7f7"),c(1,"#b2182b"))
v$labt<-sprintf("Pf prevalence: %.0f%%<br>examined: %.0f<br>elevation: %.0f m<br>NET: %+.2f (%s)",100*v$prev,v$mass,v$elev,v$NETn,v$role)
p <- plot_ly() |>
  add_surface(x=xs,y=ys_asc,z=em2,colorscale=terrain,showscale=FALSE,opacity=.93,hoverinfo="skip",
              lighting=list(ambient=.75,diffuse=.6),
              contours=list(z=list(show=TRUE,usecolormap=TRUE,project=list(z=FALSE),width=1,color="rgba(60,40,20,.25)"))) |>
  add_markers(x=v$lon,y=v$lat,z=v$elev+zoff,showlegend=FALSE,
              marker=list(size=5+15*abs(v$NETn),color=v$NETn,colorscale=netscale,cmin=-1,cmax=1,
                          line=list(width=.6,color="rgba(20,20,20,.7)"),
                          colorbar=list(title=list(text="NET_i\n(+ source / - sink)",side="top"),len=.55,x=.95)),
              text=v$labt,hovertemplate="%{text}<extra></extra>") |>
  layout(showlegend=FALSE,
         title=list(text=sprintf("<b>Directed contamination connectedness on Uganda terrain</b><br><sup>Public MAP Pf prevalence points (n=%d, year >= %d) on AWS-terrain elevation; red = net source, blue = net sink; size ~ |NET|</sup>",n,yr),x=.02,xanchor="left",font=list(size=15)),
         scene=list(xaxis=list(title="Longitude"),yaxis=list(title="Latitude"),zaxis=list(title="Elevation (m)"),
                    aspectmode="manual",aspectratio=list(x=1.7,y=1.15,z=.55),camera=list(eye=list(x=-1.45,y=-1.55,z=.85))),
         margin=list(t=70,l=0,r=0,b=0))
hp <- file.path(OUT,"CCR_MAP_directed_3D_elevation.html")
saveWidget(p, hp, selfcontained=FALSE, title="Directed contamination connectedness - Uganda 3D")

## 6. self-contain WITHOUT pandoc (inline the *_files deps), then remove the deps dir
selfcontain <- function(path){
  fb <- sub("\\.html$","",basename(path)); base <- dirname(path)
  h <- paste(readLines(path,warn=FALSE), collapse="\n")
  inl <- function(h, rx, open, close){ repeat{ m<-regexpr(rx,h,perl=TRUE); if(m[1]==-1) break
    full<-regmatches(h,m); rel<-sub(rx,"\\1",full,perl=TRUE)
    cont<-paste(readLines(file.path(base,rel),warn=FALSE),collapse="\n")
    h<-paste0(substr(h,1,m[1]-1),open,"\n",cont,"\n",close,substr(h,m[1]+attr(m,"match.length"),nchar(h))) }; h }
  h <- inl(h, sprintf('<script src="(%s_files/[^"]+)"[^>]*></script>',fb), "<script>","</script>")
  h <- inl(h, sprintf('<link href="(%s_files/[^"]+\\.css)"[^>]*/>',fb), "<style>","</style>")
  writeLines(h, path); unlink(file.path(base, paste0(fb,"_files")), recursive=TRUE)
}
selfcontain(hp)
cat(sprintf("DONE  sites n=%d | top source NET=%+.2f | top sink NET=%+.2f\n", n, max(v$NETn), min(v$NETn)))
cat("wrote: PROPOSED_map_vignette_3D_figure.{png,pdf} and CCR_MAP_directed_3D_elevation.html (self-contained)\n")
