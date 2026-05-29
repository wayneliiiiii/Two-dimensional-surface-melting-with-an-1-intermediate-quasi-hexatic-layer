;xyrange: [xmin,xmax,ymin,ymax]
;xyt:[x,y,t]
;range: r range

pro Hansumgr,xyt,grfile=grfile,g6file=g6file,GGG=GGG,GGrfile=GGrfile,binwidth=binwidth,range=range,xyrange=xyrange,allframe=allframe,density=density

IF KEYWORD_SET(xyrange) THEN BEGIN
 p=where(xyt[0,*] ge xyrange[0] and xyt[0,*] lt xyrange[1] and xyt[1,*] ge xyrange[2] and xyt[1,*] lt xyrange[3])
 xyt=xyt[*,p]
ENDIF ELSE BEGIN
 xyrange=[min(xyt[0,*]),max(xyt[0,*]),min(xyt[1,*]),max(xyt[1,*])]
ENDELSE
p=0;clear memory
w=double(xyrange[1]-xyrange[0])
h=double(xyrange[3]-xyrange[2])
IF NOT KEYWORD_SET(binwidth) THEN binwidth=1.0
IF NOT KEYWORD_SET(range) THEN range=min([w,h])/2.
nbins=fix(range/binwidth);avoid e.g.  100/0.2 may =50 or 51

framepoints,xyt[2,*],nframe,fp
gr=dblarr(nframe+1,nbins)
gr[0,*]=(DINDGEN(nbins) + 0.5) * binwidth
IF KEYWORD_SET(g6file) THEN BEGIN
g6=dcomplexarr(nframe+1,nbins)
g6[0,*]=(DINDGEN(nbins) + 0.5) * binwidth
 IF KEYWORD_SET(GGrfile) THEN BEGIN
  m=n_elements(GGG[0,*]);3 vector G should give same result.
  GGr=dcomplexarr(m,nframe+1,nbins)
  for i=0,m-1 do GGr[i,0,*]=(DINDGEN(nbins) + 0.5) * binwidth
 ENDIF
ENDIF
IF NOT KEYWORD_SET(density) THEN density = n_elements(xyt[0,*])/nframe/w/h
count=0
print,density,nframe,w,h

for i=0,nframe-1 do begin
 print,i
 xy=xyt[0:1,fp[i]:fp[i+1]-1]
 ;tmp=mgrexact(xy,binwidth=binwidth,range=range,idens=density,width=w,height=h,/quiet)
 IF KEYWORD_SET(grfile) THEN BEGIN
  tmp=grexact(xy,binwidth=binwidth,range=range,xlimits=xyrange[0:1],ylimits=xyrange[2:3],idens=density);,/quiet)
  gr[i+1,*]=tmp[1,0:nbins-1]
  print,i+1
 ENDIF
 IF KEYWORD_SET(g6file) THEN BEGIN
  tmp=Hancorrframe(xy,nbins,G=GGG,binsize=binwidth)
  g6[i+1,*]=tmp[1,0:nbins-1]
  IF KEYWORD_SET(GGrfile) THEN for j=0,m-1 do GGr[j,i+1,*]=tmp[j+2,0:nbins-1]
 ENDIF
 if i*100./nframe gt count then begin
  print, count,"% done"
  count=count+5
 endif

endfor
print,'nframe0:',nframe
IF KEYWORD_SET(allframe) THEN BEGIN
 If KEYWORD_SET(grfile) THEN write_gdf,gr,grfile
 If KEYWORD_SET(g6file) THEN write_gdf,g6,g6file
 If KEYWORD_SET(GGrfile) THEN write_gdf,GGr,GGrfile
ENDIF ELSE BEGIN
 If KEYWORD_SET(grfile) THEN BEGIN

  res=gr[0:2,*]
  for i=0,nbins-1 do begin
   res[1,i]=mean(gr[1:nframe,i])
   res[2,i]=stddev(gr[1:nframe,i])
  endfor
  write_gdf,res,grfile
 Endif

 If KEYWORD_SET(g6file) THEN BEGIN
  res=g6[0:2,*]
  for i=0,nbins-1 do begin
   res[1,i]=mean(g6[1:nframe,i])
   res[2,i]=stddev(g6[1:nframe,i])
  endfor
  write_gdf,res,g6file
 Endif

 If KEYWORD_SET(GGrfile) Then Begin
  res=dcomplexarr(2*m+1,nbins)
  res[0,*]=g6[0,*]
  for i=0,nbins-1 do begin
   for j=0,m-1 do begin
    res[j*2+1,i]=mean(GGr[j,1:nframe,i])
    res[j*2+2,i]=stddev(GGr[j,1:nframe,i])
   endfor
  endfor
  write_gdf,res,'gr.gdf'

 Endif
ENDELSE

end
