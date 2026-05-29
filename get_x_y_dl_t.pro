
PRO get_x_y_dl_t,trkfile,lattice,dt=dt,fix=fix,outfilename = outfilename
;get the dynamic lindemann parameter of an xyt data, and save the data as xydlt.gdf (i.e. x y indemann t-dt)
if not keyword_set(dt) then dt=20.0;calculate the dynamic lindemann paremeter of a particle at time t with the trajectory of +-dt range, therefore the first/last dt frame will lost. the dynamic msd must reach its plateau within dt time.

trkcutoff=fix(0.3*dt); if the track of a particle is less than this value, then it is treated as a liquid particle (lindemann=1).

;dedriftfortrack,xytfile      
;trk = track(xyt,7,goodenough = 1,memory = 5)
trk =read_gdf(trkfile)
tmin = min(trk[2,*],max=tmax)
nrow=n_elements(trk[0,*])
res=fltarr(5,nrow);extra 2 collumns for sdl and id
;write_gdf,trk,'trk.gdf'
;LIneighbors,trk                    ;get all neighborlist 
;alllist = read_gdf('alllist.gdf')
;framepoints,alllist[1,*],nlist,lit
;LIdelta,trk,dt
;delta = read_gdf('delta.gdf')
help,trk
delta = getdrs(trk,dt)
nf = max(trk[2,*]) 
count=0L
start=tmin
ed=tmax-dt-1   ; nf-dt-1  
ct=0L
ss=0
for i=start,ed do begin 

if i mod 500 eq 0 then print,'sdl process:',(i-start)/(ed-start)*100,'%'
;print,'for frame ',i,' sdl'

  xy=delta[*,where(delta[4,*] eq i,np)] ; got the xytid data of frame i
;  p4=psi4(xy[0:1,*],lattice)
  p6=psi6(xy[0:1,*])  
  res[0:1,count:count+np-1]=xy[0:1,*]   ; lindemann of each particle j (with id xy[ncol+2,j])
  res[4,count:count+np-1]=xy[5,*]       ; id
  triangulate,xy[0,*],xy[1,*],tr,connectivity = list
;  list = alllist[0,lit[i]:lit[i+1]-1]  ; neighbor list of frame i
  
  for j=0,np-1 do begin
    ; print, 'particle:',j
        disp2=0.
        countdisp2 = 0L
        deltaxj = xy[2,j]
        deltayj = xy[3,j]
        nbr = list[list[j]:list[j+1]-1]
        nbr = nbr( where( nbr ne j, nn ) )  ; bug in triangulate
        dx = xy(0,nbr) - xy(0,j)
        dy = xy(1,nbr) - xy(1,j)
        dis=sqrt((dx^2+dy^2))
        w=where( dis lt lattice * 1.2,p)

        if p gt 0. then  begin
                  nbr =nbr[w]
                  if deltaxj le 100 then begin
                      for k=0,p-1 do begin ; neighbour list
                          deltaxk = xy[2,nbr[k]]
                          deltayk = xy[3,nbr[k]]
                          if deltaxk le 100 then begin
                              disp2 = disp2 + (deltaxk-deltaxj)^2 + (deltayk - deltayj)^2
                              countdisp2 = countdisp2 + 1
                          endif    
                      endfor
                      if countdisp2 ge 1 then begin
                      sdl=sqrt(disp2/countdisp2/2)/lattice
                      endif else begin
                      sdl=1.    ;not properly...
                      endelse
                    endif else begin
                    sdl =1.
                    endelse
                    
           endif else begin
               sdl=1.
            endelse
                    
                    
                 
;        nbonds4=abs(real_part(p4[j]) * real_part(p4[nbr[w]])+imaginary(p4[j])*imaginary(p4[nbr[w]]))
;        nbonds6=abs(real_part(p6[j]) * real_part(p6[nbr])+imaginary(p6[j])*imaginary(p6[nbr]))
;        nbonds4 =0.
;        if p gt 0. then   nbonds4=abs(p4[j]*conj(p4[nbr[w]])) else nbonds =0.
;        nbonds6=abs(p6[j]*conj(p6[nbr]))
;        n4=where(nbonds4[*] ge 0.5, count4)
;        n6=where(nbonds6[*] ge 0.5, count6) 
;        if count4 ge 2.  then res[3,count+j]=1 else res[3,count+j]=0
;        if count6 ge 3.  then res[4,count+j]=1 else res[4,count+j]=0 
        
          res[2,count+j]=sdl
            endfor

  res[3,count:count+np-1]=i

  count=count+np
endfor

write_gdf,res[*,0:count-1],'xysdltid.gdf'

if not keyword_set(outfilename) then outfilename = 'xydltid.gdf'
average_sdl,0.5*dt,trkcutoff,'xysdltid.gdf',lattice,outfilename,fix=fix
;refine,lattice

print,'Job is done.'
end

;inputfile: xysdl43tid   :  x y sdl t id
PRO average_sdl,dt,trkcutoff,inputfile,lattice,outputfilename,fix=fix
c=lattice*lattice
xysdltid = read_gdf(inputfile)
nraw = n_elements(xysdltid[0,*])
xydlt = fltarr(5,nraw)
tmin = min(xysdltid[3,*])
tmax = max(xysdltid[3,*])
count = 0L

xysdltid = xysdltid[*,sort(xysdltid[4,*])]   ;  x  y  sdl  t  id
framepoints,xysdltid[4,*],nid,idpt
print,'total:',nid


for i = 0L , nid-1 do begin
  
if i mod 10000. eq 0 then print,'average process finished:',((i+1.)/nid)*100.,'%'

    xyid = xysdltid[*,idpt[i]:idpt[i+1]-1]
    xyid = xyid[*,sort(xyid[3,*])]
    res =xyid
    nt = idpt[i+1]-idpt[i]
    if nt ge trkcutoff then begin
        if nt lt dt then begin
            for j = 0, nt-trkcutoff-1 do begin
              data =filter(res[2,j:j+trkcutoff])
              xyid[2,j] = mean(data)
            endfor
            for j= nt-trkcutoff,nt-1 do begin
                  data = filter(res[2,j:nt-1])
                  xyid[2,j] = mean(data)
            endfor
       endif else begin
            for k=0, nt-dt-1 do begin

    mistrk = res[3,k+dt]-res[3,k]-dt
    if mistrk eq 0. then begin
        data = filter(res[2,k:k+dt])
      xyid[2,k] = mean(data)
    endif else begin
        data = filter(res[2,where(res[3,*] ge res[3,k] and res[3,*] le (res[3,k]+dt))])
      xyid[2,k] = mean(data)
    endelse
            endfor
            for k = nt-dt,nt-1 do begin
              data =filter(res[2,k:nt-1])
      xyid[2,k] = mean(data)
      endfor
        endelse
      
    endif else begin
  for l =0,nt-1 do begin
      xyid[2,l]= mean(res[2,l:nt-1])
  endfor
    endelse

  
 xydlt[0:4,count:count+nt-1] = xyid[0:4,*]

 
 count= count+nt

endfor

xydlt=xydlt[*,sort(xydlt[3,*])]
;xydlt=xydlt[*,where(xydlt[3,*] lt tmax-dt)]


;framepoints,xydlt[3,*],nf,fr
;res = fltarr(5)
;print,'fixing unreasonal lindemann...'
;for l = 0L, nf-1L do begin
;    if (l+1) mod 1000 eq 0 then print,l*100./nf,'%'
;    xy0 =xydlt[*,fr[l]:fr[l+1]-1]
;    np = fr[l+1]-fr[l]
;    triangulate,xy0[0,*],xy0[1,*],tr,connectivity = list
;    
;    type = identi_tri_square(xy0[0:1,*],lattice,crt=0.36)
;    
;;    for c =0L, 2L do begin
;;       p = where(xy0[2,*] eq 1 and type ne 3,countp)
;;        for m =0L,countp-1L do begin      
;;            nbr = list[list[p[m]]:list[p[m]+1]-1]
;;            nbr = nbr( where( nbr ne p[m], nn ) )  ; bug in triangulate
;;            pp = where(xy0[2,nbr] lt 0.3,countpp)
;;            if countpp ge 1 then xy0[2,p[m]] = mean(xy0[2,nbr[pp]]) 
;;;            if countpp ge 1 then print, xy0[2,p[m]]
;;        endfor         
;;   endfor
;
;
; p = where(type ne 3,countp,complement=pc,ncomplement=npc) 
; if countp ge 1 then begin  
;            for dd = 0L,1L do begin
;              tem = xy0
;              pl = where(xy0[2,p[*]] ge 0.2, countpl)
;          ;    print,countpl
;              if countpl ge 1 then begin
;                  for n = 0L, countpl-1L do begin 
;                        nbr = list[list[p[pl[n]]]:list[p[pl[n]]+1]-1]
;                        nbr = nbr( where( nbr ne p[pl[n]], nn ) )  ; bug in triangulate
;                        pp = where(xy0[2,nbr] lt 0.2,countpp)
;                        if countpp ge 5 then xy0[2,p[pl[n]]] = mean(tem[2,nbr[pp]])
;          
;                  endfor
;              endif    
;            endfor 
;
;    ;print,'coarse graining...'  
;    
;    p = where(type ne 3 and xy0[2,*] lt 0.2,countp)
;    tem = xy0
;    if countp ge 1 then begin
;       for n=0L, countp-1L do begin
;                  nbr = list[list[p[n]]:list[p[n]+1]-1]
;                  nbr = nbr( where( nbr ne p[n], nn ) )  ; bug in triangulate
;                  pp =where(tem[2,nbr] lt 0.2,countpp)
;                  if countpp ge 2 then xy0[2,p[n]] = mean([[tem[2,nbr[pp]]],[tem[2,p[n]]]])
;       endfor
;      
;    endif
;
;  
;  ;for crystal-like particles surrounded by liquid
;    p =where(xy0[2,*] lt 0.2 and type eq 3,countp)
;    ;print,countp
;    if countp ge 1 then begin
;       for n=0L, countp-1L do begin
;                  nbr = list[list[p[n]]:list[p[n]+1]-1]
;                  nbr = nbr( where( nbr ne p[n], nn ) )  ; bug in triangulate
;                  pp =where(xy0[2,nbr] ge 0.2,countpp)
;                  if countpp ge 1 then xy0[2,p[n]] = 1
;       endfor
;    endif
;    ; for liquid-like particles surrounded by crystal   
;    p = where(xy0[2,*] ge 0.2,countp)
;    class = fltarr(np)
;    ;print,countp
;    if countp ge 1 then begin
;       for n=0L, countp-1L do begin
;                  nbr = list[list[p[n]]:list[p[n]+1]-1]
;                  nbr = nbr( where( nbr ne p[n], nn ) )  ; bug in triangulate
;                  d = (xy0[0,p[n]]-xy0[0,nbr])^2 + (xy0[1,p[n]]-xy0[1,nbr])^2
;                  pp =where(xy0[2,nbr] lt 0.2,countpp)
;                  pd = where(d le 0.5*c,countpd)
;                  if countpd ge 1 and countpp eq nn then class[p[n]] = 1
;       endfor
;      
;    endif 
;    p  =where(class eq 0)
;    xy0 = xy0[*,p]
;
;
; endif 
; 
;res = [[res],[xy0]]
;endfor
;res = res[*,1:n_elements(res[0,*])-1]

;write_gdf,res,outputfilename
write_gdf,xydlt,outputfilename
print,'Note:xydltid.gdf has been written!'

end

