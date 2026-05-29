PRO plot_lindemann,gdfdata,w,h,frame=frame,critical_radius=critical_radius,dt=dt,r_s=r_s,r_l=r_l,prename=prename,collindemann=collindemann,colradius=colradius,minl=minl,maxl=maxl,lowvalue=lowvalue,highvalue=highvalue,folder=folder, colortable = colortable
;plot color image according to lindemann
;gdfdata='xyltid.gdf', must be tracked
;w=1360
;h=1024

if not keyword_set(colortable) then colortable=13
xyltid=read_gdf(gdfdata)
if keyword_set(folder) then CD,folder
ncol=n_elements(xyltid[*,0])
nrow=n_elements(xyltid[0,*])
if not keyword_set(dt)              then dt=1;plot every dt frame
if not keyword_set(r_s)             then r_s=13.6/2.3 
if not keyword_set(r_l)             then r_l=13.5/2.3
if not keyword_set(prename)         then prename=""
if not keyword_set(collindemann)    then collindemann=ncol-3
;if not keyword_set(colradius)       then colradius=3
if not keyword_set(colradius)       then colradius=0
if not keyword_set(critical_radius) then critical_radius=2000;if not set, all particles will have the same radius r_s
if not keyword_set(minl)            then minl=0.01
if not keyword_set(maxl)            then maxl=0.2
if not keyword_set(lowvalue)        then lowvalue=45
if not keyword_set(highvalue)       then highvalue=255
lfrac=0
hfrac=1
framepoints,xyltid[3,*],nf,fr
if not keyword_set(frame) then frame = [0L,nf-1L]
;create an array ls[*] that shows particle i is large (ls[i]=1) or small (ls[i]=0) ball here

;framepoints,xyltid[ncol-1,*],np,pt
;for i=0L,np-1L do begin
;	xyltid[ncol-1,pt[i]:pt[i+1]-1]=i
;endfor
;ls=fltarr(np)
;print,'number of particle = ',np
;for i=0L,np-1L do begin
;	ls[i]=0
;	if mean(xyltid[colradius,pt[i]:pt[i+1]-1]) gt critical_radius then ls[i]=1
;endfor

loadct,colortable  ; 13
tvlct,red,green,blue,/get;get the color table vector for output 

print, "number of frame= ",nf
for k=frame[0],frame[1] do begin

	npt=fr[k+1]-fr[k]	
	image=bytarr(w,h)
	for ipt=0L, npt-1L do begin
		; find the color value of each particle 
		lindemann=xyltid[2,fr[k]+ipt]
		if lindemann lt minl then value = lowvalue
		if lindemann ge minl and lindemann le maxl then value = FIX((lindemann-minl)/(maxl-minl)*(highvalue-lowvalue)+lowvalue)
		if lindemann gt maxl then value = highvalue
		; color the region in image with the color value 
		xc=xyltid[0,fr[k]+ipt]
		yc=xyltid[1,fr[k]+ipt]
    ;    	pid=xyltid[ncol-1,ti[fr[t]+ipt]]
       		radius=r_s
;		if ls[pid] eq 1 then radius=r_l        
		for x=round(xc-radius),round(xc+radius) do begin
			for y=round(yc-radius),round(yc+radius) do begin
				if (x-xc)^2+(y-yc)^2 le radius^2 then begin
					if x ge 0 and x lt w and y ge 0 and y lt h then image[x,y]=value
				endif 
			endfor
		endfor

	endfor
	time = long(xyltid[3,fr[k]])
  	id=number_to_string(time,6)
  	write_png,prename+id+".png",transpose(reverse(transpose(image))),red,green,blue
;  write_png,prename+id+".png",image,red,green,blue
	print, "t= ",k," finished"
endfor


;colorbar
colorbar=findgen(highvalue-lowvalue+1)+lowvalue 
for i=0,4 do colorbar=[[colorbar],[colorbar]]
write_png,prename+'colorbar.png',colorbar,red,green,blue


end
