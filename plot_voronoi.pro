;+
; NAME:
;	plot_voronoi
;
; PURPOSE:
;
; CATEGORY:
;
; CALLING SEQUENCE:
;
; INPUTS:
;
; OPTIONAL INPUTS:
;	
; KEYWORD PARAMETERS:
;
; OUTPUTS:
;
; OPTIONAL OUTPUTS:
;
; COMMON BLOCKS:
;
; SIDE EFFECTS:
;
; RESTRICTIONS:
;
; PROCEDURE:
;
; EXAMPLE:
;
; MODIFICATION HISTORY:
; 	Written by:	David G. Grier, The University of Chicago
;-

pro Hanplot_voronoi,points,$
	roi=roi,noedge=noedge,ndx=ndx, $
	defects=defects,colors=colors,fname=fname, $
	nolines=nolines, $
	image=image,_EXTRA = e

x = reform(points(0,*))
y = reform(points(1,*))

if not keyword_set( roi ) then roi = [min(x),max(x),min(y),max(y)]

dofunction = keyword_set( fname )
defects = keyword_set( defects )
docolors = keyword_set( colors )
if docolors or dofunction then defects=0
if dofunction then docolors=0

noedge = keyword_set( noedge )
drawlines = not keyword_set( nolines )

triangulate,x,y,t,conn=c

if keyword_set( image ) then $
	dgcont_image,image,/aspect,/nocont $
else begin
	pos = set_aspect( roi(1)-roi(0), roi(3)-roi(2) )
	plot,roi(0:1),roi(2:3), $
		/nodata,/device,/xsty,/ysty,/noerase,pos=pos,_EXTRA=e
	endelse

if keyword_set( ndx ) then begin
	if max(ndx) ge n_elements(x) or min(ndx) lt 0 then $
		message,"NDX wrong, stupid."
	good = ndx
	ngood = n_elements( ndx )
	endif $
else $
	good = where( x ge roi(0) and x le roi(1) and $
		y ge roi(2) and y le roi(3), ngood )

rect = roi([0,2,1,3])
for i = 0, ngood-1 do begin
	voronoi, x, y, good(i), c, xp, yp, rect
	if noedge then begin
		r = where( xp le roi(0) or xp ge roi(1) or yp le roi(2) or $
			yp ge roi(3), count )
		if count gt 0 then goto, endloop
		endif

	; Close the polygons before drawing anything
	xp = [xp,xp(0)]
	yp = [yp,yp(0)]

	if defects then begin
		nn = n_elements(xp)
		if nn ne 7 then $
			polyfill,xp,yp,color=nn-2,noclip=0 ; Yilong -2 to make colors better, polygen sides should >1, so nn-2>0
		endif
	if docolors then $
		polyfill,xp,yp,color=colors(i),noclip=0
	if dofunction then $
		polyfill,xp,yp,color=call_function(fname,xp,yp),noclip=0

	if drawlines then $
		plots,xp,yp,noclip=0; ,color=0
endloop:
	endfor
end
