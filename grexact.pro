;
; NAME:
;	grexact
;
; PURPOSE:
;	  Calculate azimuthally averaged pair correlation function
;	  for a set of points in the plane. This program can be used to
;       evaluate a single frame and is also called by summupgr.pro,
;       which calculates the correlation function from several frames. 
;
; CALLING SEQUENCE:
;	rg = grexact( xy_vector, [binwidth=binwidth, range=range, idens=idens,
;			 quiet=quiet] )
;
; INPUTS:
;	xy_vector: (2,npts) array of (x,y) coordinates.
;
; OPTIONAL INPUTS:
;    binwidth: the desired resolution for spatial bins.(default value:1)
;	  range: maximum radius over which to calculate correlations.(default
;              value: ~ half of the sampled height of the screen
;       idens: input density (e.g. the global density as averaged over many
;              frames by summupgr.pro). If not specified, the local density
;              in the (angle dependent) sampling area is used. When statistics
;              are good, both methods were seen to give the same result.
;
;	xlimits,ylimits: the vectors [xmin,xmax] and [ymin,ymax] defining the
;              the height and width of the total sampled area. When summupgr
;              calls grexact, it uses these values by considering all frames.
;              If you only want to analyze a single frame, don't bother to
;              specify these parameters.  
;
; KEYWORD PARAMETERS:
;       quiet: turn off superfluous messages
;
; OUTPUTS:
;	rg: (2,nbins) of (r,g) pairs
;
; OPTIONAL OUTPUTS:
;	density: output density of points
;
; COMMON BLOCKS:
;	None. 
;
; SIDE EFFECTS:
;       insomnia, blurred vision, vertigo, indigestion and reduction of libido
;       have occasionally been reported in conjunction with excessive use of
;       grexact.pro, but may be entirely unrelated.
;
; RESTRICTIONS:
;       none
;
; KNOWN BUGS:
;	  none. 
;
; PROCEDURE:
;       obvious for single frame.
;       for more than one frame: find appropriate tracking parameters,
;       then run getxy.pro to obtain combined list of features for all frames,
;       finally run summupgr.pro to create g(r)
;
; MODIFICATION HISTORY:
; Based on code by M.D. Carbajal-Tinoco, C.-H. Sow, and M.Mungan
; The University of Chicago, 1997-1998.
;
; D.G. Grier, The University of Chicago, 1998:
;    Rewritten using array manipulation instead of loops 
;    and an entirely new rescaling scheme to correct for edge effects.
; DGG and Pam Korda: 4/1/98: Fixed (?) normalization problem.(nope)
;	Added NPOINTS keyword. 
; added ability to specify density, PK 4.3.98
; added quiet keyword, PK 4.6.98
; DGG 4/9/98: replaced maxr in the program body with local variable _maxr, 
;	to eliminate incrementation of maxr when this program is called
;	multiple times. This corrected the normalization problem.
; added fix keyword, PK 4.10.98
; Feb. 2000: major revision (SHB), with correct assessment of angle-dependent
; sampling area. Density corrections (keyword fix) and the a posteriori 
; correction for edge effects are no longer necessary.

function grexact, xy_vector, $
	          binwidth=binwidth,range=range,idens=idens, $
                  xlimits=xlimits,ylimits=ylimits, quiet=quiet


!EXCEPT=2

IF NOT KEYWORD_SET(binwidth) THEN binwidth = 1.0D0
binwidth = DOUBLE(binwidth)     ; just to be sure

x = xy_vector(0,*)
y = xy_vector(1,*)

IF NOT KEYWORD_SET(xlimits) THEN BEGIN
    minx = MIN(x, max=maxx)
ENDIF ELSE BEGIN         $
        minx = xlimits[0] 
        maxx = xlimits[1]
ENDELSE

IF NOT KEYWORD_SET(ylimits) THEN BEGIN
        miny = MIN(y, max=maxy)
ENDIF ELSE BEGIN                       $
        miny = ylimits[0] 
        maxy = ylimits[1]
ENDELSE

x = x - minx
y = y - miny

epsilon = 0.001
width = DOUBLE(maxx - minx) + epsilon
height = DOUBLE(maxy - miny) + epsilon

npts = N_ELEMENTS(x)

; if density is not specified, then calculate it, using the 
; average number of points/screen.
; This could be calculated more accurately using loop_voronoi (1 percent?)

IF KEYWORD_SET(idens) THEN $
	density=DOUBLE(idens) $
ELSE $
	density=(DOUBLE(npts)-1)/(width*height)

IF KEYWORD_SET(range) THEN $
	_range = DOUBLE(range) + 0.5D0 * binwidth $
ELSE $
	_range = MIN([height,width])/2.D0 + 0.5D0 * binwidth
IF _range GE MIN([height,width]) THEN $
MESSAGE, 'RANGE is large enough that result may suffer from edge effects',/inf

; Calculate differences
;     Note: shifting first sets g(0) = 0
;     This might be done more efficiently in C using CALL_EXTERNAL

IF NOT KEYWORD_SET(quiet) THEN MESSAGE,'Calculating differences ...',/inf
sx = SHIFT(x,1)
sy = SHIFT(y,1)
difx = x-sx
dify = y-sy
r = SQRT( difx^2 + dify^2 )

;invA = 1.d0/((width-ABS(difx))*(height-ABS(dify)) ) ; 1/Area(r,theta)

;get number of particles probed for a separation vector (difx,dify)
invprobed = x*0.0
FOR j = 0, npts-1 DO BEGIN
 IF difx[j] ge 0.0 THEN BEGIN
   IF dify[j] ge 0.0 THEN $
     w=where((x le width-difx[j]) and (y le height-dify[j]),count) $
   ELSE $
     w=where((x le width-difx[j]) and (y gt ABS(dify[j])),count)
 ENDIF ELSE BEGIN
   IF dify[j] ge 0.0 THEN $
     w=where((x gt ABS(difx[j])) and (y le height-dify[j]),count) $
   ELSE $
     w=where((x gt ABS(difx[j])) and (y gt ABS(dify[j])),count)
 ENDELSE

if ((count lt 1)and (r[j] le _range)) then begin
print,'boundaries were not handled properly, modify code!'
stop
endif
found=double( max([count,1]) )
 invprobed[j]=1.d0/found


ENDFOR



; binning of r and finding the indices of r that belong to the same bin:

gnaive = HISTOGRAM( r, min=0, max=_range, binsize=binwidth, $
                     reverse_indices=ri )
numbins = N_ELEMENTS(gnaive)
g=dblarr(numbins)

; calculate g(r) for the first shift

FOR j = 0, numbins-1 DO BEGIN
; sum up all the 1/found that belong to the same bin:
  IF ri[j] NE ri[j+1] THEN g[j] = TOTAL(invprobed(ri(ri[j]:ri[j+1]-1))) ELSE $
  g[j]=0.d0
ENDFOR

;   now do the same for all the other pairings
FOR i = 1, npts-2 DO BEGIN
   IF (NOT KEYWORD_SET(quiet)) AND ((i mod 100) EQ 0) THEN PRINT,i
   sx = SHIFT(sx,1)
   sy = SHIFT(sy,1)
   difx = x-sx
   dify = y-sy
   r = SQRT( difx^2 + dify^2 )


   invprobed = x*0.0
   FOR j = 0, npts-1 DO BEGIN
    IF difx[j] ge 0.0 THEN BEGIN
      IF dify[j] ge 0.0 THEN $
        w=where((x le width-difx[j]) and (y le height-dify[j]),count) $
      ELSE $
        w=where((x le width-difx[j]) and (y gt ABS(dify[j])),count)
    ENDIF ELSE BEGIN
      IF dify[j] ge 0.0 THEN $
        w=where((x gt ABS(difx[j])) and (y le height-dify[j]),count) $
      ELSE $
        w=where((x gt ABS(difx[j])) and (y gt ABS(dify[j])),count)
    ENDELSE


if((count lt 1)and (r[j] le _range)) then begin
print,'boundaries were not handled properly, modify code!'
stop
endif
found=double( max([count,1]) )
 invprobed[j]=1.d0/found



   ENDFOR


   gnaive = HISTOGRAM( r, min=0, max=_range, binsize=binwidth, $
                       reverse_indices=ri)
   gadd=dblarr(numbins)
   FOR j = 0, numbins-1 DO BEGIN
    IF ri[j] NE ri[j+1] THEN gadd[j]=TOTAL(invprobed(ri(ri[j]:ri[j+1]-1))) $
    ELSE gadd[j]=0.
   ENDFOR
   g=g+gadd
ENDFOR

; Deliberately cut off last point since it is undercounted.
; The extra bin is necessary for HISTOGRAM to correctly calculate
; the last *desired* bin.
nbins = N_ELEMENTS(g) - 1
g = g(0:nbins-1)
r = (DINDGEN(nbins) + 0.5) * binwidth

g=double(g)/(2. * !dpi * r)/density /binwidth
;print,density
RETURN,TRANSPOSE([[r],[g]])
;print,TRANSPOSE([[r],[g]])
;write_gdf,TRANSPOSE([[r],[g]]),'/home/yilong/temp/data/sven/trygr.gdf'

END









