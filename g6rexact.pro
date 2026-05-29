; input xydata of one frame
; author: LiWei       28/02/2020
function g6rexact,xydata,bin=bin,normalize=normalize,realpart=realpart
x = xydata[0,*]
y = xydata[1,*]
npts= n_elements(x)
    xmax = max(x)
    ymax = max(y)
maxbin = fix(max([xmax,ymax]))+1

if not keyword_set(bin) then begin
    bin = fix(maxbin/1000.)
endif

psi = psi6(xydata[0:1,*])

sx = SHIFT(x,1)
sy = SHIFT(y,1)
spsi = SHIFT(psi,1)
difx = x-sx
dify = y-sy
r = SQRT( difx^2 + dify^2 )   ; first shift
if not keyword_set(realpart) then  g6all = abs(conj(psi)*spsi) else  g6all = real_part(conj(psi)*spsi) 
;g6all = abs(conj(psi)*spsi)
;plot_hist,g6all
; binning of r and finding the indices of r that belong to the same bin:

g6naive = HISTOGRAM( r, min=0,max=maxbin, binsize=bin, $
                     reverse_indices=ri )
numbins = N_ELEMENTS(g6naive)
g6=dblarr(numbins)
countg6 = fltarr(numbins)

FOR j = 0, numbins-1 DO BEGIN
; sum up all the g6 that belong to the same bin:
  IF ri[j] NE ri[j+1] THEN BEGIN 
  g6[j] = TOTAL(g6all(ri(ri[j]:ri[j+1]-1))) 
  countg6[j] = countg6[j]+ ri[j+1]-ri[j]
  ENDIF ELSE BEGIN 
  g6[j]=0.d0
  ENDELSE
ENDFOR

;   now do the same for all the other pairings
FOR i = 1, npts-2 DO BEGIN
   IF (NOT KEYWORD_SET(quiet)) AND ((i mod 100) EQ 0) THEN PRINT,i
   sx = SHIFT(sx,1)
   sy = SHIFT(sy,1)
   spsi = SHIFT(spsi,1) 
   difx = x-sx
   dify = y-sy
   r = SQRT( difx^2 + dify^2 )
;    g6all = abs(conj(psi)*spsi)
if not keyword_set(realpart) then  g6all = abs(conj(psi)*spsi) else  g6all = real_part(conj(psi)*spsi)  
   g6naive = HISTOGRAM( r, min=0, max =maxbin, binsize=bin, $
                       reverse_indices=ri)
   g6add=dblarr(numbins)
   FOR j = 0, numbins-1 DO BEGIN
    IF ri[j] NE ri[j+1] THEN BEGIN
    g6add[j]=TOTAL(g6all(ri(ri[j]:ri[j+1]-1)))
    countg6[j] = countg6[j]+ ri[j+1]-ri[j]
    ENDIF ELSE BEGIN
    g6add[j]=0.
    ENDELSE
   ENDFOR
   g6=g6+g6add   
   
ENDFOR

; Deliberately cut off last point since it is undercounted.
; The extra bin is necessary for HISTOGRAM to correctly calculate
; the last *desired* bin.
nbins = N_ELEMENTS(g6) - 1
g6 = g6(0:nbins-1)
countg6=countg6[0:nbins-1]
r = (DINDGEN(nbins) + 0.5) * bin

p=where(countg6 eq 0)
countg6[p] = 1   ; to avoid arithmetic error

g6=double(g6)/countg6
;print,density
if keyword_set(normalize) then g6=g6/max(g6)
RETURN,TRANSPOSE([[r],[g6]])

end