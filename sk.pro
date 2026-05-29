function sk,points,structure=structure,w=w,h=h,azi=azi
;+
; NAME:
;		sk
; PURPOSE:
;		Calculates the structure function of a two-dimensional
;		set of points averaged over angles.
; CATEGORY:
;		Image Processing
; CALLING SEQUENCE:
;		s = sk(points)
; INPUTS:
;		points:	(2,npoints) array of x and y coordinates of points.
; KEYWORD PARAMETERS:
;		structure: Returns the 2D structure function.
;		w,h: Width and height of the region over which sk calculates.
; OUTPUTS:
;		s:	2D structure function averaged over angles.
; RESTRICTIONS:
;		Can be slow
; PROCEDURE:
;		Uses FFT and AZIAVG.  Normalized so that Verlet's rule
;		applies.
; MODIFICATION HISTORY:
;		Written by David G. Grier, AT&T Bell Laboratories, 9/91
;		Added keywords w and h, DGG 12/92.
;		Fixed normalization bug, DGG 12/92.
;		Fixed major anisotropy bug, DGG 3/94
;-

on_error,2

if not keyword_set(structure) then begin
if keyword_set( w ) and keyword_set( h ) then $
	structure = points2image( points, w=w, h=h, /exact ) $
else $
	structure = points2image(points,/exact)
endif	
sz = size( structure )
nsts = float( sz(4) )
w = float( sz(1) )
h = float( sz(2) )
;density = total(structure)/n_elements(structure)
density = total(structure)/nsts
structure = structure - density
structure = fft( structure, -1 )		; and form power spectrum
structure = structure * conj( structure )
structure = float( structure )
;structure = shift( structure, w / 2, h / 2 )	; shift to place k=0 in center
structure = structure * nsts / density		; normalize for structure factor

if( w eq h ) then $
	dim = w $
else if( w gt h ) then begin			; Rescale for square k-space
	kx = [0.,0.,w/h,0.]			; pixels using the shorter 
	ky = [0.,1.,0.,0.]			; dimension to give the scale.
	dim = h
	endif $
else if (w lt h) then begin
	kx = [0.,0.,1,0.]
	ky = [0.,h/w,0.,0.]
	dim = w
	endif

if (w ne h) then $
	structure = poly_2d( structure, kx, ky, 1, dim, dim )

structure = shift(structure, dim/2, dim/2)	; shift to place k=0 in center

if keyword_set(azi) then return, aziavg( structure )	else 	return,structure	; average over angles

end
