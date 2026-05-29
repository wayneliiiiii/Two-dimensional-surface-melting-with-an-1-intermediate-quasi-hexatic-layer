;calculate GT and G6 which decay from 1 to 0
;range can be as large as diagonal lenth of field of view
;G6 GT have to be recalculated if using different binsize
; just output counts is not enough because there is sum of
; complex numbers in each bin.
function Hancorrframe,xy,nbin,binsize=binsize,G=G

n=n_elements(xy[0,*])
if not keyword_set( binsize ) then binsize=1
;if not keyword_set( G ) then Hanpvec6,xy,a,G ;calculate G of this frame
if not keyword_set( G ) then m=0 else m=n_elements(G[0,*])
psi=complexarr(1+m,n)
p=complexarr(1+m,n)
psi[0,*]=psi6(xy)
;g_G(r) of three G vectors should be the same
if keyword_set( G ) then for i=1,m do psi[i,*]=exp(complex(0,xy[0,*]*G[0,i-1]+xy[1,*]*G[1,i-1]))
res=complexarr(2+m,nbin+1)
res[0,*]=[0,findgen(nbin)+0.5*binsize]
res[1:m+1,0]=1
count=lonarr(nbin)

FOR i=0, n-1 do begin
  r=sqrt((xy[0,*]-xy[0,i])^2+(xy[1,*]-xy[1,i])^2)
  for ii=0,m do p[ii,*]=conj(psi[ii,i])*psi[ii,*]
  For j=0,n-1 do begin
   If r[j] ne 0 and r[j] lt nbin*binsize then begin
    mm=r[j]/binsize
    res[1:m+1,mm+1]=res[1:m+1,mm+1]+p[*,j]
    count[mm]=count[mm]+1
   Endif
  EndFor
ENDFOR

p=where(count ne 0)
for i=1,m+1 do res[i,p+1]=res[i,p+1]/count[p]
;for i=1,m+1 do res[i,1:nbin]=res[i,1:nbin]/count

count=[[n],count];first bin must be 1, its count is the total ptcl number
return,[[res],transpose(count)]
end
