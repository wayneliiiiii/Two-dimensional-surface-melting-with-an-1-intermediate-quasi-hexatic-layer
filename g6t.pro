;calculate g6t from trk.gdf
;author: Liwei       2025/7/12

pro g6t,trk,outfile = outfile

;trk = read_gdf(trkfile)
tmax = max(trk[2,*],min=tmin)
maxtime = tmax-tmin

p6 = complexarr(n_elements(trk[0,*]))
trk = trk[*,sort(trk[2,*])]
framepoints,trk[2,*],nf,ft

for i=0L, nf-1L do begin
   xy = trk[0:1,ft[i]:ft[i+1]-1]
   p6[ft[i]:ft[i+1]-1]= psi6(xy)  
endfor



sor = sort(trk[3,*])  ; sort by id
trk = trk[*,sor]
p6 = p6[sor]

framepoints,trk[3,*],nid,tid

interval = round(1.15^findgen(100))
interval = interval(uniq(interval))
w = where( interval le maxtime, ndt )
if ndt gt 0 then interval = interval(w) else message,'Invalid maximum dt!'
delta_t = fltarr(ndt+1)
delta_t[1:ndt] = interval
delta_t[0] = 0.
interval = delta_t
ndt =ndt+1
g6t = fltarr(2,ndt)
g6t[0,*] = interval
res = complexarr(ndt)
count = fltarr(ndt)

for i=0L, nid-1L do begin
   trki = trk[*,tid[i]:tid[i+1]-1]
   p6i = p6[tid[i]:tid[i+1]-1]
   ti_min = min(trki[2,*],pmin)
   p6i0 = conj(p6i[pmin])
   for j = 0L, ndt-1L do begin
       pj = where(trki[2,*] - ti_min eq interval[j], np)
       if np eq 1 then begin
          res[j] = res[j] + p6i0*p6i[pj]
          count[j] += 1
       endif
   endfor  
endfor

g6t[1,*]= abs(res/count)
g6t[1,*] = g6t[1,*]/g6t[1,0]   ; normalize
if not keyword_set(outfile) then outfile = 'g6t.txt'

write_text,g6t,outfile
m=plot(g6t[0,*],g6t[1,*])

end