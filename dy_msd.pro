; inputfile: trkfile
; frame: the frames of your interested data. i.e. [100,300] 100th frame to 300th frame
; framerate: framerate
; unit: pixel/um
; mydts: dt for dy_msd
;maxtime: max_dt of real time

;modify:  divided by 2 according to the definition of cage-relative msd: (msdx+msdy)/2
;2025/7/11


pro dy_msd,inputfile,frame=frame,framerate=framerate,unit=unit,mydts=mydts,maxtime=maxtime,outfile=outfile
trk = read_gdf(inputfile)
if not keyword_set(frame) then begin
    frame = fltarr(2)
    frame[0] = min(trk[2,*],max = tmax)
    frame[1] = tmax
endif
if not keyword_set(framerate) then  framerate = 1.
if not keyword_set(unit) then  unit = 1.
if not keyword_set(maxtime) then  maxtime = (frame[1]-frame[0])/framerate
if not keyword_set(outfile) then begin
    outfile = 'msd.txt'
endif

if not keyword_set(mydts) then begin
; generate the time part  m      ition-- about 10 points per decade
  interval = round(1.15^findgen(100))
  interval = interval(uniq(interval))
  w = where( interval le round(maxtime*framerate), ndt )
  if ndt gt 0 then interval = interval(w) else message,'Invalid maximum dt!'
endif else begin
  interval = mydts
  ndt = n_elements(mydts)
endelse

ref = fltarr(4,ndt)

for i=0,ndt-1 do begin
    print,100*i/ndt,'% is done'
  
    dt=interval[i]  
    delta = getdrs(trk,dt)   ;  x  y  dx  dy  t  id
     msd =0.
     msdx=0.
     msdy=0.
     countmsd=0L  
    for j = frame[0],frame[1] do begin
   
        xydelta=delta[*,where(delta[4,*] eq j,np)]
        triangulate,xydelta[0,*],xydelta[1,*],tr,connectivity = list
        
        for k=0,np-1 do begin
          disp2x=0.
          disp2y=0.
          disp2=0.
          countdisp2 = 0L
          deltaxj = xydelta[2,k]
          deltayj = xydelta[3,k]
          
          if deltaxj le 100 then begin
            
              for m=list[k],list[k+1]-1 do begin ; neighbour list
    
                deltaxk = xydelta[2,list[m]]
                deltayk = xydelta[3,list[m]]
                
                  if deltaxk le 100 then begin
                      disp2x = disp2x + (deltaxk-deltaxj)^2
                      disp2y = disp2y + (deltayk - deltayj)^2
                      countdisp2 = countdisp2 + 1
                  endif    
  
              endfor
              
              endif
            if countdisp2 ge 1 then    begin
            msdx = msdx + disp2x/countdisp2
            msdy = msdy + disp2y/countdisp2
            msd = msdx+msdy
            countmsd=countmsd + 1
            endif
           
        endfor

    endfor
    msdx = msdx/countmsd/unit^2
    msdy = msdy/countmsd/unit^2
    msd = msd/countmsd/unit^2
    print,'msd:',msd
    ref[0,i]=interval[i]*1.0/framerate
    ref[1,i]=msd/2.
    ref[2,i]=msdx/2.
    ref[3,i]=msdy/2.
    
endfor

plot,ref[0,*],ref[3,*],psym=2,/xlog,/ylog

write_text,ref,outfile
  
  
end 