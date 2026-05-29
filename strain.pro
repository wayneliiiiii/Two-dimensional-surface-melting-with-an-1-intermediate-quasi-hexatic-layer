;input a configuration of xy data, output strain 0: shear strain, 1: epsinon_xx, 2: epsinon_yy,  3: D2
;using least square method matrix form Ax=b with x = (A^T A)^(-1)*A^T*b
;if keyword alpha set ne 0, then output alpha with instead of strain with [alpha11,alpha12,alpha21,alpha22]
;if keyword crystaltype = 4 then all lattice are square lattice
;                       = 3 then all lattice are triangular lattice
;                       otherwise identify crystal type (mixed case)
;                       modified  5/8/2022
; if value abnormal, try to rotate some angle to calculate then rotate back, weired!
function  strain,xy,lattice,alpha=alpha,crystaltype=crystaltype

rescale = 15.7^2    ;   \mu m^2

stackStrain=fltarr(4);    to store all the output particle Strain value for analysis and parameter adjust 0: shear strain, 1: epsinon_xx, 2: epsinon_yy,  3: D2

;construct reference lattice
;triangle
rotation3  = [0.,!pi/3.,2.*!pi/3.,!pi,4.*!pi/3.,5.*!pi/3.]
dx3 = lattice*cos(rotation3)
dy3 = lattice*sin(rotation3)
;square
rotation4 = [0.,!pi/2.,!pi,3.*!pi/2.]
dx4 = lattice*cos(rotation4)
dy4 = lattice*sin(rotation4)

x=reform(xy[0,*])
y=reform(xy[1,*])
triangulate,x,y,tr,connectivity=list

npoint=n_elements(x)
type = fltarr(npoint)
if not keyword_set(crystaltype) then crystaltype = 0
if crystaltype eq 4 then type[*] =0 else if crystaltype eq 3 then type[*] = 2 else type = identi_tri_square(xy,lattice,crt=0.36)
dis=[0]
;nwk=fltarr(6,6*npoint)
;point=0


for j=0,npoint-1 do begin
    nbr=list[list[j]:list[j+1]-1]
    nbr=nbr(where(nbr ne j))
    dx=x(nbr)-x(j)
    dy=y(nbr)-y(j)
    dis=sqrt(dx^2+dy^2)
    w=where( dis lt lattice * 1.2,nn) 

    if nn gt 1 then begin

    dx = dx[w]
    dy = dy[w]
    dis = dis[w]
    angle=atan(dy,dx)
    angle=angle/!pi*180.
    angle=round(angle*100.)/100.
    p=where(angle lt 0.,np)
    if np gt 0. then angle[p]=angle[p]+360.
   
;    seq = sort(angle)
;    dx = dx[seq]
;    dy = dy[seq]
;    angle = angle[seq]

;print,angle
    angle0 = angle
         if (type[j] eq 2) or (type[j] eq 1) then begin
              dx1 = fltarr(6)   ;coordinates   
              dy1 = dx1
            for k = 0L,nn-1L do begin
              while (angle0[k] ge 60.) do angle0[k] = angle0[k]-60.               
            endfor
            theta = mean(angle0)
            angle = angle -theta
            theta = -1.*theta/180.*!pi
            dxr = dx*cos(theta)-dy*sin(theta)
            dyr = dx*sin(theta)+dy*cos(theta)            
            dx = dxr
            dy = dyr
            for i=0L, nn-1L do begin
               case 1 of 
                (angle[i] lt 30.) or (angle[i] ge 330.):  bondorder=0
                (angle[i] ge 30.) and (angle[i] lt 90.): bondorder=1
                (angle[i] ge 90.) and (angle[i] lt 150.): bondorder=2
                (angle[i] ge 150.) and (angle[i] lt 210.): bondorder=3
                (angle[i] ge 210.) and (angle[i] lt 270.): bondorder=4
                (angle[i] ge 270.) and (angle[i] lt 330.): bondorder=5
                endcase

                   dx1[bondorder] = dx[i]
                   dy1[bondorder] = dy[i] 
                   pmiss = where(dx1 eq 0.,countpmiss)
                   if countpmiss ge 1 then begin
                      dx1[pmiss] = dx3[pmiss]
                      dy1[pmiss] = dy3[pmiss]
                   endif
            
            endfor                                    

                 dx0 = dx3
                 dy0 = dy3
      
;                 if j ge 9000 and j le 9003 then plottest,[transpose(dx0),transpose(dy0)],10.,points1 = [transpose(dx),transpose(dy)] ,color=255    
         endif else begin
              dx1 = fltarr(4)   ;coordinates   
              dy1 = dx1
            for k = 0L,nn-1L do begin
              while (angle0[k] ge 90.) do angle0[k] = angle0[k]-90.               
            endfor
            theta = mean(angle0)
            angle = angle -theta
            theta = -1.*theta/180.*!pi
            dxr = dx*cos(theta)-dy*sin(theta)
            dyr = dx*sin(theta)+dy*cos(theta)            
            dx = dxr
            dy = dyr            

            for i=0L, nn-1L do begin
;              print,angle[i]
               case 1 of 
                (angle[i] lt 45.) or (angle[i] ge 315.):  bondorder=0
                (angle[i] ge 45.) and (angle[i] lt 135.): bondorder=1
                (angle[i] ge 135.) and (angle[i] lt 225.): bondorder=2
                (angle[i] ge 225.) and (angle[i] lt 315.): bondorder=3
               endcase
;               print,angle[i],bondorder
                   dx1[bondorder] = dx[i]
                   dy1[bondorder] = dy[i] 
                   pmiss = where(dx1 eq 0. and dy1 eq 0.,countpmiss)
 ;                  print,countpmiss
                   if countpmiss ge 1 then begin
                      dx1[pmiss] = dx4[pmiss]
                      dy1[pmiss] = dy4[pmiss]
                   endif
            
            endfor                                    

                 dx0 = dx4
                 dy0 = dy4  

         endelse
             if (type[j] eq 3) then begin
          stackStrain = [[stackStrain],[999,999,999,999]]
             endif else begin
                        dx = dx1
                        dy = dy1
;         if j ge 9000 and j le 9003 then plottest,[transpose(dx0),transpose(dy0)],10.,points1 = [transpose(dx),transpose(dy)] ,color=255
;         if j ge 1090 and j le 1093 then plottest,[transpose(dx0),transpose(dy0)],10.,points1 = [transpose(dx),transpose(dy)] ,color=255
;                        if type[j] eq 0 then nn = 4 else nn=6
;                        A =fltarr(nn,2)
;                        B = A
;                        A[*,0] = dx0[0:nn-1]
;                        A[*,1] = dy0[0:nn-1]
;                        B[*,0] = dx[0:nn-1]
;                        B[*,1] = dy[0:nn-1] 
;                        alpha = B##transpose(A)##invert(A##transpose(A))
;                        deform = B-(alpha##A)
;                        D2 = total(deform^2)
;                        print,D2
;                        alpha11 = alpha[0,0]
;                        alpha12 = alpha[1,0]
;                        alpha21 = alpha[0,1]
;                        alpha22 = alpha[1,1]
                            temp=total(dx0^2)*total(dy0^2)-(total(dx0*dy0))^2
                            alpha11=(total(dx*dx0)*total(dy0*dy0)-total(dx*dy0)*total(dx0*dy0))/temp
                            alpha12=(total(dx*dy0)*total(dx0*dx0)-total(dx*dx0)*total(dx0*dy0))/temp
                            alpha21=(total(dy*dx0)*total(dy0*dy0)-total(dy*dy0)*total(dx0*dy0))/temp
                            alpha22=(total(dy*dy0)*total(dx0*dx0)-total(dy*dx0)*total(dx0*dy0))/temp
                            D2=total((dx-(alpha11*dx0+alpha12*dy0))^2+(dy-(alpha21*dx0+alpha22*dy0))^2)                          
;                        PRINT,'|',alpha11,',',alpha12,',',alpha21,', ',alpha22,'|'
                        
                        Strain=[(alpha12+alpha21)/2.,alpha11 - 1.,alpha22 - 1.,D2/rescale]
                        stackStrain=[[stackStrain],[Strain]]
             endelse
                
    endif else begin     
      stackStrain = [[stackStrain],[999,999,999,999]]
    endelse
endfor

nel = n_elements(stackStrain[0,*])-1
stackStrain = stackStrain[*,1:nel]
;average
newstrain = stackStrain
for i=0,npoint-1 do begin
    nbr=list[list[i]:list[i+1]-1]
    nbr = nbr[where(nbr ne i)]
    p=where(stackstrain[0,nbr] lt 1.,np)
    if np ge 3 then  begin
      newstrain[0,i] = 0.5*(mean(stackStrain[0,nbr[p]])+stackStrain[0,i])
      newstrain[1,i] = 0.5*(mean(stackStrain[1,nbr[p]])+stackStrain[1,i])
      newstrain[2,i] = 0.5*(mean(stackStrain[2,nbr[p]])+stackStrain[2,i])
      newstrain[3,i] = 0.5*(mean(stackStrain[3,nbr[p]])+stackStrain[3,i])
    endif
    
endfor
return,newstrain
end