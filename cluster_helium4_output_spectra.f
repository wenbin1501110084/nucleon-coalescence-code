      program cluster
c       ---------------------------------------------------------------
c       cluster production from coalescence of nucleons
c       Modified exclusively for Helium-4 (p+p+n+n) based on original code.
c       ---------------------------------------------------------------
       implicit double precision (a-h,o-z)
        implicit integer*4 (i-n)
        CHARACTER*200 NAME1

       double precision  mpi,mn,mnb,mp,mpb,ml,mlb,mr,
     * md,mdb,mt,mtb,mh,mhb,mhe4,mhe4b,mht,mhtb,mhh,mhhb,
     * npt,nbpt,lpt,lbpt,nv2,nbv2,lv2,lbv2,
     * m_avg,mu1,mu2,mu3,mass1,mass2,mass3,mass4,
     * m12,m123,mtot
    
        parameter (ndimp=3000,ndim=50000)
        dimension ppix(ndimp),ppiy(ndimp),ppiz(ndimp),
     * xpi(ndimp),ypi(ndimp),zpi(ndimp),tpi(ndimp),
     * pnx(ndim),pny(ndim),pnz(ndim),
     * xn(ndim),yn(ndim),zn(ndim),tn(ndim),
     * pnbx(ndim),pnby(ndim),pnbz(ndim),
     * xnb(ndim),ynb(ndim),znb(ndim),tnb(ndim),
     * ppx(ndim),ppy(ndim),ppz(ndim),
     * xp(ndim),yp(ndim),zp(ndim),tp(ndim),
     * ppbx(ndim),ppby(ndim),ppbz(ndim),
     * xpb(ndim),ypb(ndim),zpb(ndim),tpb(ndim),
     * plx(ndim),ply(ndim),plz(ndim),
     * xl(ndim),yl(ndim),zl(ndim),tl(ndim),
     * plbx(ndim),plby(ndim),plbz(ndim),
     * xlb(ndim),ylb(ndim),zlb(ndim),tlb(ndim),
     * dpx(ndimp),dpy(ndimp),dpz(ndimp), 
     * dbpx(ndimp),dbpy(ndimp),dbpz(ndimp),  
     * tpx(ndimp),tpy(ndimp),tpz(ndimp),     
     * tbpx(ndimp),tbpy(ndimp),tbpz(ndimp),
     * hpx(ndimp),hpy(ndimp),hpz(ndimp),
     * hbpx(ndimp),hbpy(ndimp),hbpz(ndimp)
     
        parameter (nbin=31)
       dimension ptbin(nbin),pipt(nbin),npt(nbin),nbpt(nbin),ppt(nbin),
     * pbpt(nbin),lpt(nbin),lbpt(nbin),piv2(nbin),nv2(nbin),
     * nbv2(nbin),pv2(nbin),pbv2(nbin),lv2(nbin),lbv2(nbin),
     * rpt(nbin),dpt(nbin),dbpt(nbin),tpt(nbin),tbpt(nbin),
     * hpt(nbin),hbpt(nbin),htpt(nbin),htbpt(nbin),
     * hhpt(nbin),hhbpt(nbin),rv2(nbin),dv2(nbin),dbv2(nbin),
     * tv2(nbin),tbv2(nbin),hv2(nbin),hbv2(nbin),htv2(nbin),
     * htbv2(nbin),hhv2(nbin),hhbv2(nbin),dndyneg(15),
     * anti_four_p(nbin-1),four_p(nbin-1),dndypos(15),
     * p_spectra(nbin-1),antip_spectra(nbin-1),dndyantip(15),
     * dndyp(15)

       Common/const/hbc2,cut
       
       parameter (ndisk=1) 
        open (unit=88, file='input.txt', status='unknown')
        READ(88,*) nevent
        READ(88,*) nmix
        READ(88,*) rd
        READ(88,*) rt
        READ(88,*) rh
        
        open (unit=200,file="he4_spectra.txt",status="unknown")  
        open (unit=201,file="he4_dndy.txt",status="unknown")  

        call GETARG(1,NAME1)
        open (unit=100,file=NAME1,status="unknown")

        cut=10.0d0

        bin =0.2
       mpi=0.14
       mn=0.94
       mnb=0.94
       mp=0.938
       mpb=0.938
       ml=1.116
       mlb=1.116
       mr=0.77
       md=2.*mp
       mdb=md
        mt=3.*mp
        mtb=mt
        mh=3.*mp
        mhb=mh
        mhe4=4.*mp

c      --m(4He)=4.002603254653(48) u,taken from prl.131.093201---
        mhe4=3.727379d0
        mhe4b=mhe4

        mht=mt+ml-mn
        mhtb=mht
        mhh=mh+ml-mn
        mhhb=mhh
       hbc=0.197
       hbc2=hbc*hbc
       gr=3./4.
       gd=3./4.
       gdb=3./4.
       gt=1./4.
        gtb=1./4.
        gh=1./16.
        ghb=1./16.
        ght=1./4.
        ghtb=1./4.
        ghh=1./4.
        ghhb=1./4.
       sigmar=1.

c       --- omega and sigma,here we use mn due to m1=m2=mp=mn=m3=m4 ---
        omegah = 9.0d0/8.0d0/(mn*rh**2)

        sigmah1=1.0d0/sqrt(2.0d0*(1.0d0/mp+1.0d0/mp)**(-1.0d0)
     * *omegah)

        sigmah2=1.0d0/sqrt(1.5d0*(1.0d0/(mp+mp)+1.0d0/mn)**(-1.0d0)
     * *omegah)

        sigmah3=1.0d0/sqrt((4.0d0/3.0d0)*(1.0d0/(mp+mp+mn)+1.0d0/mn)
     * **(-1.0d0)*omegah)

       rn=0.
       dn=0.
       dbn=0.
       trn=0.
       tbn=0.
       hn=0.
       hbn=0.
       htn=0.
       htbn=0.
       hhn=0.
       hhbn=0.
       do i=1,nbin
        ptbin(i)=(i-1.0)*bin
       pipt(i)=0.
       piv2(i)=0.
        npt(i)=0.
       nbpt(i)=0.
       ppt(i)=0.
       pbpt(i)=0.
       lpt(i)=0.
       lbpt(i)=0.
       nv2(i)=0.
       nbv2(i)=0.
       pv2(i)=0.
       pbv2(i)=0.
       lv2(i)=0.
       lbv2(i)=0.
       rpt(i)=0.
        dpt(i)=0.
       dbpt(i)=0.
       tpt(i)=0.
       tbpt(i)=0.
       hpt(i)=0.
       hbpt(i)=0.
       htpt(i)=0.
        htbpt(i)=0.
        hhpt(i)=0.
       hhbpt(i)=0.
       rv2(i)=0.
       dv2(i)=0.
       dbv2(i)=0.
       tv2(i)=0.
       tbv2(i)=0.
       hv2(i)=0.
        hbv2(i)=0.
        htv2(i)=0.
       htbv2(i)=0.
       hhv2(i)=0.
       hhbv2(i)=0.
       enddo
       
       do i=1,nbin-1
         four_p(i)=0.0
         anti_four_p(i)=0.0
         p_spectra(i)=0.0
         antip_spectra(i)=0.0
       enddo

       do j =1,15
          dndypos(j)=0.0
          dndyneg(j)=0.0
          dndyantip(j)=0.0
          dndyp(j)=0.0
      enddo

        npis=0
        nns=0
        nnbs=0
        nps=0
        npbs=0
        nls=0
        nlbs=0
                               
       do idisk=31,30+ndisk                       
        iread=nevent/nmix                         
       do ie=1,iread
       nn=0
       nnb=0
       np=0
       npb=0
       nl=0
       nlb=0
        do i=1,nmix                         
        read (100,*) nparticle
        do j=1,nparticle                          
           read (100,*) nid,mid,xm,px,py,pz,t,x,y,z
!           if(nid.ne.0) then
            e=sqrt(px**2+py**2+pz**2+xm**2)
            yy=0.5*dlog((e+pz)/(e-pz))

c           ---here we just read the particle from urqmd output---
              if (abs(yy).le. 3.0d0) then
                 if (nid.eq. 2112) then 
                    nn=nn+1
                    pnx(nn)=px
                    pny(nn)=py
                    pnz(nn)=pz
                    xn(nn)=x
                    yn(nn)=y
                    zn(nn)=z
                    tn(nn)=t
                 endif
                 if (nid.eq. -2112) then
                    nnb=nnb+1
                    pnbx(nnb)=px
                    pnby(nnb)=py
                    pnbz(nnb)=pz
                    xnb(nnb)=x
                    ynb(nnb)=y
                    znb(nnb)=z
                    tnb(nnb)=t
                 endif
              

              if (nid.eq. 2212) then
                 np=np+1
                 ppx(np)=px
                 ppy(np)=py
                 ppz(np)=pz
                 xp(np)=x
                 yp(np)=y
                 zp(np)=z
                 tp(np)=t
                 ptpp=sqrt(px**2+py**2)             
                 epp=sqrt(ptpp**2+pz**2+mp**2)
                 ypp=0.5*dlog((epp+pz)/(epp-pz))
                 do mm=0,8
                    yu=mm*1.0-3.5
                    yd=yu-1.0
                    if(ypp.gt.yd.and.ypp.le.yu)then
                       dndyp(mm+1)=dndyp(mm+1)+1.0
                    endif
                 enddo
c  ----here y gap=1,so i skip some extra division (deltay=1) ---
                 if (abs(ypp).le. 0.50) then
                    do m=1,nbin-1
                       if (ptpp.gt.ptbin(m).and.ptpp.le.ptbin(m+1)) then
                          p_spectra(m)=p_spectra(m)+1.0
                       endif                                               
                    enddo
                 endif                    
              endif

              if (nid.eq. -2212) then
                 npb=npb+1
                 ppbx(npb)=px
                 ppby(npb)=py
                 ppbz(npb)=pz
                 xpb(npb)=x
                 ypb(npb)=y
                 zpb(npb)=z
                 tpb(npb)=t     
                 ptpp=sqrt(px**2+py**2)             
                 epp=sqrt(ptpp**2+pz**2+mp**2)
                 ypp=0.5*dlog((epp+pz)/(epp-pz))
                 do mm=0,8
                    yu=mm*1.0-3.5
                    yd=yu-1.0
                    if(ypp.gt.yd.and.ypp.le.yu)then
                       dndyantip(mm+1)=dndyantip(mm+1)+1.0
                    endif
                 enddo
                 if (abs(ypp).le. 0.50) then
                    do m=1,nbin-1
                       if (ptpp.gt.ptbin(m).and.ptpp.le.ptbin(m+1)) then
                          antip_spectra(m)=antip_spectra(m)+1.0
                       endif                                                         
                    enddo
                 endif
              endif
           endif  
!           else
!              nparticle=nparticle+1
!           endif
        enddo                  
        enddo                          

        nns=nns+nn
        nnbs=nnbs+nnb
        nps=nps+np
        npbs=npbs+npb

c       ------------------------
c       Helium-4 production   
c       ------------------------
        if (np.ge.2 .and. nn.ge.2) then
        call cluster4(gh,ndim,sigmah1,sigmah2,sigmah3,np,ppx,ppy,ppz,
     * mp,tp,xp,yp,zp,nn,pnx,pny,pnz,mn,tn,xn,yn,zn,
     * mhe4,nbin,bin,ptbin,four_p,dndypos)          
        endif

c       -------------------------           
c       anti-Helium-4 production (pbar + pbar + nbar + nbar)
c       ------------------------
        if (npb.ge.2 .and. nnb.ge.2) then       
        call cluster4(gh,ndim,sigmah1,sigmah2,sigmah3,npb,
     * ppbx,ppby,ppbz,mpb,tpb,xpb,ypb,zpb,nnb,pnbx,pnby,pnbz,
     * mnb,tnb,xnb,ynb,znb,mhe4b,nbin,bin,ptbin,anti_four_p,dndyneg)   
        endif

       enddo                          
       enddo                          

        write(200,*)"#pT, dN/dpTdy of p, anti-p, He4, anti-He4"
        do i=1,nbin-1
c      ---- here bin=0.2,if you change the bin,remember to
c       * change here too----
        write(200,*)i*0.2-0.1, p_spectra(i)/(nevent*1.0*bin),
     * antip_spectra(i)/(nevent*1.0*bin),
     * four_p(i)/(nevent*nmix*nmix*nmix*1.0*bin),
     * anti_four_p(i)/(nevent*nmix*nmix*nmix*1.0*bin)
        enddo
        
        write(201,*)"#y, dN/dy of p, anti-p, He4, anti-He4"
!        do j=0,12
!           write(201,*)(j*1.0)*0.6-3.60, dndyp(j+1)/(nevent*1.0),
!     * dndyantip(j+1)/(nevent*1.0), 
!     * dndypos(j+1)/(nevent*nmix*nmix*nmix*1.0),
!     * dndyneg(j+1)/(nevent*nmix*nmix*nmix*1.0)
!        enddo

        do j=0,8
           write(201,*) (j*1.0)-4.0, dndyp(j+1)/(nevent*1.0),
     * dndyantip(j+1)/(nevent*1.0),
     * dndypos(j+1)/(nevent*nmix*nmix*nmix*1.0),
     * dndyneg(j+1)/(nevent*nmix*nmix*nmix*1.0)
        enddo 
       end

       subroutine cluster4(g,ndim,s1,s2,s3,np,ppx,ppy,ppz,mp,tp,
     * xp,yp,zp,nn,pnx,pny,pnz,mn,tn,xn,yn,zn,mhe4,nbin,bin,ptbin,
     * pt,dndy)            
c       -----------------------------------------------------------
c       evaluate four-body coalescence (He4) using true K-type Jacobi
c       Strictly rigorously handles arbitrary constituent masses
c       -----------------------------------------------------------
        implicit double precision (a-h,o-z)
        implicit integer*4 (i-n)
       double precision mp,mn,mhe4,mass1,mass2,mass3,mass4,m12,m123,mtot 
       dimension ppx(ndim),ppy(ndim),ppz(ndim),tp(ndim),xp(ndim),
     * yp(ndim),zp(ndim),pnx(ndim),pny(ndim),pnz(ndim),
     * tn(ndim),xn(ndim),yn(ndim),zn(ndim),ptbin(nbin),
     * pt(nbin-1),dndy(15)                   
       Common/const/hbc2,cut


       s12=s1*s1
       s22=s2*s2
       s32=s3*s3

       mass1 = mp 
       mass2 = mp 
       mass3 = mn 
       mass4 = mn 
       m12 = mass1 + mass2
       m123 = m12 + mass3
       mtot = m123 + mass4

       do i=1,np-1
       e1=sqrt(ppx(i)**2+ppy(i)**2+ppz(i)**2+mass1**2)   



        do j=i+1,np   
        e2=sqrt(ppx(j)**2+ppy(j)**2+ppz(j)**2+mass2**2)


c       --Now we compare sqrt--       
c       -- 1st Pre-cut: Proton i and Proton j --
        tmax12 = max(tp(i), tp(j))
        xc1_12 = xp(i) + (ppx(i)/e1) * (tmax12 - tp(i))
        yc1_12 = yp(i) + (ppy(i)/e1) * (tmax12 - tp(i))
        zc1_12 = zp(i) + (ppz(i)/e1) * (tmax12 - tp(i))
        xc2_12 = xp(j) + (ppx(j)/e2) * (tmax12 - tp(j))
        yc2_12 = yp(j) + (ppy(j)/e2) * (tmax12 - tp(j))
        zc2_12 = zp(j) + (ppz(j)/e2) * (tmax12 - tp(j))
        
        dx1=sqrt((xc1_12-xc2_12)**2+(yc1_12-yc2_12)**2
     * +(zc1_12-zc2_12)**2)*sqrt(1/2.0d0)
     
        if (dx1.lt.cut*s1) then   
        dp1=sqrt(((mass2*ppx(i)-mass1*ppx(j))**2
     * +(mass2*ppy(i)-mass1*ppy(j))**2
     * +(mass2*ppz(i)-mass1*ppz(j))**2)/m12**2/hbc2)*sqrt(2.0d0)
        if (dp1.lt.cut/s1) then                   

        do k=1,nn-1
        e3=sqrt(pnx(k)**2+pny(k)**2+pnz(k)**2+mass3**2)
        
c       -- 2nd Pre-cut: CM of (Proton 1+2) and Neutron k --
        tmax123 = max(tmax12, tn(k))
        xc1_123 = xp(i) + (ppx(i)/e1) * (tmax123 - tp(i))
        yc1_123 = yp(i) + (ppy(i)/e1) * (tmax123 - tp(i))
        zc1_123 = zp(i) + (ppz(i)/e1) * (tmax123 - tp(i))
        xc2_123 = xp(j) + (ppx(j)/e2) * (tmax123 - tp(j))
        yc2_123 = yp(j) + (ppy(j)/e2) * (tmax123 - tp(j))
        zc2_123 = zp(j) + (ppz(j)/e2) * (tmax123 - tp(j))
        xc3_123 = xn(k) + (pnx(k)/e3) * (tmax123 - tn(k))
        yc3_123 = yn(k) + (pny(k)/e3) * (tmax123 - tn(k))
        zc3_123 = zn(k) + (pnz(k)/e3) * (tmax123 - tn(k))
        
        dx2=sqrt(((mass1*xc1_123+mass2*xc2_123)/m12-xc3_123)**2
     * +((mass1*yc1_123+mass2*yc2_123)/m12-yc3_123)**2
     * +((mass1*zc1_123+mass2*zc2_123)/m12-zc3_123)**2)
     * *sqrt(2.0d0/3.0d0)
     
        if (dx2.lt.cut*s2) then 
        dp2=sqrt(((mass3*(ppx(i)+ppx(j))-m12*pnx(k))**2
     * +(mass3*(ppy(i)+ppy(j))-m12*pny(k))**2
     * +(mass3*(ppz(i)+ppz(j))-m12*pnz(k))**2)/m123**2
     * /hbc2)*sqrt(3.0d0/2.0d0)
        if (dp2.lt.cut/s2) then

        do l=k+1,nn
        e4=sqrt(pnx(l)**2+pny(l)**2+pnz(l)**2+mass4**2)
        
c       -- 3rd Pre-cut: CM of (p+p+n) and Neutron l --
        tmax1234 = max(tmax123, tn(l))
        xc1_all = xp(i) + (ppx(i)/e1) * (tmax1234 - tp(i))
        yc1_all = yp(i) + (ppy(i)/e1) * (tmax1234 - tp(i))
        zc1_all = zp(i) + (ppz(i)/e1) * (tmax1234 - tp(i))
        xc2_all = xp(j) + (ppx(j)/e2) * (tmax1234 - tp(j))
        yc2_all = yp(j) + (ppy(j)/e2) * (tmax1234 - tp(j))
        zc2_all = zp(j) + (ppz(j)/e2) * (tmax1234 - tp(j))
        xc3_all = xn(k) + (pnx(k)/e3) * (tmax1234 - tn(k))
        yc3_all = yn(k) + (pny(k)/e3) * (tmax1234 - tn(k))
        zc3_all = zn(k) + (pnz(k)/e3) * (tmax1234 - tn(k))
        xc4_all = xn(l) + (pnx(l)/e4) * (tmax1234 - tn(l))
        yc4_all = yn(l) + (pny(l)/e4) * (tmax1234 - tn(l))
        zc4_all = zn(l) + (pnz(l)/e4) * (tmax1234 - tn(l))

        dx3=sqrt((((mass1*xc1_all+mass2*xc2_all+mass3*xc3_all)/m123
     * -xc4_all)**2 +((mass1*yc1_all+mass2*yc2_all+mass3*yc3_all)/m123
     * -yc4_all)**2 +((mass1*zc1_all+mass2*zc2_all+mass3*zc3_all)/m123
     * -zc4_all)**2))*sqrt(3.0d0/4.0d0)

        if (dx3.lt.cut*s3) then 
        dp3=sqrt(((mass4*(ppx(i)+ppx(j)+pnx(k))-m123*pnx(l))**2
     * +(mass4*(ppy(i)+ppy(j)+pny(k))-m123*pny(l))**2
     * +(mass4*(ppz(i)+ppz(j)+pnz(k))-m123*pnz(l))**2)/mtot**2
     * /hbc2)*sqrt(4.0d0/3.0d0)
        if (dp3.lt.cut/s3) then

       call wigner4(g,s12,s22,s32,e1,ppx(i),ppy(i),ppz(i),mass1,tp(i),
     * xp(i),yp(i),zp(i),e2,ppx(j),ppy(j),ppz(j),mass2,
     * tp(j),xp(j),yp(j),zp(j),e3,pnx(k),pny(k),pnz(k),
     * mass3,tn(k),xn(k),yn(k),zn(k),e4,pnx(l),pny(l),
     * pnz(l),mass4,tn(l),xn(l),yn(l),zn(l),w,px,py,pz)

c      ----- 4 in here is identical particles modified-----
       w = w * 4.0d0

       t=sqrt(px**2+py**2)             
       e=sqrt(t**2+pz**2+mhe4**2)
       y=0.5*dlog((e+pz)/(e-pz))
       do mm=0,8
          yu=mm*1.0-3.5
          yd=yu-1.0
c      -----here is no pt window,dndy output is full pt------
          if(y.gt.yd.and.y.le.yu)then
             dndy(mm+1)=dndy(mm+1)+w/1.0
          else
          endif
       enddo
c      -----here is -0.5<y<0.5 window,pt spectra is mid rapidity,
c       * 1.0 here is rapidity gap,the pt gap(bin) is left in write output
c       * file process,maybe not a good idea,but both ways are right----

       if (abs(y).le. 0.50) then
          do m=1,nbin-1
             if (t.gt.(ptbin(m)).and.t.le.(ptbin(m+1))) then   
                pt(m)=pt(m)+w/1.0
             endif                                                         
          enddo
       endif         
       
        endif 
        endif 
        enddo

        endif 
        endif 
        enddo

        endif 
        endif 
       enddo
       enddo
       return 
       end

       subroutine wigner4(g,sigma12,sigma22,sigma32,e1,p1x,p1y,p1z,m1,
     * t1,x1,y1,z1,e2,p2x,p2y,p2z,m2,t2,x2,y2,z2,
     * e3,p3x,p3y,p3z,m3,t3,x3,y3,z3,e4,p4x,p4y,
     * p4z,m4,t4,x4,y4,z4,w,px,py,pz)
c       ----------------------------------
c       evaluate four-body wigner function (True Universal K-type)
c       ----------------------------------
        implicit double precision (a-h,o-z)
        implicit integer*4 (i-n)
       double precision m1,m2,m3,m4,m12,m123,mtot,
     * ky1x,ky1y,ky1z,ky2x,ky2y,ky2z,ky3x,ky3y,ky3z,k_sq
       Common/const/hbc2,cut

       m12 = m1 + m2
       m123 = m12 + m3
       mtot = m123 + m4

       betax=(p1x+p2x+p3x+p4x)/(e1+e2+e3+e4)  
       betay=(p1y+p2y+p3y+p4y)/(e1+e2+e3+e4)
       betaz=(p1z+p2z+p3z+p4z)/(e1+e2+e3+e4) 
       
       call lorentzboost(betax,betay,betaz,t1,x1,y1,z1,t1p,x1p,y1p,z1p)   
       call lorentzboost(betax,betay,betaz,e1,p1x,p1y,p1z,
     * e1p,p1xp,p1yp,p1zp)
       call lorentzboost(betax,betay,betaz,t2,x2,y2,z2,t2p,x2p,y2p,z2p)
       call lorentzboost(betax,betay,betaz,e2,p2x,p2y,p2z,
     * e2p,p2xp,p2yp,p2zp)
       call lorentzboost(betax,betay,betaz,t3,x3,y3,z3,t3p,x3p,y3p,z3p)   
       call lorentzboost(betax,betay,betaz,e3,p3x,p3y,p3z,
     * e3p,p3xp,p3yp,p3zp)       
       call lorentzboost(betax,betay,betaz,t4,x4,y4,z4,t4p,x4p,y4p,z4p)   
       call lorentzboost(betax,betay,betaz,e4,p4x,p4y,p4z,
     * e4p,p4xp,p4yp,p4zp) 

       tm = dmax1(t1p, t2p, t3p, t4p)
       if (tm.gt.t1p) then
          x1p=x1p+(tm-t1p)*p1xp/e1p
          y1p=y1p+(tm-t1p)*p1yp/e1p
          z1p=z1p+(tm-t1p)*p1zp/e1p
       endif
       if (tm.gt.t2p) then
          x2p=x2p+(tm-t2p)*p2xp/e2p
          y2p=y2p+(tm-t2p)*p2yp/e2p
          z2p=z2p+(tm-t2p)*p2zp/e2p
       endif
       if (tm.gt.t3p) then
          x3p=x3p+(tm-t3p)*p3xp/e3p
          y3p=y3p+(tm-t3p)*p3yp/e3p
          z3p=z3p+(tm-t3p)*p3zp/e3p
       endif
       if (tm.gt.t4p) then
          x4p=x4p+(tm-t4p)*p4xp/e4p
          y4p=y4p+(tm-t4p)*p4yp/e4p
          z4p=z4p+(tm-t4p)*p4zp/e4p
       endif

c      -- Now we add the coefficient in this step --
c      scaled y1 coordinate square
       ry1x = (x1p - x2p)**2*(1.0d0/2.0d0)
       ry1y = (y1p - y2p)**2*(1.0d0/2.0d0)
       ry1z = (z1p - z2p)**2*(1.0d0/2.0d0)
       ky1x = ((m2*p1xp - m1*p2xp)/m12)**2*(2.0d0)
       ky1y = ((m2*p1yp - m1*p2yp)/m12)**2*(2.0d0)
       ky1z = ((m2*p1zp - m1*p2zp)/m12)**2*(2.0d0)

c      scaled y2 coordinate square
       ry2x = ((m1*x1p+m2*x2p)/m12 - x3p)**2*(2.0d0/3.0d0)
       ry2y = ((m1*y1p+m2*y2p)/m12 - y3p)**2*(2.0d0/3.0d0)
       ry2z = ((m1*z1p+m2*z2p)/m12 - z3p)**2*(2.0d0/3.0d0)
       ky2x = ((m3*(p1xp+p2xp) - m12*p3xp)/m123)**2*(3.0d0/2.0d0)
       ky2y = ((m3*(p1yp+p2yp) - m12*p3yp)/m123)**2*(3.0d0/2.0d0)
       ky2z = ((m3*(p1zp+p2zp) - m12*p3zp)/m123)**2*(3.0d0/2.0d0)

c      scaled y3 coordinate square
       ry3x = ((m1*x1p+m2*x2p+m3*x3p)/m123 - x4p)**2*(3.0d0/4.0d0)
       ry3y = ((m1*y1p+m2*y2p+m3*y3p)/m123 - y4p)**2*(3.0d0/4.0d0)
       ry3z = ((m1*z1p+m2*z2p+m3*z3p)/m123 - z4p)**2*(3.0d0/4.0d0)
       ky3x = ((m4*(p1xp+p2xp+p3xp) - m123*p4xp)/mtot)**2*(4.0d0/3.0d0)
       ky3y = ((m4*(p1yp+p2yp+p3yp) - m123*p4yp)/mtot)**2*(4.0d0/3.0d0)
       ky3z = ((m4*(p1zp+p2zp+p3zp) - m123*p4zp)/mtot)**2*(4.0d0/3.0d0)

       y_sq = (ry1x+ry1y+ry1z)/sigma12 
     * + (ry2x+ry2y+ry2z)/sigma22
     * + (ry3x+ry3y+ry3z)/sigma32
       
       k_sq = (ky1x+ky1y+ky1z)*sigma12/hbc2 
     * + (ky2x+ky2y+ky2z)*sigma22/hbc2 
     * + (ky3x+ky3y+ky3z)*sigma32/hbc2

       w = g * 512.0d0 * exp(-y_sq) * exp(-k_sq)  

       px=p1x+p2x+p3x+p4x
       py=p1y+p2y+p3y+p4y
       pz=p1z+p2z+p3z+p4z
       return
       end

       subroutine lorentzboost(betax,betay,betaz,t,x,y,z,tp,xp,yp,zp)
c       -------------------------
c       lorentz transformation
c       -------------------------
        implicit double precision (a-h,o-z) 
            implicit integer*4 (i-n)
       tp=t
       xp=x
       yp=y
       zp=z
       beta2 = betax**2+betay**2+betaz**2
       if (beta2.gt.1.0e-5) then 
       gamma = 1./sqrt(1.-beta2)
       xlam00= gamma
       xlam01 = -gamma*betax
       xlam02 = -gamma*betay
       xlam03 = -gamma*betaz
       xlam10 = xlam01
       xlam11 = 1.+(gamma-1.)*betax**2/beta2
       xlam12 = (gamma-1.)*betax*betay/beta2
       xlam13 = (gamma-1.)*betax*betaz/beta2
       xlam20 = xlam02
       xlam21 = xlam12
       xlam22 = 1.+(gamma-1.)*betay**2/beta2
       xlam23 = (gamma-1.)*betay*betaz/beta2
       xlam30 = xlam03
       xlam31 = xlam13
       xlam32 = xlam23
       xlam33 = 1.+(gamma-1.)*betaz**2/beta2
       tp = t*xlam00+x*xlam01+y*xlam02+z*xlam03
       xp = t*xlam10+x*xlam11+y*xlam12+z*xlam13
       yp = t*xlam20+x*xlam21+y*xlam22+z*xlam23
       zp = t*xlam30+x*xlam31+y*xlam32+z*xlam33
       endif   
       return
       end
