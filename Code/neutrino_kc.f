c=======================================================================
c Unpaired KC emissivities: T. Muto, emisKC_general.pdf (16 Oct 2026).
c Equations (6),(11),(17),(20),(23),(26),(30), including both leptons.
c Inputs: T [K], theta [radian], kF [fm^-1], EOS mass/free mass.
c Outputs q(1:7) [erg cm^-3 s^-1]: np, La-p, nn, pp, La-La, Xi-Xi,
c n-La. Pairing reductions and hadronic volume fractions are applied
c by the caller. No extra factor of two: the PDF includes both reactions.
c=======================================================================
      subroutine kc_emissivities(mode,mass_kind,t,theta,
     1                          kf,ratio,kfe,kfm,q,ierr)
      implicit none
      integer mode,mass_kind,ierr,b,j,c,ib(7),jb(7)
      double precision t,theta,kf(4),ratio(4),kfe,kfm,q(7)
      double precision mb(4),p(4),md(4),ml(4),pl(2),mlep(2)
      double precision cv(7),ca(7),pref(7),angle(7),mu,term
      double precision hc,sc2,cc2,sh2,ch2,st2,kc_rate
      parameter(hc=197.3269804d0,sc2=0.23d0**2)
      external kc_rate
c Baryon order is n, p, Lambda, Xi-minus. Free masses: PDF p.2.
      data mb/939.57d0,938.27d0,1115.683d0,1321.71d0/
      data mlep/0.51099895d0,105.6583755d0/
      data ib/1,3,1,2,3,4,1/,jb/2,2,1,2,3,4,3/
c Rounded cgs coefficients are taken directly from the PDF equations.
      data pref/3.1d26,3.681d26,3.104d26,3.0957d26,
     1          4.377d26,6.143d26,3.686d26/
      ierr=0
      do c=1,7
         q(c)=0.d0
      end do
      if (mode.ne.1.and.mode.ne.2) then
         ierr=1
         return
      end if
      if (mass_kind.ne.1.and.mass_kind.ne.2) then
         ierr=2
         return
      end if
      if (t.le.0.d0) return
      do b=1,4
         p(b)=hc*kf(b)
         call kc_masses(mass_kind,p(b),mb(b)*ratio(b),
     1                  md(b),ml(b),j)
         if (j.ne.0) then
            ierr=10+b
            return
         end if
      end do
      pl(1)=hc*kfe
      pl(2)=hc*kfm
      cv(1)=1.d0
      ca(1)=0.44d0+0.81d0
      cv(2)=sqrt(6.d0)/2.d0
      ca(2)=cv(2)*(0.44d0+0.81d0/3.d0)
      cv(3)=0.5d0
      ca(3)=(0.81d0-0.44d0)/2.d0
      cv(4)=1.d0
      ca(4)=0.44d0
      cv(5)=0.d0
      ca(5)=0.81d0/2.d0
      cv(6)=1.d0
      ca(6)=0.44d0
      cv(7)=cv(2)
      ca(7)=ca(2)
      cc2=1.d0-sc2
      sh2=sin(theta/2.d0)**2
      ch2=cos(theta/2.d0)**2
      st2=sin(theta)**2
      angle(1)=cc2*ch2
      angle(2)=sc2*ch2**2
      do c=3,6
         angle(c)=sc2*st2
      end do
      angle(7)=cc2*sh2
c Each lepton has its own momentum threshold and chemical potential.
c In particular a zero muon fraction must not contribute its rest mass.
      do j=1,2
         if (pl(j).gt.0.d0) then
            mu=sqrt(pl(j)**2+mlep(j)**2)
            do c=1,7
               term=kc_rate(mode,p(ib(c)),p(jb(c)),pl(j),mu,
     1              md(ib(c)),md(jb(c)),ml(ib(c)),ml(jb(c)),
     2              cv(c),ca(c))
               q(c)=q(c)+pref(c)*angle(c)*(t/1.d9)**6*term/
     1                   (mb(ib(c))*mb(jb(c))*140.d0)
            end do
         end if
      end do
      return
      end

c Mass definitions: note-on-emissivity-Table.pdf p.2, and Eq.(5) of
c emisKC_general.pdf. MD = Mb - scalar fields - Sigma_Kb*(1-cos(theta));
c the EOS input already includes these terms: do not subtract them again.
c ML = sqrt(pF**2 + MD**2), with pF and both masses in MeV (c=1).
c The note's rx*bL columns M:P are ML/Mb; rx*bD columns Q:T are MD/Mb.
c Reject negative MD squared, allowing only floating point roundoff.
      subroutine kc_masses(kind,p,mass,md,ml,ierr)
      implicit none
      integer kind,ierr
      double precision p,mass,md,ml,delta,tol
      ierr=0
      md=0.d0
      ml=0.d0
      if (.not.(p.ge.0.d0.and.mass.ge.0.d0)) then
         ierr=1
      else if (kind.eq.1) then
         md=mass
         ml=sqrt(p*p+md*md)
      else if (kind.eq.2) then
         ml=mass
         delta=(ml-p)*(ml+p)
         tol=1.d-12*max(1.d0,ml*ml,p*p)
         if (delta.lt.-tol) then
            ierr=1
         else
            md=sqrt(max(0.d0,delta))
         end if
      else
         ierr=1
      end if
      return
      end

c Common unnormalized bracket [MeV^3]. Particle 1 is the initial baryon.
c Setting initial=final yields the BB bracket, including its axial term.
      double precision function kc_rate(mode,p1,p2,pl,mu,
     1                                  md1,md2,ml1,ml2,cv,ca)
      implicit none
      integer mode
      double precision p1,p2,pl,mu,md1,md2,ml1,ml2,cv,ca
      double precision vv,aa,dp2,suml,diffl
      logical kc_allowed
      external kc_allowed
      kc_rate=0.d0
      if (.not.kc_allowed(p1,p2,pl)) return
      vv=cv*cv
      aa=ca*ca
      if (mode.eq.2) then
         kc_rate=(vv+3.d0*aa)*md1*md2*mu
      else
         dp2=(p2-p1)*(p2+p1)
         suml=ml1+ml2
         diffl=ml1-ml2
         kc_rate=2.d0*(vv+aa)*ml1*ml2*mu
     1          +(aa-vv)*md1*md2*mu
     2          +0.5d0*(vv+aa)*(suml*dp2+diffl*pl*pl)
     3          +cv*ca*(diffl*dp2+suml*pl*pl)
      end if
      return
      end

c Strict step functions: zero on either triangle boundary, as in Eq.(4).
c Any consistent momentum unit may be used here.
      logical function kc_allowed(p1,p2,pl)
      implicit none
      double precision p1,p2,pl
      kc_allowed=p1.gt.0.d0.and.p2.gt.0.d0.and.pl.gt.0.d0
     1       .and.p1+p2.gt.pl.and.pl.gt.abs(p1-p2)
      return
      end

c Diagnostic encoding preserves legacy 2=both; 3 denotes muon only.
      integer function kc_urca_flag(p1,p2,pe,pm)
      implicit none
      double precision p1,p2,pe,pm
      logical el,mu,kc_allowed
      external kc_allowed
      el=kc_allowed(p1,p2,pe)
      mu=kc_allowed(p1,p2,pm)
      kc_urca_flag=0
      if (el) kc_urca_flag=1
      if (el.and.mu) kc_urca_flag=2
      if (.not.el.and.mu) kc_urca_flag=3
      return
      end
