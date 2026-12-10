      subroutine neutrino(i,t,rho,a,z,qtot,
     1   qeebrem,qnpb,qplasma,qsynch,qbubble,qpair,qphoto,qbrem_nn,
     2   qmurca_nucl,qbrem_nucl,qmurca_hyp,qbrem_hyp,
     3   qdurca_np,qdurca_lap,qdurca_smn,qdurca_smla,qdurca_sms0,
!!Added by AD
     4     qdurca_xmla,qdurca_kmn,qdurca_kmp,qdurca_kmla,qdurca_kmxi,
     4     qdurca_knla,
     5   qfast,
     6   qdurca_q,qmurca_q,
     7   qpbf_n1s0,qpbf_n3p2,qpbf_p1s0,
!!Added by AD
     8     qpbf_l1s0,qpbf_x1s0,qpbf_q,
     9     debug,naa)

c **** checked  august 21 1991 **************

      implicit real*8 (a-h,k-z)
      INCLUDE 'size.inc.f'
      INCLUDE 'rho_limits.inc.f'
      INCLUDE 'control_nu.inc.f'
      INCLUDE 'pairing.inc.f'
      INCLUDE 'fermi.inc.f'
      INCLUDE 'profile_comp.inc.f'
      INCLUDE 'profile_star.inc.f'
      INCLUDE 'mag_field.inc.f'
      !!Added by AD
!      INCLUDE 'profile_nu.inc.f'

      qdurca_knla=0.d0
      if (debug.ge.2.) print *,'Entering subroutine `neutrino'' ',
     2       ' T, rho, A, Z = ',t,rho,a,z
!      write(*,'(i8,5es12.3)') i,t,rho,kfe(i),kfp(i),kfm(i)
c *** ELECTRON-ELECTRON PAIR BREMSSTRAHLUNG:
      if (rho.lt.rhocore) then
         mu_el=kfe(i)*197.
         call neebrem(T,mu_el,qeebrem)
!         write(*,'(6es11.3)') T,rho,mu_el,qeebrem,kfe(i),kfp(i)
      else
         qeebrem=0.0d0
      end if
      !if (t.gt.2.948d10 .and. t.lt.2.95d10) stop 6
c *** ELECTRON-ION PAIR BREMSSTRAHLUNG:
      if (inu_eion.eq.1) then
         if (rho.lt.rhocore) then
            call npb_new(t,rho,qnpb)
         else
            qnpb=0.0d0
         end if
      else if (inu_eion.eq.2) then
         if (rho.lt.rhocore) then
            call npb(t,rho,a,z,qnpb)
         else
            qnpb=0.0d0
         end if
      else
         if (rho.lt.rhocore) then
            qnpb=0.0d0
            if (print_it.ne.1.) then
             print *,'No npb: Rho, Qnpb=',rho,qnpb
             print_it=1.
            end if
         else
            qnpb=0.0d0
         end if
      end if
c *** PLASMA NEUTRINO:
      if (inu_plasma.eq.1) then
         if (rho.lt.rhocore) then
            call nplasma(t,rho,a,z,qplasma)
         else
            qplasma=0.0d0
         end if
      else if (inu_plasma.eq.-1) then
         if (rho.lt.rhocore) then
            call nplasma_old(t,rho,a,z,qplasma)
         else
            qplasma=0.0d0
         end if
      else
         qplasma=0.0d0
      end if
c *** SYNCHROTRON NEUTRINO:
      if (inu_synch.eq.1) then
         if (rho.lt.rhocore) then
            call nsynch(t,nbfield2(i),kfe(i),qsynch)
         end if
      else
         qsynch=0.0d0
      end if
c *** BUBBLE NEUTRINO:
      if (inu_bubble.eq.1) then
         if (rho.lt.rhocore) then
            call nbub(i,t,rho,a,z,qbubble)
         else
            qbubble=0.0d0
         end if
      else
         qbubble=0.0d0
      end if
c *** NEUTRINO PAIR:
      if (inu_pair.eq.1) then
         if (rho.lt.rhocore) then
            call npair(t,rho,a,z,qpair)
         else
            qpair=0.0d0
         end if
      else
         qpair=0.0d0
      end if
c **** PHOTO-NEUTRINO:
      if (inu_photo.eq.1) then
         if (rho.lt.rhocore) then
            call nphoto(t,rho,a,z,qphoto)
         else
            qphoto=0.0d0
         end if
      else
          qphoto=0.0d0
      end if
c *** NN-BREMSTRAHLUNG in the inner crust:
      if ((rho.lt.rhocore).and.(rho.ge.rhodrip)) then
         call nubrem_crust_nn(i,t,v_ion(i),qbrem_nn)
      else
         qbrem_nn=0.d0
      end if
c *** URCA et al. PROCESSES:
      if (rho.ge.rhocore) then
         if (istrange.eq.0) then
            call numurca_nucl(i,t,qmurca_nucl)
            qmurca_nucl=qmurca_nucl*(1.d0+murca_increase)
            qmurca_nucl=qmurca_nucl*fhad(i)
            call nubrem_nucl(i,t,qbrem_nucl)
            qbrem_nucl=qbrem_nucl*(1.d0+murca_increase)
            qbrem_nucl=qbrem_nucl*fhad(i)
            call numurca_hyp(i,t,qmurca_hyp)
            qmurca_hyp=qmurca_hyp*fhad(i)
            call nubrem_hyp(i,t,qbrem_hyp)
            qbrem_hyp=qbrem_hyp*fhad(i)
            if (inu_durca.eq.1) then
             call nudurca_h(i,t,rho,qdurca_np,qdurca_lap,
     1                        qdurca_smn,qdurca_smla,qdurca_sms0,
             !!Added by AD
     2              qdurca_xmla,qdurca_kmn,qdurca_kmp,qdurca_kmla,
     3              qdurca_kmxi,qdurca_knla)
!             write(*,*) qdurca_xmla,qdurca_kmn,qdurca_kmp,qdurca_kmla,
!     3              qdurca_kmxi
!             stop 3
             qdurca_np=qdurca_np*fhad(i)
             qdurca_lap=qdurca_lap*fhad(i)
             qdurca_smn=qdurca_smn*fhad(i)
             qdurca_smla=qdurca_smla*fhad(i)
             qdurca_sms0=qdurca_sms0*fhad(i)
             !!Added by AD
             qdurca_xmla=qdurca_xmla*fhad(i)
             !!Added by AD 
             qdurca_kmn=qdurca_kmn*fhad(i)
             qdurca_kmp=qdurca_kmp*fhad(i)
             qdurca_kmla=qdurca_kmla*fhad(i)
             qdurca_kmxi=qdurca_kmxi*fhad(i)
             qdurca_knla=qdurca_knla*fhad(i)
            else
             qdurca_np=0.0d0
             qdurca_lap=0.0d0
             qdurca_smn=0.0d0
             qdurca_smla=0.0d0
             qdurca_sms0=0.0d0
             !!Added by AD 
             qdurca_xmla=0.d0
             !!Added by AD 
             qdurca_kmn=0.d0
             !!Added By B.Bhat
             qdurca_kmp=0.d0
             qdurca_kmla=0.d0
             qdurca_kmxi=0.d0
             end if
c *** FAST neutrino emission:
            call nufast (i,t,rho,qfast)
            qfast=qfast*fhad(i)
c *** QUARK processes:
            call nudurca_q(i,t,rho,qdurca_q)
            call numurca_q(i,t,rho,qmurca_q)
            qdurca_q=qdurca_q*(1.d0-fhad(i))
            qmurca_q=qmurca_q*(1.d0-fhad(i))
            qstrange=0.d0
c *** STRANGE QUARK MATTER processes:
         else if (istrange.eq.1) then
            if (c_nu_str.le.1.d0) then
               call nu_strange(i,T,qstrange,debug)
            else
               qstrange=c_nu_str*(T/1.d9)**p_nu_str
            end if
            qmurca_nucl=0.0d0
            qbrem_nucl=0.0d0
            qmurca_hyp=0.0d0
            qbrem_hyp=0.0d0
            qdurca_np=0.0d0
            qdurca_lap=0.0d0
            qdurca_smn=0.0d0
            qdurca_smla=0.0d0
            qdurca_sms0=0.0d0
            !!Added by AD 
            qdurca_xmla=0.d0
            !!Added by AD 
            qdurca_kmn=0.d0
            !!Added By B.Bhat
            qdurca_kmp=0.d0
            qdurca_kmla=0.d0
            qdurca_kmxi=0.d0
            qfast=0.0d0
            qdurca_q=0.0d0
            qmurca_q=0.0d0
         else
            print *,'neutrino: istrange not defined !'
            pause
         end if
      else
         qmurca_nucl=0.0d0
         qbrem_nucl=0.0d0
         qmurca_hyp=0.0d0
         qbrem_hyp=0.0d0
         qdurca_np=0.0d0
         qdurca_lap=0.0d0
         qdurca_smn=0.0d0
         qdurca_smla=0.0d0
         qdurca_sms0=0.0d0
         !!Added by AD
         qdurca_xmla=0.d0
         !!Added by AD 
         qdurca_kmn=0.d0
         !!Added By B.Bhat
         qdurca_kmp=0.d0
         qdurca_kmla=0.d0
         qdurca_kmxi=0.d0
         qfast=0.0d0
         qdurca_q=0.0d0
         qmurca_q=0.0d0
         qstrange=0.d0
      end if
cc Direct Urca Process in the inner crust:                                              c Refs. Gusakov et al.,A&A(2004), Lin et al.,2006.04963(2020) 
c      if ((rho.lt.rhocore).and.(rho.ge.rhodrip)) then
cc *** Direct Urca process in the inner crust:                                         
c            call nufast (i,t,rho,qfast)
c            call nudurca_pasta(i,t,rho,qdurca_np)
c            qdurca_n=qdurca_np*fhad(i)
c      else
c         qdurca_n=0.d0
c      end if
c     *** PBF PROCESSES:
c Seen by A.Dohi
      if (istrange.eq.0) then
c      Neutrons 1S0:
       if ((inu_n1s0_pbf.eq.1).and.(i.gt.isf)) then
          call nu_1s0_pbfn(t,tcn(i),mstn(i),kfn(i),qpbf_n1s0)
          qpbf_n1s0=qpbf_n1s0*fhad(i)
       else
          qpbf_n1s0=0.0d0
       end if
c      Neutron 3P2:
       if ((inu_n3p2_pbf.eq.1).and.(i.le.isf)) then
          call nu_n3p2_B_pbf(t,tcn(i),mstn(i),kfn(i),qpbf_n3p2)
          qpbf_n3p2=qpbf_n3p2*fhad(i)
       else
          qpbf_n3p2=0.0d0
       end if
c      Protons:
       if (inu_p_pbf.eq.1) then
          call nu_1s0_pbfp(t,tcp(i),mstp(i),kfp(i),qpbf_p1s0)
          qpbf_p1s0=qpbf_p1s0*fhad(i)
       else
          qpbf_p1s0=0.0d0
       end if
!! Comment by AD, hyperon PBF are not currently considered.
!     !>Bhavnesh, please add the PBF process of Lambda and Xu, when you handle superfluidity, by modifying below
       qpbf_L1s0=0.d0
       qpbf_X1s0=0.d0

c      Quarks: TO BE INCLUDED !!!!!!!!
       qpbf_q=0.0d0
       qpbf_q=qpbf_q*(1.d0-fhad(i))
      else
       qpbf_n1s0=0.0d0
       qpbf_n3p2=0.0d0
       qpbf_p1s0=0.0d0
       !!Added by AD
       qpbf_L1s0=0.d0
       !!Added by AD
       qpbf_L1s0=0.d0
       qpbf_q=0.0d0
      end if

      !!! Debugging
!      write(*,'(4a13)') 'T','rho','e_MU','e_MU0'
!      write(*,*) t,rho,e_mu,qmurca_nucl
!      stop 10

c *** ADDING EVERYTHING:
      qtot=
     1   qeebrem+qnpb+qplasma+qsynch+qbubble+qpair+qphoto+qbrem_nn+
     2   qmurca_nucl+qbrem_nucl+qmurca_hyp+qbrem_hyp+
     3   qdurca_np+qdurca_lap+qdurca_smn+qdurca_smla+qdurca_sms0+
      !!Added by AD
     4   qdurca_xmla+qdurca_kmn+qdurca_kmp+qdurca_kmla+qdurca_kmxi+
     5   qdurca_knla+qfast+
     6   qdurca_q+qmurca_q+qstrange+
!     7   qpbf_n1s0+qpbf_n3p2+qpbf_p1s0+qpbf_q+
      !!Added by AD
     7     qpbf_n1s0+qpbf_n3p2+qpbf_p1s0+qpbf_l1s0+qpbf_x1s0+qpbf_q
      !write(*,'(4es11.3)') rho,t,qtot,qmurca_nucl
c      stop 1
c*****
      if (debug.ge.2.) print *,'Exiting subroutine `neutrino'' '
      return

      end







