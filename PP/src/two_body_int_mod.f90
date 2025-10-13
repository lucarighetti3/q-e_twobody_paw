MODULE two_body_int
  
  USE kinds,              ONLY : DP
  USE noncollin_module,     ONLY : npol
  USE becmod,             ONLY : bec_type

  IMPLICIT NONE
  COMPLEX(KIND=DP), PARAMETER :: ZERO = (0.D0, 0.D0)

  COMPLEX(DP), ALLOCATABLE :: rhowann(:, :, :, :)
  !! The periodic part of the Wannier orbital density rho_q(r)
  COMPLEX(DP), ALLOCATABLE :: rhowann_opt(:, :, :, :)
  !! The periodic part of the Wannier orbital density rho_q(r)
  COMPLEX(DP), ALLOCATABLE :: rho_ks(:, :, :, :)
  !! The orbital density rho_q(r) in KS gauge, in real space
  COMPLEX(DP), ALLOCATABLE :: rho_bec(:, :, :, :)
  !! The product rho_q,ij^lm = <psi_i,k|beta_l><beta_m|psi_j,k+q> in the Wannier gauge, after having summed over k !
  COMPLEX(DP), ALLOCATABLE :: rho_bec_opt(:, :, :, :)
  TYPE(bec_type) :: becpsi, becphi

CONTAINS
  ! Procedures and functions go here
  ! Copyright (C) 2001-2021 Quantum ESPRESSO group
  ! This file is distributed under the terms of the
  ! GNU General Public License. See the file `License'
  ! in the root directory of the present distribution,
  ! or http://www.gnu.org/copyleft/gpl.txt .
    
    
  SUBROUTINE one_center_int(iq, i_wann, j_wann, a_wann, b_wann, num_bands,one_center_integral)
      ! This subroutine calculates the one-center integral of the two-body system
      ! We calculate it in the KS or WF basis? 

      USE ions_base,          ONLY : nat, ityp, ntyp => nsp
      !! ityp( i ) : the type of i-th atom in stdin, nsp  : number of species
      USE uspp_param,         ONLY : nh, upf 
      !! nh: number of beta functions, with angular parts, per atomic type, upf : structure contains all info on atomic pseudopotential parameters
      USE uspp,               ONLY : nkb, ofsbeta  
      !! nkb: total number of beta functions, with struct.fact., ! ofsbeta: first beta (index in the solid) for each atom 
      USE becmod,             ONLY : bec_type
      USE io_global,          ONLY : stdout, ionode, ionode_id
      USE paw_variables,      ONLY : okpaw
      USE paw_exx,            ONLY : PAW_init_fock_kernel, ke, PAW_rho_lm_ij
      !USE paw_onecenter,      ONLY: PAW_h_potential
      USE noncollin_module,     ONLY : nspin_mag
      USE control_kcw,            ONLY : nqstot, read_unitary_matrix

      
      IMPLICIT NONE

      INTEGER, INTENT(IN) :: iq
      INTEGER, INTENT(IN) :: i_wann, j_wann, a_wann, b_wann
      !! band indexes
      !TYPE(bec_type) :: becpsi 
      !! \(\langle\beta|\phi\rangle\)
      
      COMPLEX(DP), INTENT(OUT):: one_center_integral (:)

      ! ... local variables
      INTEGER, INTENT(IN) :: num_bands
      INTEGER :: num_wann
      INTEGER :: np, ia, is
      INTEGER :: lh, mh, ch, dh
      !indexes of the AE wave functions
      INTEGER :: l_kb, m_kb, c_kb, d_kb, lmcd0
      REAL(DP) :: weight_q
      COMPLEX(DP) :: temp_sum

      ! ! compute the integral of the all-electron wfns = K_ijlk : Eq. 33 Ref. 1 
      ! CALL PAW_init_fock_kernel() 

      num_wann = num_bands
      one_center_integral = ZERO
      weight_q = 1.D0/nqstot
      
      ! Option to speedup :Precompute rho_ik and rho_lj
      ! allocate(rho_ik(nh(np),nh(np)), rho_lj(nh(np),nh(np)))
      ! do lh=1,nh(np)
      !   do mh=1,nh(np)
      !     rho_ik(lh,mh) = rho_bec(i_wann,a_wann,lmcd0+lh,lmcd0+mh)
      !   enddo
      ! enddo
      ! do ch=1,nh(np)
      !   do dh=1,nh(np)
      !     rho_lj(ch,dh) = rho_bec(j_wann,b_wann,lmcd0+ch,lmcd0+dh)
      !   enddo
      ! enddo


      DO np = 1, ntyp
      ! loop over the atomic types
        IF ( upf(np)%tpawp ) THEN
          DO ia = 1, nat
          ! loop over the atoms
            IF (ityp(ia)==np) THEN
              lmcd0 = ofsbeta(ia)
              ! The first beta function (index in the solid) for each atom
              ! is stored in ofsbeta(na) and the number of beta functions for each atom is stored in nh(np)
              DO dh = 1, nh(np)
                d_kb = lmcd0 + dh
                DO ch = 1, nh(np)
                  c_kb = lmcd0 + ch
                  DO mh = 1, nh(np)
                    m_kb = lmcd0 + mh
                    DO lh = 1, nh(np)
                      l_kb = lmcd0 + lh
                
                      ! Eq. 32 and 42 Ref. 1  (here I rename the indexes: K_ijlk --> K_lmcd, see Overleaf):
                      DO is= 1, nspin_mag
                        !WRITE(stdout,*) 'kernel one center', ke(np)%k(lh,mh,ch,dh)
                        IF (read_unitary_matrix) THEN 
                          one_center_integral(is) = one_center_integral(is) + 0.5_dp * weight_q * ke(np)%k(lh,mh,ch,dh) &
                                                * rho_bec(i_wann, a_wann, l_kb, m_kb ) & !\rho_ik eq. 31 ref. 1
                                                * rho_bec(j_wann, b_wann, c_kb, d_kb )   !\rho_lj eq. 31 ref. 1
                                      !  * CONJG(becphi%k(l_kb,i_wann)) * becpsi%k(m_kb,a_wann) & ! \rho_ik eq. 31 ref. 1
                                      !  * CONJG(becphi%k(c_kb,j_wann)) * becpsi%k(d_kb,b_wann)   ! \rho_lj eq. 31 ref. 1
                        ELSE 
                          one_center_integral(is) = one_center_integral(is) + 0.5_dp * weight_q * ke(np)%k(lh,mh,ch,dh) &
                                      * CONJG(becphi%k(l_kb,i_wann)) * becpsi%k(m_kb,a_wann) & ! \rho_ik eq. 31 ref. 1
                                      * CONJG(becphi%k(c_kb,j_wann)) * becpsi%k(d_kb,b_wann)   ! \rho_lj eq. 31 ref. 1 
                        !
                        END IF
                      ENDDO
        ! ! Accumulate the double sum over (lh,mh) first into a scalar, then update spins
        !           IF (read_unitary_matrix) THEN
        !             ! Using rotated PAW charge products from rho_bec
        !             ! temp_sum = sum_{lh,mh} ke(lh,mh,ch,dh) * rho_ik(lh,mh)
        !             ! rho_ik(lh,mh) = rho_bec(i_wann, a_wann, lmcd0+lh, lmcd0+mh)
        !             ! rho_lj(ch,dh) = rho_bec(j_wann, b_wann, c_kb, d_kb)
        !             ! Note: keep first index innermost for contiguous access
        !             ! and avoid per-iteration branching inside the tight loop
        !             temp_sum = ZERO
        !             DO mh = 1, nh(np)
        !               m_kb = lmcd0 + mh
        !               DO lh = 1, nh(np)
        !                 l_kb = lmcd0 + lh
        !                 temp_sum = temp_sum + ke(np)%k(lh, mh, ch, dh) * &
        !                            rho_bec(i_wann, a_wann, l_kb, m_kb)
        !               ENDDO
        !             ENDDO
        !             temp_sum = 0.5_dp * weight_q * temp_sum * rho_bec(j_wann, b_wann, c_kb, d_kb)
        !             DO is = 1, nspin_mag
        !               one_center_integral(is) = one_center_integral(is) + temp_sum
        !             ENDDO
        !           ELSE
        !             ! Without rotation, only <beta|phi> and <beta|psi>
        !             temp_sum = ZERO
        !             DO mh = 1, nh(np)
        !               m_kb = lmcd0 + mh
        !               DO lh = 1, nh(np)
        !                 l_kb = lmcd0 + lh
        !                 temp_sum = temp_sum + ke(np)%k(lh, mh, ch, dh) * &
        !                            CONJG(becphi%k(l_kb, i_wann)) * becpsi%k(m_kb, a_wann)
        !               ENDDO
        !             ENDDO
        !             temp_sum = 0.5_dp * weight_q * temp_sum * &
        !                        CONJG(becphi%k(c_kb, j_wann)) * becpsi%k(d_kb, b_wann)
        !             DO is = 1, nspin_mag
        !               one_center_integral(is) = one_center_integral(is) + temp_sum
        !             ENDDO
        !           END IF
                    ENDDO !lh
                  ENDDO !mh
                ENDDO !ch
              ENDDO !dh
              !
            END IF
          ENDDO ! nat
        END IF 
      ENDDO ! np
      

  END SUBROUTINE one_center_int
  
  
  SUBROUTINE pw_int(iq, i_wann, j_wann, a_wann, b_wann, num_bands, pw_integral)     
      ! This subroutine calculates the plane wave integral with 4 wfs 
      ! We calculate it in the WF basis at R=0 (all other interactions between different R are zero)  

      USE kinds,                ONLY : DP
      USE control_kcw,          ONLY : nqstot, tmp_dir_save, num_wann, nrho
      USE control_kcw,          ONLY : evc0, iurho_wann, x_q, irvect_shifted, isq, occ_mat
      USE control_kcw,          ONLY : get_coulomb, num_R
      USE control_flags,        ONLY : io_level
      USE mp_bands,             ONLY : intra_bgrp_comm
      USE mp,                   ONLY : mp_sum
      USE io_files,             ONLY : tmp_dir
      USE io_global,            ONLY : stdout
      USE fft_base,             ONLY : dffts, dfftp
      USE klist,                ONLY : nkstot
      USE lsda_mod,             ONLY : nspin
      USE noncollin_module,     ONLY : nspin_mag
      USE fft_interfaces,       ONLY : fwfft, invfft, fft_interpolate
      USE fft_rho,            ONLY : rho_r2g
      USE gvect,                ONLY : ngm
      USE gvecs,                ONLY : ngms
      USE cell_base,            ONLY : omega
      !local number of smooth G-vectors
      USE wvfct,                ONLY : npwx
      !npwx: maximum number of PW for wavefunctions
      USE fft_helper_subroutines, ONLY : fftx_oned2threed
      
      
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: iq 
      !! index of q points in the BZ, 
      INTEGER :: nqs
      !! nqs: total number of q points 
      COMPLEX(DP)                  :: IMAG = (0.D0,1.D0)
      INTEGER, INTENT(IN)          :: i_wann, j_wann, a_wann, b_wann
      !indexes of wannier function
      !
      INTEGER, INTENT(IN) :: num_bands
      REAL(DP)       :: weight_q 
      INTEGER                      :: ip
      ! index of nrho to loop over
      
      COMPLEX(DP)               :: aux(dfftp%nnr)
      ! ... auxiliary vectors
      !quantities needed for computing bare_pot for (rho_bj)*
      !
      !probably no need to use SAVE for these allocatable arrays
      COMPLEX(DP), ALLOCATABLE, SAVE :: rhog_ia_wann(:,:), rhog_bj_wann(:,:)
      ! ... periodic part of wannier density in G-space
      COMPLEX(DP), ALLOCATABLE, SAVE :: delta_vg(:,:)
      ! ... perturbing potential [f_hxc(r,r') x wann(r')] in G-space
      COMPLEX(DP), ALLOCATABLE, SAVE :: delta_vg_(:,:)
      ! ... perturbing potential [f_hxc(r,r') x wann(r')] in G-space without g=0 contribution
      COMPLEX(DP), ALLOCATABLE, SAVE :: vh_rhog(:)
      ! ... Hartree perturbing potential [f_h(r,r') x wann(r')] in G-space
      COMPLEX(DP), ALLOCATABLE, SAVE :: delta_vr(:,:)
      ! ... perturbing potential [f_hxc(r,r') x wann(r')] in r-space
      COMPLEX(DP), ALLOCATABLE, SAVE :: delta_vr_(:,:)
      ! ... perturbing potential [f_hxc(r,r') x wann(r')] in r-space without g=0 contribution
      COMPLEX(DP), ALLOCATABLE, SAVE :: rhog(:,:)
      ! ... periodic part of wannier density in r-space
      COMPLEX(DP), ALLOCATABLE, SAVE :: rhor(:,:)
      LOGICAL, SAVE :: pw_buffers_allocated = .FALSE.
      INTEGER                      :: is
      !INTEGER                      :: spin_index
!
      COMPLEX(DP) , INTENT(OUT)    :: pw_integral(:)
      COMPLEX(DP) :: psi(dfftp%nnr)
      INTEGER :: ir
      
      !nrho=1
      ip=1
      !set num_wann equal to the specified number of bands
      num_wann = num_bands

      !  ... Allocate relevant quantities only once and reuse ...
      !!! PROBABLY THIS IS TOO MUCH TIME INSIDE THE LOOP (ALLOCATE AND DEALLOCATE)  
      !
      IF (.NOT. pw_buffers_allocated) THEN
        IF (.NOT. ALLOCATED(rhog_ia_wann)) ALLOCATE(rhog_ia_wann(ngm,nrho))
        IF (.NOT. ALLOCATED(rhog_bj_wann)) ALLOCATE(rhog_bj_wann(ngm,nrho))
        IF (.NOT. ALLOCATED(delta_vg))     ALLOCATE(delta_vg(ngm,nspin_mag))
        IF (.NOT. ALLOCATED(delta_vg_))    ALLOCATE(delta_vg_(ngm,nspin_mag))
        IF (.NOT. ALLOCATED(vh_rhog))      ALLOCATE(vh_rhog(ngm))
        IF (.NOT. ALLOCATED(delta_vr))     ALLOCATE(delta_vr(dfftp%nnr,nspin_mag))
        IF (.NOT. ALLOCATED(delta_vr_))    ALLOCATE(delta_vr_(dfftp%nnr,nspin_mag))
        IF (.NOT. ALLOCATED(rhor))         ALLOCATE(rhor(dfftp%nnr,nrho))
        pw_buffers_allocated = .TRUE.
      END IF

      delta_vg(:,:) = ZERO
      rhog_bj_wann(:,:) = ZERO
      delta_vg_(:,:)  = ZERO
      vh_rhog(:)      = ZERO
      delta_vr(:,:)  = ZERO
      delta_vr_(:,:) = ZERO
      !rhog (:,:) = ZERO

      IF (nrho==4) THEN
        CALL errore('output_coulomb', 'non-collinear not implemented &
          for coulomb matrix elements.', 1)
      END IF

      !we are already inside a loop over q points (see eq. 26, 28) in Ref.1
      !we are already inside a loop over wannier bands

      !nqstot = nkstot/nspin
      weight_q = 1.D0/nqstot

      rhor(:,ip) = rhowann(:,i_wann,a_wann,ip) 
      ! transform rho_r to G-space
      aux(:) = rhor(:,ip)
      CALL fwfft ('Rho', aux, dfftp)  
      rhog_ia_wann(:,ip) = aux(dfftp%nl(:))
      !CALL rho_r2g (dfftp, rhor(:,1), rhog)
      
      ! TO DEBUG
      ! WRITE(stdout, *) 'rho_r i a ', SUM(REAL(rhor(:,ip)))
      ! WRITE(stdout, *) 'rhog_ia', SUM(REAL(rhog_ia_wann(:,1)))
      !WRITE(stdout, *) 'rhog_', SUM(REAL(rhog(:,1)))

      ! compute the wannier density in G-space
      rhor(:,ip) = rhowann(:,b_wann,j_wann,ip)
      
      !2) use rhowann in subroutine bare_pot to get rhog (wannier density in G-space) and delta_vg (perturbing potential in G-space)
      CALL bare_pot ( rhor, rhog_bj_wann, vh_rhog, delta_vr, delta_vg, iq, delta_vr_, delta_vg_) 

      ! TO DEBUG
      ! WRITE(stdout, *) 'rhog_bj', SUM(REAL(rhog_bj_wann(:,1)))
      ! WRITE(stdout, *) 'deltav_bj', SUM(REAL(delta_vg(:,1)))

      !write to stdout the sum of delta_vg 1st component
      ! IF (i_wann == j_wann .AND. a_wann == b_wann .AND. b_wann == a_wann) THEN
      !   WRITE(stdout, '(  8X, "The sum of delta_vg is ", 3F12.7)') SUM( REAL(delta_vg(:,1)) )
      !   WRITE(stdout, '(  8X, "The sum of rho_g is ", 3F12.7)') SUM( REAL(rhog_ia_wann(:,1)) )
      ! END IF 

      !3) multiply in G-space rho and delta_V to get V bare by summing over G 
      DO is = 1, nspin_mag !one for spin component, other for non spin component
        pw_integral(is) = weight_q * omega * DOT_PRODUCT( CONJG(delta_vg (:,is)), rhog_ia_wann(:,ip))  
      ENDDO

  END SUBROUTINE pw_int

  SUBROUTINE build_rhowann (iq, num_bands)
      ! This subroutine builds the wannier density in r-space
      ! rho_ia_q(r) = \sum_k u^*_{k,i}(r) u_{k+q,a}(r)= sum_k [ evc_k,v(r)* evc_k+q,v(r)] 
      ! for each q point in the main loop  
      ! See eq. (14) in Ref. 1
      
      USE kinds,       ONLY : DP
      USE units_lr,             ONLY : iuwfc
      USE control_kcw,          ONLY : nqstot, tmp_dir_save, num_wann, nrho, nkstot_eff, num_wann_occ,unimatrx 
      USE control_kcw,          ONLY : evc0,  iuwfc_wann, iuwfc_wann_allk, kcw_iverbosity, iurho_wann, x_q, irvect_shifted,&
                                      read_unitary_matrix, occ_mat,isq, unimatrx_opt
      USE control_kcw,          ONLY : spin_component, get_coulomb, num_R
      USE control_flags,        ONLY : io_level
      USE coulomb,              ONLY : setup_coulomb
      USE buffers,              ONLY : get_buffer, open_buffer, close_buffer 
      USE io_files,             ONLY : tmp_dir,prefix
      USE io_global,            ONLY : stdout
      USE fft_base,             ONLY : dffts
      USE klist,                ONLY : nkstot,xk, nelec, nelup, neldw
      !local number of smooth G-vectors
      USE cell_base,             ONLY : at
      USE wvfct,                ONLY : npwx, nbnd
      !npwx: maximum number of PW for wavefunctions

      IMPLICIT NONE
      INTEGER, INTENT(IN) :: iq
      !! index of q points in the BZ,
      LOGICAL    :: exst, exst_mem
      INTEGER, INTENT(IN) :: num_bands
      INTEGER   :: nqs
      REAL(DP) :: xq(3)
      INTEGER   :: lrwfc
      INTEGER :: igk_k_all(npwx,nkstot), ngk_all(nkstot) 
      ! index of G corresponding to a given index of k+G, ! number of plane waves for each k point      
      
      num_wann = nbnd
      !
      ! ... pass all the WFs to all the pool (needed to have pool parallelization)
      !
      CALL bcast_wfc ( igk_k_all, ngk_all )

      CALL setup_coulomb() 
      ! dont know if needed or not 
      
      ! Start computing Wannier function
      xq(:) = xk(:,iq)
      
      WRITE( stdout, '(/,8X, 78("="))')
      WRITE( stdout, '(  8X, "iq = ", i5)') iq
      WRITE( stdout, '(  8X, "The Wannier density at  q = ",3F12.7, "  [Cart ]")') xq(:)
      WRITE( stdout, '(  8X, 78("="),/)')

      IF (.not. allocated(rhowann)) then
            print *, "rhowann is not allocated!"
            return
      ENDIF
        !
      CALL compute_map_ikq_single (iq)
      ! The map to identify which k point in the 1BZ corresponds to k+q and the G vector that produce the mapping
      ! The results are stored in the global variable map_ikq and shift_1bz (used inside rho_of_q) 
      ! can (should) be moved inside rho_of_q ( )
      

      CALL rho_of_q_2ind(ngk_all, igk_k_all, num_bands)
      ! Compute the peridic part rho_q(r) of the wannier density rho(r)
      ! rho(r)   = \sum_q exp[iqr]rho_q(r)
      ! NB: here we use 2 indexes to compute the rho_q(r) in the 1BZ
    
  
  END SUBROUTINE build_rhowann


  SUBROUTINE rho_of_q_2ind(ngk_all, igk_k_all, num_bands)
    !! This sunroutine compute the periodic part of the Wannier density rho_q(r)
    !! rho(r) = \sum_q exp[iqr]rho_q(r) 
    !! rho_q(r) = \sum_k u^*_{k,n}(r) u_{k+q,n}(r)
    !! The k+q is rewritten as p+G with p in the 1BZ, then u_{k+q,n}(r) = u_p(r)exp{-iGr}
    ! Taken from KCW/src/rho_of_q.f90
    !
    USE kinds,                ONLY : DP
    USE fft_base,             ONLY : dffts,dfftp
    USE realus,               ONLY : tabp, qpointlist
    USE fft_wave,             ONLY : invfft_wave
    USE fft_interfaces,       ONLY : invfft, fft_interpolate
    USE klist,                ONLY : nkstot, xk, igk_k, ngk, nks
    USE mp,                   ONLY : mp_sum
    USE control_kcw,          ONLY : evc0, x_q, nkstot_eff, iuwfc_wann, iuwfc_wann_allk, spin_component, & 
                                      num_wann, kcw_iverbosity
    USE buffers,              ONLY : get_buffer
    USE wvfct,                ONLY : npwx, nbnd !, wg
    USE noncollin_module,     ONLY : npol,nspin_mag
    USE control_kcw,          ONLY : map_ikq, shift_1bz, nrho, read_unitary_matrix
    USE cell_base,            ONLY : at
    USE paw_variables,        ONLY : okpaw
    USE uspp,                 ONLY : okvan
    USE cell_base,            ONLY : omega
    USE mp_pools,             ONLY : inter_pool_comm
    USE lsda_mod,             ONLY : lsda, current_spin, isk, nspin
    USE io_global,            ONLY : stdout
    USE io_files,             ONLY : nwordwfc
    USE units_lr,             ONLY :  iuwfc
    USE gvecs,              ONLY : doublegrid
    
    ! 
    !
    IMPLICIT NONE
    ! 
    INTEGER, INTENT(IN) :: num_bands

    INTEGER :: ik, ikq, npw_k, npw_kq, ig
    !! Counter for the k/q points in the BZ, total number of q points and number of pw for a given k (k+q) point
    !
    INTEGER :: nband, mband, lrwfc, dim_ks
    !! Band counter, buffer size, effective number of k points
    !
    
    COMPLEX(DP) ::  evc0_kq(npwx*npol, nbnd)
    !! Auxiliary vector to store the wfc at k+q
    !
    REAL(DP) :: g_vect(3)
    !! G vector that shift the k+q inside the 1BZ, coordinates of the k point
    !
    
    COMPLEX(DP) :: evc_k_g (npwx*npol), evc_k_r (dffts%nnr,npol), phase(dffts%nnr)
    !! Auxiliary wfc in reciprocal and real space, the phase associated to the hift k+q-> k'
    !
    COMPLEX(DP) :: evc_kq_g (npwx*npol), evc_kq_r (dffts%nnr,npol)
    !! Auxiliary wfc in reciprocal and real space
    !
    COMPLEX(DP) :: rho_ks_nm(dffts%nnr, nrho)
    !! The plane-wave part of rho_q in KS basis

    INTEGER, EXTERNAL :: global_kpoint_index
    !! The global index of k-points
    !
    INTEGER :: global_ik, ik_eff, ip
    INTEGER, INTENT(IN) :: igk_k_all(:,:), ngk_all(:)  
    ! index of G corresponding to a given index of k+G, number of plane waves for each k point
    !
    
    CALL start_clock ( 'rho_of_q' )
    
    if (kcw_iverbosity .gt. 1) WRITE(stdout,'(/,5X, "INFO: Computing density with 2 indexes")')
    
    IF (allocated(rhowann)) rhowann = ZERO
    IF (allocated(rhowann_opt)) rhowann_opt = ZERO
    IF (allocated(rho_bec)) rho_bec = ZERO
    IF (allocated(rho_bec_opt)) rho_bec_opt = ZERO
    IF (allocated(rho_ks)) rho_ks = ZERO 
       

    DO ik = 1, nks
      ! CHECK: Need to understand/think more about pool parallelization
      ! what happen if k+q is outside the pool??
      ! Some problem in EXX (have a look to /PW/src/exx.f90 exx_grid_init)
      ! Solved for now with WFs Broadcast (See bcast_wfc.f90) 
      !
      IF ( lsda ) current_spin = isk(ik)
      IF ( lsda .AND. current_spin /= spin_component) CYCLE
      !
      !
      !write spin component to stdout
      WRITE(stdout,'(  5X, "INFO: spin component = ", i3)') spin_component 
      global_ik = global_kpoint_index (nkstot,ik)
      global_ik = global_ik - (spin_component -1)*nkstot_eff
      lrwfc = num_wann*npwx*npol
      CALL get_buffer ( evc0, nwordwfc, iuwfc, ik ) 
      !! ... Retrive the ks function (in the KS Gauge)
      npw_k = ngk(ik)

      IF (okvan .or. okpaw) THEN
          !! compute becphi for k <beta|phi,k> for all band and beta 
          CALL compute_becpsi (npw_k, igk_k(:,ik), xk(:,ik), evc0, becphi)
      ENDIF 
      !
      ikq = map_ikq(global_ik)
      g_vect(:) = shift_1bz(:,global_ik)
      !! ... The index ikq in the 1BZ corresponding at the k+q, and the vector G_bar defining the shift 
      !! ... xk(:,ikq)+G_bar = xk(:,k+q)
      !! ... see compute_map_ikq_single.f90
      !
      phase(:) = 0.D0
      CALL calculate_phase(g_vect, phase) 
      !! ... Calculate the phase associated to the k+q-> ikq map: exp[ -i(G_bar * r) ]
      !
      lrwfc = num_wann * npwx * npol
      CALL get_buffer ( evc0_kq, lrwfc, iuwfc_wann_allk, ikq )
      !! ... Retrive the ks function (in the KS Gauge): 
      !
      npw_kq = ngk_all(ikq)

      IF (okvan .or. okpaw) THEN
          !! compute becpsi for k+q <beta|phi,k+q> for all band and beta 
          CALL compute_becpsi (npw_kq, igk_k_all(:,ikq), xk(:,ikq) , evc0_kq, becpsi)
      ENDIF 

      dim_ks = nbnd
      
      DO nband = 1, dim_ks
        evc_kq_g (:)= evc0_kq(:,nband)
        evc_kq_r(:,:) = ZERO 

        CALL invfft_wave (npwx, npw_kq, igk_k_all(:,ikq), evc_kq_g , evc_kq_r )
          ! ... The wfc in R-space at k' <-- k+q where k' = (k+q)-G_bar
          ! ... evc_k+q(r) = sum_G exp[iG r] c_(k+q+G) = sum_G exp[iG r] c_k'+G_bar+G 
          !            = exp[-iG_bar r] sum_G' exp[iG'r] c_k'+G' = exp[-iG_bar r] *evc_k'(r)
        DO mband = 1, dim_ks
          evc_k_g(:) =  evc0(:,mband)
          evc_k_r(:,:) = ZERO
            
          CALL invfft_wave (npwx, npw_k, igk_k (:,ik), evc_k_g , evc_k_r )
          !!The wfc in R-space at k
          DO ip = 1,npol  
            rho_ks_nm(:, 1) = conjg(evc_k_r (:,ip)) * evc_kq_r(:,ip) * phase(:) / omega
            ! ... The ks-orbital density in real space
            ! ... rho_q(r) = sum_k [ evc_k,v(r)* evc_k+q,v(r)] = sum_k [ evc_k,v(r)* evc_k',v(r) exp[-iG_bar r]] 
          END DO
          
          IF (doublegrid) THEN
            CALL fft_interpolate (dffts, rho_ks_nm(:,1), dfftp, rho_ks(:,mband, nband, 1))
          ELSE
            rho_ks(:, mband, nband, 1) = rho_ks_nm(:, 1)
          ENDIF
          
          IF (okvan .or. okpaw) THEN
            !! Add the augmentation charge to the KS density for band m, n
            CALL addus_r (rho_ks(:, mband, nband, 1), becphi%k(:,mband), becpsi%k(:,nband))              
          ENDIF
        !
        ENDDO ! mband
      ENDDO ! nbands
      num_wann = num_bands  
      IF (read_unitary_matrix) THEN  
        CALL rotate_rho_ks (ik, ikq)
        !Rotate the KS density in r-space to the Wannier Gauge  
      ELSE
        rhowann(:, :, :, 1) = rhowann(:, :, :, 1) + rho_ks(:, :, :, 1)/nkstot_eff
        ! ... Sum up the results over k point in the same pool
      END IF
    ENDDO ! kpoints
    !
    CALL mp_sum( rhowann, inter_pool_comm )
    ! ... Sum up the results over k point in different pools
    !
    CALL stop_clock ('rho_of_q')
    CALL print_clock ('rho_of_q')
    !

  END SUBROUTINE rho_of_q_2ind

  SUBROUTINE rotate_rho_ks (ik, ikq )
      ! This subroutine rotates the KS density in r-space to Wannier Gauge
      !! It uses the unitary matrix read in read_wannier.f90
      !! The unitary matrix U are stored in unimatrx, unimatrx_opt (if disentangle).
      !! U(i,j) = <KS_i|wann_j> 
    
    USE kinds,                 ONLY : DP
    USE io_global,             ONLY : stdout, ionode
    USE wvfct,                 ONLY : npw, nbnd, npwx, current_k
    USE lsda_mod,              ONLY : lsda, isk, nspin, current_spin
    USE noncollin_module,      ONLY : npol, nspin_mag
    USE klist,                 ONLY : ngk, xk, igk_k, nkstot, nks
    USE uspp,                  ONLY : nkb, vkb
    USE fft_base,              ONLY : dfftp 
    USE buffers,               ONLY : get_buffer, save_buffer
    USE control_kcw,           ONLY : read_unitary_matrix, spin_component, unimatrx, nkstot_eff, &
                                      unimatrx_opt, num_wann, has_disentangle, kcw_iverbosity
    USE paw_variables,      ONLY : okpaw

    IMPLICIT NONE
    
    INTEGER, INTENT(IN) :: ik,ikq 
    INTEGER :: n_orb, ik_eff, ikq_eff
    INTEGER :: lrwfc, global_ik
    INTEGER :: dim_ks
    INTEGER :: ir

    INTEGER, EXTERNAL :: global_kpoint_index
    INTEGER :: nband, mband 
    INTEGER :: iband, jband
    LOGICAL :: uni_opt
    COMPLEX(DP) :: rho_aux(dfftp%nnr)
    COMPLEX(DP) :: u_aux
    ! Persistent work arrays to avoid per-call allocate/deallocate
    COMPLEX(DP), ALLOCATABLE, SAVE :: w_temp1(:,:), w_temp2(:,:)
    INTEGER, SAVE :: w_dim_ks = 0, w_num_wann = 0

    uni_opt = .TRUE.

    !ikq_eff = global_ikq - (isk(ikq)-1)*(nkstot_eff) !! ikq is the index of k+q in the 1BZ (i.e. p ) 
    !! ... In PW the spin down are treatead as k points. In W90 I have only up or dw
    !! ... and ik run always from 1 to nkstot_eff (see read_wannier.f90). 
    dim_ks = nbnd

    IF ( .NOT. has_disentangle) dim_ks = num_wann
    
    ! Rotate rho : rho_ij = \sum_k \sum_nm conjg(U_ni) * rho_ks_nm * U_mj
    rhowann_opt = ZERO
    ! Ensure work buffers sized appropriately
    IF (w_dim_ks /= dim_ks .OR. w_num_wann /= num_wann) THEN
      IF (ALLOCATED(w_temp1)) DEALLOCATE(w_temp1)
      IF (ALLOCATED(w_temp2)) DEALLOCATE(w_temp2)
      ALLOCATE(w_temp1(dim_ks, num_wann))
      ALLOCATE(w_temp2(num_wann, num_wann))
      w_dim_ks = dim_ks
      w_num_wann = num_wann
    END IF

    ! Use band-space matrix multiplications per real-space point to accelerate
    ! rhowann_opt(ir,:,:) += U_opt(ik)^\dagger * (rho_ks(ir,:,:) / nkstot_eff) * U_opt(ikq)
    DO ir = 1, dfftp%nnr
      w_temp1(:,:) = MATMUL(rho_ks(ir,1:dim_ks,1:dim_ks,1)/nkstot_eff, unimatrx_opt(1:dim_ks,1:num_wann,ikq))
      w_temp2(:,:) = MATMUL(CONJG(TRANSPOSE(unimatrx_opt(1:dim_ks,1:num_wann,ik))), w_temp1(:,:))
      rhowann_opt(ir,1:num_wann,1:num_wann,1) = rhowann_opt(ir,1:num_wann,1:num_wann,1) + w_temp2(:,:)
    ENDDO

    ! Preserve PAW rotation of becpsi and becphi in Wannier gauge
    IF (okpaw) THEN
      DO nband = 1, dim_ks
        DO mband = 1, dim_ks
          ! rho_aux(:) = rho_ks(:, mband, nband, 1)/nkstot_eff
          DO jband = 1, num_wann
            ! u_aux = unimatrx_opt(nband, jband, ikq)
            DO iband = 1, num_wann
                ! rhowann_opt(:, iband, jband, 1) = rhowann_opt(:, iband, jband, 1) + conjg(unimatrx_opt(mband, iband, ik)) &
                ! * rho_aux(:) * u_aux 

                ! IF (okpaw) THEN
                ! ! If PAW is used, we need to rotate the becpsi and becphi
                ! ! to compute rho_q,ij^lm = <psi_i,k|beta_l><beta_m|psi_j,k+q> in the Wannier Gauge
                !   uni_opt = .FALSE.
                  CALL rotate_rho_bec (mband, nband, iband, jband, ik, ikq, uni_opt)
                ! ENDIF
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDIF
    
    ! Rotate rho : rho_ij = \sum_k \sum_nm conjg(U_ni) * rho_wann_opt_nm * U_mj
    DO ir = 1, dfftp%nnr
      w_temp1(1:num_wann,1:num_wann) = MATMUL(rhowann_opt(ir,1:num_wann,1:num_wann,1), unimatrx(1:num_wann,1:num_wann,ikq))
      w_temp2(1:num_wann,1:num_wann) = MATMUL(CONJG(TRANSPOSE(unimatrx(1:num_wann,1:num_wann,ik))), w_temp1(1:num_wann,1:num_wann))
      rhowann(ir,1:num_wann,1:num_wann,1) = rhowann(ir,1:num_wann,1:num_wann,1) + w_temp2(1:num_wann,1:num_wann)
    ENDDO

    IF (okpaw) THEN
      uni_opt = .FALSE.
      DO nband = 1, num_wann
        DO mband = 1, num_wann
          DO jband = 1, num_wann
            DO iband = 1, num_wann
              CALL rotate_rho_bec (nband, mband, iband, jband, ik, ikq, uni_opt)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDIF

  END SUBROUTINE rotate_rho_ks

  SUBROUTINE rotate_rho_bec (mband, nband, iband, jband, ik, ikq, uni_opt)
      ! This subroutine rotates the becpsi and becphi in the Wannier Gauge
      ! It uses the unitary matrix read in read_wannier.f90
      ! The unitary matrix U are stored in unimatrx, unimatrx_opt (if disentangle).
      ! U(i,j) = <KS_i|wann_j> 
      USE kinds,                 ONLY : DP
      USE wvfct,                 ONLY : npw, nbnd, npwx, current_k
      USE lsda_mod,              ONLY : lsda, isk, nspin, current_spin
      USE noncollin_module,      ONLY : npol, nspin_mag
      USE klist,                 ONLY : ngk, xk, igk_k, nkstot, nks
      USE uspp,                  ONLY : okvan, nkb, ijtoh, ofsbeta
      USE uspp_param,            ONLY : upf, nh
      USE buffers,               ONLY : get_buffer
      USE control_kcw,           ONLY : read_unitary_matrix, spin_component, unimatrx,&
                                      unimatrx_opt,num_wann , kcw_iverbosity, nkstot_eff
      USE paw_variables,         ONLY : okpaw
      USE ions_base,             ONLY : nat, ityp

      IMPLICIT NONE
      
      INTEGER :: ikb , jkb, jh, ih, is, ia
      INTEGER, INTENT(IN) :: ik , ikq 
      INTEGER :: n_orb, nt
      LOGICAL :: uni_opt
      COMPLEX(DP) :: u_aux, cu_aux
      
      INTEGER, INTENT(IN) :: nband , mband , iband , jband 
      
      IF (uni_opt) THEN 
        u_aux = unimatrx_opt(nband, jband, ikq)
        cu_aux = conjg(unimatrx_opt(mband, iband, ik))
      ELSE
        u_aux = unimatrx(nband, jband, ikq)
        cu_aux = conjg(unimatrx(mband, iband, ik))
      ENDIF
      
      !KCW treat one spin channel at a time
      !DO is = 1, nspin_mag
         !
      DO ia = 1, nat
          !
          !mbia = tabp(ia)%maxbox
          !
          nt = ityp(ia)
          !check if it is PAW 
          IF ( .not. upf(nt)%tpawp ) CYCLE
          !
          
          DO ih = 1, nh(nt)
            ikb = ofsbeta(ia) + ih
            DO jh = ih, nh(nt)
              jkb = ofsbeta(ia) + jh
              IF (uni_opt) THEN 
                ! ! For a fixed (jkb, ikb), rotate over bands:
                  ! rho_bec_opt(:, :, jkb, ikb) = matmul(conjg(transpose(unimatrx_opt(:,:,ik_eff))), &
                  !                    matmul(rho_bec(:, :, jkb, ikb), unimatrx_opt(:,:,ikq_eff)))
                rho_bec_opt (iband, jband, jkb, ikb) = rho_bec_opt(iband, jband, jkb, ikb) + cu_aux &
                                    * CONJG(becphi%k(jkb, mband)) * becpsi%k(ikb, nband) * u_aux
              ELSE 
                rho_bec (iband, jband, jkb, ikb) = rho_bec(iband, jband, jkb, ikb) + cu_aux &
                                    * rho_bec_opt (mband, nband, jkb, ikb) * u_aux 
              ENDIF

            ENDDO
          ENDDO
      ENDDO
    
    
  END SUBROUTINE rotate_rho_bec

  SUBROUTINE addus_r( rho, becphi_m, becpsi_n )
      !------------------------------------------------------------------------
      !! This routine adds to the charge density the part which is due to
      !! the US augmentation, in real space. 
      !! Input: rho_nm(r), becphi(:,n) at k and becpsi(:,m) at k+q 
      !! It uses the dense grid dfftp 
      !! Adapted from addusdens_r in realus.f90 
      !
      USE ions_base,        ONLY : nat, ityp
      USE kinds,           ONLY : DP
      USE io_global,      ONLY : stdout
      USE uspp,             ONLY : okvan, nkb, ijtoh, ofsbeta
      USE uspp_param,       ONLY : upf, nh
      USE paw_variables,   ONLY : okpaw
      USE noncollin_module, ONLY : nspin_mag
      USE fft_rho,          ONLY : rho_r2g
      USE fft_base,         ONLY : dfftp
      USE realus,           ONLY : tabp
      USE control_kcw,  ONLY : nkstot_eff

      !
      IMPLICIT NONE
      ! The charge density to be augmented (in real space !!)
      COMPLEX(kind=dp), INTENT(inout) :: rho(:)

      
      COMPLEX(DP), INTENT(IN) :: becphi_m(:), becpsi_n(:)
      INTEGER  :: ia, nt, ir, irb, ih, jh, mbia
      INTEGER  :: ikb, jkb
      COMPLEX(DP) :: aug_charge(dfftp%nnr)
      
      aug_charge= ZERO

      !IF ( .not. okvan .and. .not. okpaw ) RETURN
      !
      CALL start_clock( 'addusdens' )
      
      !DO is = 1, nspin_mag
      DO ia = 1, nat
            !
        mbia = tabp(ia)%maxbox
        IF ( mbia == 0 ) CYCLE
        nt = ityp(ia)
        IF ( .not. upf(nt)%tvanp ) CYCLE
        !
        DO ih = 1, nh(nt)
          ikb = ofsbeta(ia) + ih
            DO jh = 1, nh(nt)  
              jkb = ofsbeta(ia) + jh
              DO ir = 1, mbia
                  irb = tabp(ia)%box(ir)
                  aug_charge(irb) = aug_charge(irb) + tabp(ia)%qr(ir,ijtoh(ih,jh,nt)) *CONJG(becphi_m(ikb))*becpsi_n(jkb)
                  rho(irb) = rho(irb) + tabp(ia)%qr(ir,ijtoh(ih,jh,nt)) *CONJG(becphi_m(ikb))*becpsi_n(jkb)
                  ! need to pass becphi and becpsi in KS indexes, at k and k+q points
                  ! becphi = <beta_i|phi_n> and becpsi = <beta_j|psi_m>
              ENDDO
            ENDDO
        ENDDO
      ENDDO

      !WRITE(stdout,'(  8X, "The sum of the augmentation charge is ", F12.7)') SUM(REAL(aug_charge))
    
      CALL stop_clock( 'addusdens' )
      !
      RETURN
      !
  END SUBROUTINE addus_r
  
  
  SUBROUTINE compute_becpsi(npw, igk, xq, psi, bec_psi )
      ! This subroutine computes the overlap between the projectors and the pseudo wavefunctions (PW part) : becpsi(nbeta,nbnd) for one k-point

      USE becmod,                 ONLY : bec_type, allocate_bec_type, calbec
      USE uspp,                   ONLY : okvan,nkb,vkb
      !! nkb: total number of beta functions, vkb: all beta functions in reciprocal space
      USE uspp_init,              ONLY : init_us_2
      USE wvfct,                  ONLY : nbnd, npwx, wg, current_k
      ! nbnd: num of bands, npwx: maximum number of PW for wavefunctions, current_k: the index of k-point under consideration
      USE klist,                  ONLY : ngk, nks, xk, igk_k
      ! ngk: number of plane waves for each k point, nks: number of k points in this pool, xk: coordinates of k points, igk_k index of G corresponding to a given index of k+G

      IMPLICIT NONE
      
      INTEGER, INTENT(IN) :: npw, igk(:)
      !! \(\langle\beta|\phi\rangle\) for this k or k+q point 
      TYPE(bec_type), INTENT(INOUT) :: bec_psi 
      COMPLEX(DP), INTENT(IN)  :: psi(:, :)      

      REAL(DP), INTENT(IN) :: xq(:)
      !! k or k+q vector (2pi/a units)

      ! prepare the |beta> function at k 
      CALL init_us_2( npw, igk, xq, vkb )
      ! compute <beta_I|psi_j> at this k point, for all band and all projectors
      CALL calbec( npw, vkb, psi, bec_psi, nbnd )
          
  END SUBROUTINE compute_becpsi

  SUBROUTINE becpsi_init ()
    ! This subroutine initializes the becpsi variable for all k points
    ! then rotate it to the k+q grid

    USE klist,              ONLY: nkstot, igk_k, nks, ngk, xk
    USE units_lr,          ONLY: iuwfc
    USE us_exx,             ONLY : becxx, store_becxx0
    USE uspp,               ONLY : nkb
    USE uspp_init,          ONLY : init_us_2
    USE wvfct,              ONLY: nbnd, npwx, wg, current_k
    USE becmod,             ONLY: allocate_bec_type
    USE noncollin_module,   ONLY: npol 
    USE exx_base,           ONLY: nkqs, index_sym, index_xk, xkq_collect
    USE control_kcw,        ONLY: evc0, num_wann, iuwfc_wann
    USE us_exx,             ONLY: rotate_becxx
    USE buffers,            ONLY : get_buffer
    USE io_files,              ONLY : nwordwfc
    
    INTEGER :: lrwfc, npw, ik
    TYPE(bec_type), ALLOCATABLE :: becpsi_list(:)

    lrwfc = nbnd * npwx * npol

    IF (.NOT. ALLOCATED(becpsi_list)) THEN
      ALLOCATE( becpsi_list(nks) )
      DO ik = 1,nks
        CALL allocate_bec_type( nkb, nbnd, becpsi_list(ik) )
      ENDDO
    ENDIF

    DO ik = 1, nks

      CALL get_buffer ( evc0, nwordwfc, iuwfc, ik ) 
      npw = ngk(ik)

      CALL compute_becpsi ( npw, igk_k(:,ik), xk(:,ik), evc0, becpsi_list(ik) )

      CALL store_becxx0(ik, becpsi_list(ik))

    ENDDO

    ! For US/PAW only: compute <beta_I|psi_j,k+q> for the entire 
    ! de-symmetrized k+q grid by rotating the ones from the irreducible wedge
    CALL rotate_becxx( nkqs, index_xk, index_sym, xkq_collect )

  END SUBROUTINE becpsi_init



  SUBROUTINE write_coulomb(Vintegral, total_integral, num_bands)
    USE kinds,                ONLY : DP
    USE control_kcw,          ONLY : spin_component, get_coulomb, irvect_shifted
    USE control_kcw,          ONLY : num_wann, nqstot, num_R
    USE noncollin_module,     ONLY : nspin_mag
    !
    IMPLICIT NONE
    !
    INTEGER              ::    iun_coulomb
    INTEGER, INTENT(IN)  ::    num_bands
    CHARACTER(len=1024)  ::    filename  
    INTEGER              ::    i_bnd, j_bnd, a_bnd, b_bnd, is
    COMPLEX(DP), INTENT(IN)      ::   Vintegral(:, :, :, :, :), total_integral(:, :, :, :, :) 
    
    !
    num_wann = num_bands
    filename = 'Vcoulomb.txt'
    iun_coulomb = 237 
    OPEN (iun_coulomb, file = filename)

    
    !WRITE(iun_coulomb, '(3I7)') irvect_shifted(:, ir) 
    DO b_bnd=1, num_bands
      DO a_bnd=1, num_bands
        DO j_bnd=1, num_bands
          DO i_bnd=1, num_bands
            DO is = 1, nspin_mag !one for spin component, other for non spin component
              WRITE(iun_coulomb, '(4I5, 3X, 2ES24.16)') i_bnd, j_bnd, a_bnd, b_bnd, &
              real(Vintegral(is, i_bnd, j_bnd, a_bnd, b_bnd)), aimag(Vintegral(is, i_bnd, j_bnd, a_bnd, b_bnd)) 
            END DO!is
          END DO!iwann
        END DO! jwann
      END DO ! awann
    END DO ! bwann
    CLOSE(iun_coulomb)
    !
    !
    iun_coulomb = 238 
    filename = 'Vcoulomb_PAW.txt'
    OPEN (iun_coulomb, file = filename)

    !WRITE(iun_coulomb, '(3I7)') irvect_shifted(:, ir) 
    DO b_bnd=1, num_bands
      DO a_bnd=1, num_bands
        DO j_bnd=1, num_bands
          DO i_bnd=1, num_bands
            DO is = 1, nspin_mag !one for spin component, other for non spin component
              WRITE(iun_coulomb, '(4I5, 3X, 2ES24.16)') i_bnd, j_bnd, a_bnd, b_bnd, &
              real(total_integral(is, i_bnd, j_bnd, a_bnd, b_bnd)), &
              aimag(total_integral(is, i_bnd, j_bnd, a_bnd, b_bnd)) 
            END DO!is
          END DO!iwann
        END DO! jwann
      END DO ! awann
    END DO ! bwann
    CLOSE(iun_coulomb)
    !
  END SUBROUTINE write_coulomb

  SUBROUTINE allocate_bec_var (num_bands)
    ! This subroutine allocates the becpsi, becphi and rho_bec variables for the Wannier functions
    USE kinds,                ONLY : DP
    USE becmod,               ONLY : allocate_bec_type
    USE uspp,                ONLY : nkb
    USE io_global,           ONLY : stdout
    USE wvfct,               ONLY : nbnd
    USE fft_base,             ONLY : dfftp
    USE realus,               ONLY : tabp, qpointlist
    USE control_kcw,          ONLY : read_unitary_matrix


    IMPLICIT NONE

    INTEGER, INTENT(IN) :: num_bands


    IF (read_unitary_matrix) THEN
      ALLOCATE(rho_bec(num_bands, num_bands, nkb, nkb))
      rho_bec = CMPLX(0.D0, 0.D0, kind=DP)
      ALLOCATE(rho_bec_opt(num_bands, num_bands, nkb, nkb))
      rho_bec_opt = CMPLX(0.D0, 0.D0, kind=DP)
    END IF
    WRITE(stdout, '(5x,A,I4)') 'Using PAW or USSP: Allocating becpsi for nkb=', nkb
    CALL allocate_bec_type(nkb, nbnd, becpsi)
    CALL allocate_bec_type(nkb, nbnd, becphi)   

    !! Initialize the real-space augmentation charge
    CALL qpointlist(dfftp, tabp) 

  END SUBROUTINE allocate_bec_var

END MODULE two_body_int

