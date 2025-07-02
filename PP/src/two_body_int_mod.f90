MODULE two_body_int
  
  USE kinds,              ONLY : DP
  USE noncollin_module,     ONLY : npol

  IMPLICIT NONE
  COMPLEX(KIND=DP), PARAMETER :: ZERO = (0.D0, 0.D0)

  COMPLEX(DP), ALLOCATABLE :: rhowann(:, :, :, :)
  !! The periodic part of the Wannier orbital density rho_q(r)
  COMPLEX(DP), ALLOCATABLE :: rho_ks(:, :, :, :)
  !! The orbital density rho_q(r) in KS gauge, in real space

CONTAINS
  ! Procedures and functions go here
  ! Copyright (C) 2001-2021 Quantum ESPRESSO group
  ! This file is distributed under the terms of the
  ! GNU General Public License. See the file `License'
  ! in the root directory of the present distribution,
  ! or http://www.gnu.org/copyleft/gpl.txt .
    
    
  SUBROUTINE one_center_int(becpsi, iq, i_wann, j_wann, a_wann, b_wann, num_bands,one_center_integral)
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

      
      IMPLICIT NONE

      INTEGER, INTENT(IN) :: iq
      INTEGER, INTENT(IN) :: i_wann, j_wann, a_wann, b_wann
      !! band indexes
      TYPE(bec_type) :: becpsi 
      !! \(\langle\beta|\phi\rangle\)
      
      COMPLEX(DP), INTENT(OUT):: one_center_integral (:)

      ! ... local variables
      INTEGER, INTENT(IN) :: num_bands
      INTEGER :: num_wann
      INTEGER :: np, na
      INTEGER :: lh, mh, ch, dh
      !indexes of the AE wave functions
      INTEGER :: l_kb, m_kb, c_kb, d_kb, lmcd0
  
      ! compute <beta_I|psi_j,k+q> for the entire 
      ! de-symmetrized k+q grid by rotating the ones from the irreducible wedge
      !NEEDED????
      !CALL rotate_becxx( nkqs, index_xk, index_sym, xkq_collect )

      ! compute the integral of the all-electron wfns = K_ijlk : Eq. 33 Ref. 1 
      CALL PAW_init_fock_kernel() 


      num_wann = num_bands

      !Add computation of k+q and p'+q for becpsi 
      !Rotate with U_mat (Wannier functions): U^*_in * becpsi(k,n) * becpsi(k+q,m) U_am

        DO np = 1, ntyp
        ! loop over the atomic types
          IF ( upf(np)%tpawp ) THEN
            DO na = 1, nat
            ! loop over the atoms
            IF (ityp(na)==np) THEN
              lmcd0 = ofsbeta(na)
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
                      ! Eq. 32 and 42 Ref. 1  (here I rename the indexes: K_ijlk --> K_lmcd, see also Overleaf):
                      one_center_integral(:) = one_center_integral(:) + 0.5_dp * ke(np)%k(lh,mh,ch,dh) &
                                     * CONJG(becphi%k(l_kb,i_wann)) * becpsi%k(m_kb,a_wann) & ! \rho_ik eq. 31 ref. 1
                                     * CONJG(becphi%k(c_kb,j_wann)) * becpsi%k(d_kb,b_wann)   ! \rho_lj eq. 31 ref. 1
                                     * CONJG(becphi%k(l_kb,i_wann)) * becpsi%k(m_kb,a_wann) & ! \rho_ik eq. 31 ref. 1
                                     * CONJG(becphi%k(c_kb,j_wann)) * becpsi%k(d_kb,b_wann)   ! \rho_lj eq. 31 ref. 1
                      !
                    ENDDO !ih, ukb
                  ENDDO !jh, okb
                ENDDO !lh, jkb
              ENDDO !kh, ikb
              !
            END IF
            ENDDO ! nat
          END IF 
        ENDDO
      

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
      USE fft_base,             ONLY : dffts
      USE klist,                ONLY : nkstot
      USE lsda_mod,             ONLY : nspin
      USE noncollin_module,     ONLY : nspin_mag
      USE fft_interfaces,       ONLY : fwfft
      USE gvecs,                ONLY : ngms
      USE cell_base,            ONLY : omega
      !local number of smooth G-vectors
      USE wvfct,                ONLY : npwx
      !npwx: maximum number of PW for wavefunctions
      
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
      
      COMPLEX(DP)               :: aux(dffts%nnr)
      ! ... auxiliary vectors
      !quantities needed for computing bare_pot for (rho_bj)*
      !
      COMPLEX(DP), ALLOCATABLE     :: rhog_ia_wann(:,:), rhog_bj_wann(:,:)
      ! ... periodic part of wannier density in G-space
      COMPLEX(DP), ALLOCATABLE     :: delta_vg(:,:)
      ! ... perturbing potential [f_hxc(r,r') x wann(r')] in G-space
      COMPLEX(DP), ALLOCATABLE     :: delta_vg_(:,:)
      ! ... perturbing potential [f_hxc(r,r') x wann(r')] in G-space without g=0 contribution
      COMPLEX(DP), ALLOCATABLE     :: vh_rhog(:)
      ! ... Hartree perturbing potential [f_h(r,r') x wann(r')] in G-space
      COMPLEX(DP), ALLOCATABLE     :: delta_vr(:,:)
      ! ... perturbing potential [f_hxc(r,r') x wann(r')] in r-space
      COMPLEX(DP), ALLOCATABLE     :: delta_vr_(:,:)
      ! ... perturbing potential [f_hxc(r,r') x wann(r')] in r-space without g=0 contribution
      COMPLEX(DP), ALLOCATABLE     :: rhor(:,:)
      ! ... periodic part of wannier density in r-space
      INTEGER                      :: is
      !INTEGER                      :: spin_index
!
      COMPLEX(DP) , INTENT(OUT)    :: pw_integral(:)
      
      nrho=1
      ip=1
      !set num_wann equal to the specified number of bands
      num_wann = num_bands

      !  ... Allocate relevant quantities ...
      !!! PROBABLY THIS IS TOO MUCH TIME INSIDE THE LOOP (ALLOCATE AND DEALLOCATE)  
      ! 
      ALLOCATE(rhog_ia_wann(ngms,nrho))
      ALLOCATE(rhog_bj_wann(ngms,nrho))
      ALLOCATE(delta_vg(ngms,nspin_mag))
      ALLOCATE(delta_vg_(ngms,nspin_mag))
      ALLOCATE(vh_rhog(ngms))
      ALLOCATE(delta_vr(dffts%nnr,nspin_mag))
      ALLOCATE(delta_vr_(dffts%nnr,nspin_mag))
      ALLOCATE(rhor(dffts%nnr,nrho))

      delta_vg(:,:) = ZERO
      rhog_bj_wann(:,:) = ZERO
      delta_vg_(:,:)  = ZERO
      vh_rhog(:)      = ZERO

      IF (nrho==4) THEN
        CALL errore('output_coulomb', 'non-collinear not implemented &
          for coulomb matrix elements.', 1)
      END IF

      !we are already inside a loop over q points (see eq. 26, 28) in Ref.1
      !we are already inside a loop over wannier bands

      nqstot = nkstot/nspin

      ! No SYMM  ! CHECK nspin??? 
      !iq_ibz = iq
      weight_q = 1.D0/nqstot

      rhor(:,ip) = rhowann(:,i_wann,a_wann,ip) 
      ! transform rho_r to G-space
      aux(:) = rhor(:,ip)/omega
      CALL fwfft ('Rho', aux, dffts)  
      rhog_ia_wann(:,ip) = aux(dffts%nl(:))
      
      ! compute the wannier density in G-space
      rhor(:,ip) = rhowann(:,b_wann,j_wann,ip)

      !2) use rhowann in subroutine bare_pot to get rhog (wannier density in G-space) and delta_vg (perturbing potential in G-space)
      !TODO: remove the xc contribution the pot,check the divergence at g=0 
      CALL bare_pot ( rhor, rhog_bj_wann, vh_rhog, delta_vr, delta_vg, iq, delta_vr_, delta_vg_) 

      !write to stdout the sum of delta_vg 1st component
      IF (i_wann == j_wann .AND. a_wann == b_wann .AND. b_wann == a_wann) THEN
        WRITE(stdout, '(  8X, "The sum of delta_vg is ", 3F12.7)') SUM( REAL(delta_vg(:,1)) )
        WRITE(stdout, '(  8X, "The sum of rho_g is ", 3F12.7)') SUM( REAL(rhog_ia_wann(:,1)) )
      END IF 
      !3) multiply in G-space rho and delta_V to get V bare by summing over G 
      DO is = 1, nspin_mag !one for spin component, other for non spin component
        ! do not taken into account different spin correctly !!!! 
        pw_integral(is) = weight_q * omega * SUM( CONJG(delta_vg (:,is)) * rhog_ia_wann(:,ip))  
      ENDDO

      DEALLOCATE(rhog_bj_wann)
      DEALLOCATE(rhog_ia_wann)
      DEALLOCATE(delta_vg)
      DEALLOCATE(delta_vg_)
      DEALLOCATE(vh_rhog)
      DEALLOCATE(delta_vr)
      DEALLOCATE(delta_vr_)
      DEALLOCATE(rhor)

  END SUBROUTINE pw_int

  SUBROUTINE build_rhowann (iq, num_bands)
      ! This subroutine builds the wannier density in r-space
      ! rho_ia_q(r) = \sum_k u^*_{k,i}(r) u_{k+q,a}(r)= sum_k [ evc_k,v(r)* evc_k+q,v(r)] 
      ! for each q point in the main loop  
      ! See eq. (14) in Ref. 1
      
      USE kinds,       ONLY : DP
      USE lsda_mod,             ONLY : nspin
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
      USE gvecs,                ONLY : ngms
      !local number of smooth G-vectors
      USE cell_base,             ONLY : at
      USE wvfct,                ONLY : npwx, nbnd
      !npwx: maximum number of PW for wavefunctions

      IMPLICIT NONE
      INTEGER, INTENT(IN) :: iq
      !! index of q points in the BZ,
      LOGICAL   :: exst, exst_mem
      INTEGER :: num_bands
      INTEGER  :: nqs
      REAL(DP) :: xq(3)
      INTEGER   :: lrwfc
      INTEGER :: igk_k_all(npwx,nkstot), ngk_all(nkstot) 
      ! index of G corresponding to a given index of k+G, ! number of plane waves for each k point
      ! rho_ia_q , Eq. (15)  
      
      !could add non-collinear case (not for now)
      nkstot_eff = nkstot/nspin
      nrho = 1
      nqs = nkstot_eff
      ! number of q points in the BZ
      
      num_wann = nbnd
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
      

      CALL rho_of_q_2ind(ngk_all, igk_k_all)
      ! Compute the peridic part rho_q(r) of the wannier density rho(r)
      ! rho(r)   = \sum_q exp[iqr]rho_q(r)
      ! NB: here we use 2 indexes to compute the rho_q(r) in the 1BZ
    
  
  END SUBROUTINE build_rhowann

  SUBROUTINE rho_of_q_2ind(ngk_all, igk_k_all)
    !! This sunroutine compute the periodic part of the Wannier density rho_q(r)
    !! rho(r) = \sum_q exp[iqr]rho_q(r) 
    !! rho_q(r) = \sum_k u^*_{k,n}(r) u_{k+q,n}(r)
    !! The k+q is rewritten as p+G with p in the 1BZ, then u_{k+q,n}(r) = u_p(r)exp{-iGr}
    ! Taken from KCW/src/rho_of_q.f90
    !
    USE kinds,                ONLY : DP
    USE fft_base,             ONLY : dffts
    USE fft_wave,             ONLY : invfft_wave
    USE fft_interfaces,       ONLY : invfft
    USE klist,                ONLY : nkstot, xk, igk_k, ngk, nks
    USE mp,                   ONLY : mp_sum
    USE control_kcw,          ONLY : evc0, iuwfc_wann, iuwfc_wann_allk, spin_component, num_wann, kcw_iverbosity
    USE buffers,              ONLY : get_buffer
    USE wvfct,                ONLY : npwx !, wg
    USE noncollin_module,     ONLY : npol,nspin_mag
    USE control_kcw,          ONLY : map_ikq, shift_1bz, nrho
    USE cell_base,            ONLY : at
    USE mp_pools,             ONLY : inter_pool_comm
    USE lsda_mod,             ONLY : lsda, current_spin, isk, nspin
    USE io_global,            ONLY : stdout
    ! USE mp_world,             ONLY : mpime
    ! 
    !
    IMPLICIT NONE
    ! 
    INTEGER :: ik, ikq, npw_k, npw_kq, ig
    !! Counter for the k/q points in the BZ, total number of q points and number of pw for a given k (k+q) point
    !
    INTEGER :: nband, mband, lrwfc, nkstot_eff, dim_ks
    !! Band counter, buffer size, effective number of k points
    !
    
    COMPLEX(DP) ::  evc0_kq(npwx*npol, nbnd)
    COMPLEX(DP) ::  evc0_kq(npwx*npol, nbnd)
    !! Auxiliary vector to store the wfc at k+q
    !
    REAL(DP) :: g_vect(3), xk_(3)
    !! G vector that shift the k+q inside the 1BZ, coordinates of the k point
    !
    
    COMPLEX(DP) :: evc_k_g (npwx*npol), evc_k_r (dffts%nnr,npol), phase(dffts%nnr)
    !! Auxiliary wfc in reciprocal and real space, the phase associated to the hift k+q-> k'
    !
    COMPLEX(DP) :: evc_kq_g (npwx*npol), evc_kq_r (dffts%nnr,npol)
    !! Auxiliary wfc in reciprocal and real space
    !
    COMPLEX(DP) :: rho_ks_nm(dffts%nnr, npol), rho_aug_nm(dffts%nnr, npol)
    !! The plane-wave part of rho_q in KS basis, the augmentation rho_q in KS basis

    INTEGER, EXTERNAL :: global_kpoint_index
    !! The global index of k-points
    !
    INTEGER :: global_ik, ik_eff, ip
    INTEGER, INTENT(IN) :: igk_k_all(:,:), ngk_all(:)  
    ! index of G corresponding to a given index of k+G, number of plane waves for each k point
    !
    TYPE(bec_type)      :: becphi, becpsi
    
    CALL start_clock ( 'rho_of_q' )
    IF (nspin == 4) THEN
      nkstot_eff = nkstot
    ELSE
      nkstot_eff = nkstot/nspin
    ENDIF
    if (kcw_iverbosity .gt. 1) WRITE(stdout,'(/,5X, "INFO: Computing density with 2 indexes")')
    
    IF (allocated(rhowann)) rhowann = ZERO

  
  
    DO ik = 1, nks
      ! CHECK: Need to understand/think more about pool parallelization
      ! what happen if k+q is outside the pool??
      ! Some problem in EXX (have a look to /PW/src/exx.f90 exx_grid_init)
      ! Solved for now with WFs Broadcast (See bcast_wfc.f90) 
      !
      IF ( lsda ) current_spin = isk(ik)
      IF ( lsda .AND. current_spin /= spin_component) CYCLE
      !
      xk_ = xk(:,ik)
      CALL cryst_to_cart(1, xk_, at, -1)
      !

      global_ik = global_kpoint_index (nkstot,ik)
      global_ik = global_ik - (spin_component -1)*nkstot_eff
      lrwfc = num_wann*npwx*npol
      CALL get_buffer ( evc0, lrwfc, iuwfc_wann, ik )
      !! ... Retrive the ks function (in the KS Gauge)
      npw_k = ngk(ik)

      IF (okvan .or. okpaw) THEN
          !! compute becphi for k <beta|phi,k> for all band and beta 
          CALL compute_becpsi (npw_k, igk_k(:,ik), ik, evc0, becphi)
      ENDIF 
      npw_k = ngk(ik)

      IF (okvan .or. okpaw) THEN
          !! compute becphi for k <beta|phi,k> for all band and beta 
          CALL compute_becpsi (npw_k, igk_k(:,ik), ik, evc0, becphi)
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
          CALL compute_becpsi (npw_kq, igk_k_all(:,iq), ikq, evc0_kq, becpsi)
      ENDIF 

      npw_kq = ngk_all(ikq)

      IF (okvan .or. okpaw) THEN
          !! compute becpsi for k+q <beta|phi,k+q> for all band and beta 
          CALL compute_becpsi (npw_kq, igk_k_all(:,iq), ikq, evc0_kq, becpsi)
      ENDIF 

      dim_ks = nbnd
      
      DO nband = 1, dim_ks
        !npw_k = ngk(ik)
        evc_k_g(:) =  evc0(:,nband)
        evc_k_r(:,:) = ZERO
          
        CALL invfft_wave (npwx, npw_k, igk_k (:,ik), evc_k_g , evc_k_r )
        !!The wfc in R-space at k
        !npw_k = ngk(ik)
        evc_k_g(:) =  evc0(:,nband)
        evc_k_r(:,:) = ZERO
          
        CALL invfft_wave (npwx, npw_k, igk_k (:,ik), evc_k_g , evc_k_r )
        !!The wfc in R-space at k
        DO mband = 1, dim_ks
          !npw_kq = ngk_all(ikq)
          evc_kq_g (:)= evc0_kq(:,mband)
          evc_kq_r(:,:) = ZERO 

          evc_kq_r(:,:) = ZERO 

          CALL invfft_wave (npwx, npw_kq, igk_k_all(:,ikq), evc_kq_g , evc_kq_r )
            ! ... The wfc in R-space at k' <-- k+q where k' = (k+q)-G_bar
            ! ... evc_k+q(r) = sum_G exp[iG r] c_(k+q+G) = sum_G exp[iG r] c_k'+G_bar+G 
            !            = exp[-iG_bar r] sum_G' exp[iG'r] c_k'+G' = exp[-iG_bar r] *evc_k'(r)
          
          DO ip = 1,npol  
            rho_ks_nm(:, ip) = conjg(evc_k_r (:,ip)) * evc_kq_r(:,ip) * phase(:)/(nkstot_eff)
            IF (okvan .or. okpaw) THEN
              !! Add the augmentation charge to the KS density for band n,m
              CALL addus_r (rho_ks_nm, becphi%k(:,nband), becpsi%k(:,mband), phase)
              !! Add the augmentation charge to the KS density for band n,m
              CALL addus_r (rho_ks_nm, becphi%k(:,nband), becpsi%k(:,mband), phase)
            ENDIF

          ENDDO 
          ! ... The ks-orbital density in real space
          ! ... rho_q(r) = sum_k [ evc_k,v(r)* evc_k+q,v(r)] = sum_k [ evc_k,v(r)* evc_k',v(r) exp[-iG_bar r]]     
          CALL rotate_rho_ks(ik, ikq, rho_ks_nm, nband, mband) 
          ! ... Rotate the KS density in r-space to the Wannier Gauge  
          ! ... Rotate the KS density in r-space to the Wannier Gauge  

        ENDDO ! mband
      ENDDO ! nbands
      ! 
    ENDDO ! kpoints
    !
    CALL mp_sum( rhowann, inter_pool_comm )
    ! ... Sum up the results over k point in different pools
    !
    CALL stop_clock ('rho_of_q')
    !

  END SUBROUTINE rho_of_q_2ind

  SUBROUTINE rotate_rho_ks (ik, ikq, rho_ks_nm, nband, mband )
      ! This subroutine rotates the KS density in r-space to Wannier Gauge
      !! It uses the unitary matrix read in read_wannier.f90
      !! The unitary matrix U are stored in unimatrx, unimatrx_opt (if disentangle).
      !! U(i,j) = <KS_i|wann_j> 
    
    USE kinds,                 ONLY : DP
    USE io_global,             ONLY : stdout, ionode
    USE wvfct,                 ONLY : npw, nbnd, npwx, current_k
    USE lsda_mod,              ONLY : lsda, isk, nspin, current_spin
    USE noncollin_module,      ONLY : npol, nspin_lsda, nspin_mag
    USE klist,                 ONLY : ngk, xk, igk_k, nkstot, nks
    USE uspp,                  ONLY : nkb, vkb
    USE buffers,               ONLY : get_buffer, save_buffer
    USE control_kcw,           ONLY : read_unitary_matrix, spin_component, unimatrx, &
                                      unimatrx_opt, num_wann, has_disentangle, kcw_iverbosity

    IMPLICIT NONE
    
    INTEGER, INTENT(IN) :: ik,ikq 
    INTEGER :: n_orb, ik_eff, ikq_eff, nkstot_eff
    INTEGER :: lrwfc, global_ik, nbnd
    INTEGER, EXTERNAL :: global_kpoint_index
    INTEGER, INTENT(IN) :: nband, mband 
    INTEGER :: iband, j_bnd
    COMPLEX(DP), INTENT(IN) :: rho_ks_nm(:, :)

    num_wann = num_bands

    num_wann = num_bands
    
    IF (nspin == 4) THEN
      nkstot_eff = nkstot
    ELSE
      nkstot_eff = nkstot/nspin
    ENDIF 

    global_ik = global_kpoint_index(nkstot, ik)
    ik_eff = global_ik - (isk(ik)-1)*(nkstot_eff)
    ikq_eff = global_ik - (isk(ikq)-1)*(nkstot_eff) !! TO CHECK in case
        !! ... In PW the spin down are treatead as k points. In W90 I have only up or dw
        !! ... and ik run always from 1 to nkstot_eff (see read_wannier.f90). 
    dim_ks = nbnd

    IF ( .NOT. has_disentangle) dim_ks = num_wann
    
    ! We are already inside a loop over n,m and ik 
    ! Rotate rho : rho_ij = \sum_k \sum_nm conjg(U_ni) * rho_ks_nm * U_mj
    ! Disentangle matrix is identity if there is no disentangle
    DO jband = 1, num_wann
      DO iband = 1, dim_ks
      !
      rhowann(:, iband, jband, 1) = rhowann(:, iband, jband, 1) + conjg(unimatrx_opt(nband, iband, ik_eff)) &
                                      * rho_ks_nm(:,) * unimatrx_opt(mband, jband, ikq_eff)
      
      ENDDO
    ENDDO

    ! Rotate rho : rho_ij = \sum_k \sum_nm conjg(U_ni) * rho_ks_nm * U_mj
    DO jband = 1, num_wann
      DO iband = 1, num_wann
        !! Could change the loop order (nband and mband not efficient for unimatrx indexing)
        rhowann(:, iband, jband, 1) = rhowann(:, iband, jband, 1) + conjg(unimatrx(nband, iband, ik_eff)) &
                                      * rho_ks_nm * unimatrx(mband, jband, ikq_eff)
    
      ENDDO 
    ENDDO

    ! Not implemented the rotated occ matrix (done in KCW)

  END SUBROUTINE rotate_rho_ks

  SUBROUTINE addus_r( rho, becphi, becpsi, phase)
      !------------------------------------------------------------------------
      !! This routine adds to the charge density the part which is due to
      !! the US augmentation, in real space. 
      !! Input: rho_nm(r), becphi(:,n) at k and becpsi(:,m) at k+q 
      !! Input: rho_nm(r), becphi(:,n) at k and becpsi(:,m) at k+q 
      !! It uses the dense grid dfftp 
      !! Adapted from addusdens_r in realus.f90 
      !! Adapted from addusdens_r in realus.f90 
      !
      USE ions_base,        ONLY : nat, ityp
      USE uspp,             ONLY : okvan, nkb, ijtoh, ofsbetas
      USE uspp_param,       ONLY : upf, nh
      USE noncollin_module, ONLY : nspin_mag
      USE fft_rho,          ONLY : rho_r2g
      USE fft_base,         ONLY : dfftp
#if defined (__DEBUG)
      USE noncollin_module, ONLY : nspin_lsda
      USE constants,        ONLY : eps6
      USE klist,            ONLY : nelec
      USE cell_base,        ONLY : omega
      USE mp_bands,         ONLY : intra_bgrp_comm
      USE mp,               ONLY : mp_sum
      USE gvect,            ONLY : gstart
#endif
      !
      IMPLICIT NONE
      ! The charge density to be augmented (in G-space)
      COMPLEX(kind=dp), INTENT(inout) :: rho(dfftp%nnr,nspin_mag)

      COMPLEX(kind=dp), INTENT(IN) :: phase(:)
      ! phase factor for the k+q point, used to compute becpsi

      COMPLEX(kind=dp), INTENT(IN) :: phase(:)
      ! phase factor for the k+q point, used to compute becpsi
      !
      TYPE(bec_type), INTENT(IN) :: becphi, becpsi
      TYPE(bec_type), INTENT(IN) :: becphi, becpsi
      INTEGER  :: ia, nt, ir, irb, ih, jh, ijh, is, mbia
      REAL(kind=dp), ALLOCATABLE :: rhor(:,:)
      
      
#if defined (__DEBUG)
      CHARACTER(len=80) :: msg
      REAL(kind=dp) :: charge
#endif
      !
      !
      IF ( .not. okvan ) RETURN
      !
      CALL start_clock( 'addusdens' )
      !
      ALLOCATE( rhor(dfftp%nnr,nspin_mag))
      rhor(:,:) = 0.0_dp
      DO is = 1, nspin_mag
         !
         DO ia = 1, nat
            !
            mbia = tabp(ia)%maxbox
            IF ( mbia == 0 ) CYCLE
            !
            nt = ityp(ia)
            IF ( .not. upf(nt)%tvanp ) CYCLE
            !
            
            DO ih = 1, nh(nt)
               DO jh = ih, nh(nt)
                  ikb = ofsbeta(ia) + ih
                  jkb = ofsbeta(ia) + jh
                  DO ir = 1, mbia
                     irb = tabp(ia)%box(ir)
                     rhor(irb,is) = rhor(irb,is) + tabp(ia)%qr(ir,ijtoh(ih,jh,nt))* phase(:) *CONJG(becphi(ikb))*becpsi(jkb)
                     rhor(irb,is) = rhor(irb,is) + tabp(ia)%qr(ir,ijtoh(ih,jh,nt))* phase(:) *CONJG(becphi(ikb))*becpsi(jkb)
                     ! need to pass becphi and becpsi in KS indexes, at k and k+q points
                     ! becphi = <beta_i|phi_n> and becpsi = <beta_j|psi_m>
                  ENDDO
               ENDDO
            ENDDO
         ENDDO
         !
      ENDDO
      !
      !
      CALL rho_r2g( dfftp, rhor, rhog )
      rho(:,:) = rho(:,:) + rhog(1:dfftp%ngm,:)
      !
      DEALLOCATE( rhor, rhog )
#if defined (__DEBUG)
      !
      ! ... check the total charge (must not be summed on k-points)
      !
      IF ( gstart == 2) THEN
         charge = SUM(rho(1,1:nspin_lsda) )*omega
      ELSE
         charge = 0.0_dp
      ENDIF
      CALL mp_sum(  charge , intra_bgrp_comm )
      write (stdout,*) 'charge before rescaling ', charge
      IF ( abs(charge - nelec) > MAX(eps6,eps6*ABS(nelec)) ) THEN
         !
         ! ... the error on the charge is too large, stop and complain
         !
         WRITE (msg,'("expected ",f10.6,", found ",f10.6)') nelec, charge
         CALL errore( 'addusdens_r', 'WRONG CHARGE '//trim(msg)//&
              ': ions may be overlapping or increase ecutrho', 1 )
      ENDIF
      !
#endif
      CALL stop_clock( 'addusdens' )
      !
      RETURN
      !
  END SUBROUTINE addus_r

  SUBROUTINE compute_becpsi(npw, igk, ik, psi, becpsi )
      ! This subroutine computes the overlap between the projectors and the pseudo wavefunctions (PW part) : becpsi(nbeta,nbnd) for one k-point

      USE becmod,                 ONLY : bec_type, allocate_bec_type, &
                                          deallocate_bec_type, calbec
      USE uspp,                   ONLY : okvan,nkb,vkb
      !! nkb: total number of beta functions, vkb: all beta functions in reciprocal space
      USE uspp_init,              ONLY : init_us_2
      USE pw_restart_new,         ONLY : read_collected_wfc
      USE io_files,               ONLY : restart_dir
      USE wvfct,                  ONLY : nbnd, npwx, wg, current_k
      ! nbnd: num of bands, npwx: maximum number of PW for wavefunctions, current_k: the index of k-point under consideration
      USE gvect,                  ONLY : gstart
      USE wavefunctions,          ONLY : evc
      USE lsda_mod,               ONLY : lsda, current_spin, isk
      USE klist,                  ONLY : ngk, nks, xk, igk_k
      ! ngk: number of plane waves for each k point, nks: number of k points in this pool, xk: coordinates of k points, igk_k index of G corresponding to a given index of k+G

      IMPLICIT NONE
      
      INTEGER, INTENT(IN) :: ik, npw, igk(npw)
      !! \(\langle\beta|\phi\rangle\) only for this kpoint and this band
      TYPE(bec_type), INTENT(OUT) :: becpsi 
      COMPLEX(DP), INTENT(IN)  :: psi(:, :)      
      
      REAL(DP), INTENT(IN) :: x_k(3)
      !! k or k+q vector (2pi/a units)
      COMPLEX(DP), ALLOCATABLE :: vkb(:,:) ! |beta_I>


      ! compute the overlap between the projectors and the pseudo wavefunctions (PW part) : becpsi
      ALLOCATE( vkb(npw,nkb)  )
      !npw = ngk(ik)
      x_k(:) = xk(:,ik)
      ! prepare the |beta> function at k 
      CALL init_us_2( npw, igk, xkq, vkb )
      ! compute <beta_I|psi_j> at this k point, for all band and all projectors
      CALL calbec( npw, vkb, psi, becpsi, nbnd )

          
  END SUBROUTINE compute_becpsi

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
    COMPLEX(DP), INTENT(IN)      ::    Vintegral(:, :, :, :, :), total_integral(:, :, :, :, :) 
    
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
              WRITE(iun_coulomb, '(4I5, 3X, 2ES24.16)') j_bnd, i_bnd, b_bnd, a_bnd, &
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
              WRITE(iun_coulomb, '(4I5, 3X, 2ES24.16)') j_bnd, i_bnd, b_bnd, a_bnd, &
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


END MODULE two_body_int




SUBROUTINE addusxx_r( rho, becphi, becpsi )
    !------------------------------------------------------------------------
    !! This routine adds to the two wavefunctions density (in real space) 
    !! the part that is due to the US augmentation.  
    !! NOTE: the density in this case is NOT real and NOT normalized to 1, 
    !!       except when (bec-)\(\text{phi}\) and (bec-)\(\text{psi}\) are equal,
    !!       or with gamma tricks.
    !
    !! With gamma tricks: input rho must contain contributions from band 1
    !! in real part, from band 2 in imaginary part. Call routine twice:
    !
    !! * with \(\text{becphi}=\langle\beta|\phi(1)\rangle\) (real);
    !! * then with \(\text{becphi}=-i\langle\beta|\phi(2)\rangle\) (imaginary).
    !
    USE ions_base,        ONLY : nat, ityp
    USE cell_base,        ONLY : omega
    USE uspp,             ONLY : okvan, nkb, ijtoh, ofsbeta
    USE uspp_param,       ONLY : upf, nh
    USE realus,           ONLY : tabxx
    !
    IMPLICIT NONE
    !
    COMPLEX(DP), INTENT(INOUT) :: rho(:)
    !! charge density
    COMPLEX(DP), INTENT(IN) :: becphi(nkb)
    !! see main comment
    COMPLEX(DP), INTENT(IN) :: becpsi(nkb)
    !! see main comment
    !
    ! ... local variables
    !
    INTEGER :: ia, nt, ir, irb, ih, jh, mbia
    INTEGER :: ikb, jkb
    !
    IF ( .NOT. okvan ) RETURN
    !
    CALL start_clock( 'addusxx' )
    !
    DO ia = 1, nat
      !
      mbia = tabxx(ia)%maxbox
      IF ( mbia == 0 ) CYCLE
      !
      nt = ityp(ia)
      IF ( .NOT. upf(nt)%tvanp ) CYCLE
      !
      DO ih = 1, nh(nt)
        DO jh = 1, nh(nt)
          ikb = ofsbeta(ia) + ih
          jkb = ofsbeta(ia) + jh
          DO ir = 1, mbia
            irb = tabxx(ia)%box(ir)
            rho(irb) = rho(irb) + tabxx(ia)%qr(ir,ijtoh(ih,jh,nt)) &
                                  *CONJG(becphi(ikb))*becpsi(jkb)
          ENDDO
        ENDDO
  SUBROUTINE compute_becpsi(npw, igk, ik, psi, becpsi )
      ! This subroutine computes the overlap between the projectors and the pseudo wavefunctions (PW part) : becpsi(nbeta,nbnd) for one k-point

      USE becmod,                 ONLY : bec_type, allocate_bec_type, &
                                          deallocate_bec_type, calbec
      USE uspp,                   ONLY : okvan,nkb,vkb
      !! nkb: total number of beta functions, vkb: all beta functions in reciprocal space
      USE uspp_init,              ONLY : init_us_2
      USE pw_restart_new,         ONLY : read_collected_wfc
      USE io_files,               ONLY : restart_dir
      USE wvfct,                  ONLY : nbnd, npwx, wg, current_k
      ! nbnd: num of bands, npwx: maximum number of PW for wavefunctions, current_k: the index of k-point under consideration
      USE gvect,                  ONLY : gstart
      USE wavefunctions,          ONLY : evc
      USE lsda_mod,               ONLY : lsda, current_spin, isk
      USE klist,                  ONLY : ngk, nks, xk, igk_k
      ! ngk: number of plane waves for each k point, nks: number of k points in this pool, xk: coordinates of k points, igk_k index of G corresponding to a given index of k+G

      IMPLICIT NONE
      
      INTEGER, INTENT(IN) :: ik, npw, igk(npw)
      !! \(\langle\beta|\phi\rangle\) only for this kpoint and this band
      TYPE(bec_type), INTENT(OUT) :: becpsi 
      COMPLEX(DP), INTENT(IN)  :: psi(:, :)      
      
      REAL(DP), INTENT(IN) :: x_k(3)
      !! k or k+q vector (2pi/a units)
      COMPLEX(DP), ALLOCATABLE :: vkb(:,:) ! |beta_I>


      ! compute the overlap between the projectors and the pseudo wavefunctions (PW part) : becpsi
      ALLOCATE( vkb(npw,nkb)  )
      !npw = ngk(ik)
      x_k(:) = xk(:,ik)
      ! prepare the |beta> function at k 
      CALL init_us_2( npw, igk, xkq, vkb )
      ! compute <beta_I|psi_j> at this k point, for all band and all projectors
      CALL calbec( npw, vkb, psi, becpsi, nbnd )

          
  END SUBROUTINE compute_becpsi

  SUBROUTINE becpsi_init ()

    USE klist,              ONLY: nkstot, igk_k
    USE lsda_mod,           ONLY : nspin
    USE exx_base,           ONLY : becxx, store_becxx0
    USE becmod,              ONLY: allocate_bec_type
    USE exx_base,           ONLY: nkqs, index_sym, index_xk, xkq_collect
    
    
    INTEGER :: nks
    TYPE(bec_type), ALLOCATABLE :: becpsi(:)


    nks = nkstot/nspin 

    IF (.NOT. ALLOCATED(becpsi)) THEN
      ALLOCATE( becpsi(nks) )
      DO ik = 1,nks
        CALL allocate_bec_type( nkb, nbnd, becpsi(ik) )
      ENDDO
    ENDIF


    DO ik = 1,nqs

      CALL get_buffer ( evc0, lrwfc, iuwfc_wann, ik )
      
      npw = ngk(ik)

      CALL compute_becpsi ( npw, igk_k(:,ik), ik, psi, becpsi(ik) )

      CALL store_becxx0(ik, becpsi(ik))

    ENDDO

    ! For US/PAW only: compute <beta_I|psi_j,k+q> for the entire 
    ! de-symmetrized k+q grid by rotating the ones from the irreducible wedge
    !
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
    COMPLEX(DP), INTENT(IN)      ::    Vintegral(:, :, :, :, :), total_integral(:, :, :, :, :) 
    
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
              WRITE(iun_coulomb, '(4I5, 3X, 2ES24.16)') j_bnd, i_bnd, b_bnd, a_bnd, &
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
              WRITE(iun_coulomb, '(4I5, 3X, 2ES24.16)') j_bnd, i_bnd, b_bnd, a_bnd, &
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


END MODULE two_body_int

