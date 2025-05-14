MODULE two_body_int
  
  USE kinds,              ONLY : DP
  USE noncollin_module,     ONLY : npol

  IMPLICIT NONE
  COMPLEX(KIND=8), PARAMETER :: ZERO = (0.D0, 0.D0)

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
      
      COMPLEX(DP), INTENT(OUT):: one_center_integral (2)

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
                                    * CONJG(becpsi%k(l_kb,i_wann)) * becpsi%k(m_kb,a_wann) & ! \rho_ik eq. 31 ref. 1
                                    * CONJG(becpsi%k(c_kb,j_wann)) * becpsi%k(d_kb,b_wann)   ! \rho_lj eq. 31 ref. 1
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
  
  SUBROUTINE compute_becpsi(ik, becpsi, num_bands)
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
      
      INTEGER, INTENT(IN) :: ik, num_bands
      !! \(\langle\beta|\phi\rangle\) only for this kpoint and this band
      TYPE(bec_type), INTENT(OUT) :: becpsi 
      COMPLEX(DP):: psi(npwx*npol,num_bands)
      CHARACTER(LEN=256) :: dirname 
      INTEGER :: npw 

      ! compute the overlap between the projectors and the pseudo wavefunctions (PW part) : becpsi
      dirname = restart_dir()

      !CALL get_buffer ( psi, lrwfc, iuwfc_wann, ik )
      !! ... Retrive the ks function (in the Wannier Gauge)
      CALL read_collected_wfc ( dirname, ik, psi )
      npw = ngk(ik)
      ! prepare the |beta> function at k 
      CALL init_us_2( npw, igk_k(1,ik), xk(1,ik), vkb )
      ! compute <beta_I|psi_j> at this k point, for all band and all projectors
      CALL calbec( npw, vkb, psi, becpsi, num_bands )

          
  END SUBROUTINE compute_becpsi
  
  SUBROUTINE pw_int(iq, rhowann, i_wann, j_wann, a_wann, b_wann, num_bands, pw_integral)     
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
      COMPLEX(DP) :: rhowann(dffts%nnr, num_wann, num_wann, nrho)
      !! The periodic part of the wannier orbital density
      COMPLEX(DP)                  :: IMAG = (0.D0,1.D0)
      INTEGER, INTENT(IN)          :: i_wann, j_wann, a_wann, b_wann
      !indexes of wannier function
      !
      INTEGER, INTENT(IN) :: num_bands
      REAL(DP)       :: weight_q 
      INTEGER                      :: ip
      ! index of nrho to loop over
      INTEGER                      :: ir
      !index of thhe R vector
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
      INTEGER                      :: lrrho
      INTEGER                      :: is, is_, is1
      !INTEGER                      :: spin_index
!
      COMPLEX(DP) , INTENT(OUT)                    :: pw_integral(2)
      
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

      IF (nrho==4) THEN
        CALL errore('output_coulomb', 'non-collinear not implemented &
          for coulomb matrix elements.', 1)
      END IF

      !1) take rhowann in r-space
      ! Compute rho_q(r) = \sum_k u^*_{k,a}(r) u_{k+q,i}(r)= sum_k [ evc_k,v(r)* evc_k+q,v(r)] 
      ! for a single q point in the main loop
      ! See eq. (14) in Ref. 1
      !CALL build_rhowann(rhowann, iq)
      
      !we are already inside a loop over q points (see eq. 26, 28) in Ref.1
      !we are already inside a loop over wannier bands
        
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

      !3) multiply in G-space rho and delta_V to get V bare by summing over G 
      DO is = 1, 2 !one for spin component, other for non spin component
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

  SUBROUTINE build_rhowann (rhowann, iq, num_bands)
      ! This subroutine builds the wannier density in r-space
      ! rho_ia_q(r) = \sum_k u^*_{k,i}(r) u_{k+q,a}(r)= sum_k [ evc_k,v(r)* evc_k+q,v(r)] 
      ! for each q point in the main loop  
      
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
      USE cell_base,             ONLY : at
      !local number of smooth G-vectors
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
      COMPLEX (DP) :: rhowann(dffts%nnr, num_bands, num_bands, nrho) 
      ! rho_ia_q , Eq. (15)  
      
      !could add non-collinear case (not for now)
      nkstot_eff = nkstot/nspin
      nrho = 1
      nqs = nkstot_eff
      ! number of q points in the BZ
      
      num_wann = num_bands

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
        !
      CALL compute_map_ikq_single (iq)
      ! The map to identify which k point in the 1BZ corresponds to k+q and the G vector that produce the mapping
      ! The results are stored in the global variable map_ikq and shift_1bz (used inside rho_of_q) 
      ! can (should) be moved inside rho_of_q ( )
      
      !rhowann(:,:,:,:)=ZERO
      !! Initialize the periodic part of the wannier orbtal density at this q

      CALL rho_of_q_2ind(rhowann, ngk_all, igk_k_all)
      ! Compute the peridic part rho_q(r) of the wannier density rho(r)
      ! rho(r)   = \sum_q exp[iqr]rho_q(r)
      ! NB: here we use 2 indexes to compute the rho_q(r) in the 1BZ
    
  
  END SUBROUTINE build_rhowann

  SUBROUTINE rho_of_q_2ind(rhowann, ngk_all, igk_k_all)
    !! This sunroutine compute the periodic part of the Wannier density 
    !! rho(r) = \sum_q exp[iqr]rho_q(r) 
    !! rho_q(r) = \sum_k u^*_{k,n}(r) u_{k+q,n}(r)
    !! The k+q is rewritten as p+G with p in the 1BZ, then u_{k+q,n}(r) = u_p(r)exp{-iGr}
    ! Taken from KCW/src/rho_of_q.f90
    !
    USE kinds,                ONLY : DP
    USE fft_base,             ONLY : dffts
    USE fft_wave,             ONLY : invfft_wave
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
    INTEGER :: ik, ikq, npw_k, npw_kq
    !! Counter for the k/q points in the BZ, total number of q points and number of pw for a given k (k+q) point
    !
    INTEGER :: iband, jband, lrwfc, nkstot_eff
    !! Band counter, buffer size, effective number of k points
    !
    COMPLEX(DP) :: rhowann(dffts%nnr, num_wann, num_wann, nrho)
    !! The periodic part of the wannier orbital density
    !
    COMPLEX(DP) ::  evc0_kq(npwx*npol, num_wann)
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
    INTEGER, EXTERNAL :: global_kpoint_index
    !! The global index of k-points
    !
    INTEGER :: global_ik, ik_eff, ip
    INTEGER, INTENT(IN) :: &
        igk_k_all(npwx,nkstot),&    ! index of G corresponding to a given index of k+G
        ngk_all(nkstot)             ! number of plane waves for each k point
    !
    
    !  
    CALL start_clock ( 'rho_of_q' )
    IF (nspin == 4) THEN
      nkstot_eff = nkstot
    ELSE
      nkstot_eff = nkstot/nspin
    ENDIF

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
      !! ... Retrive the ks function (in the Wannier Gauge)
      !
      ikq = map_ikq(global_ik)
      g_vect(:) = shift_1bz(:,global_ik)
      !! ... The index ikq in the 1BZ corresponding at the k+q, and the vector G_bar defining the shift 
      !! ... xk(:,ikq)+G_bar = xk(:,k+q)
      !! ... see compute_map_ikq_single.f90
      !
      !
      phase(:) = 0.D0
      CALL calculate_phase(g_vect, phase) 
      !! ... Calculate the phase associated to the k+q-> ikq map: exp[ -i(G_bar * r) ]
      !
      lrwfc = num_wann * npwx * npol
      CALL get_buffer ( evc0_kq, lrwfc, iuwfc_wann_allk, ikq )
      !! ... Retrive the ks function (in the Wannier Gauge): 
      !

      if (kcw_iverbosity .gt. 1) WRITE(stdout,'(/,5X, "INFO: Computing density with 2 indexes")')

      DO iband = 1, num_wann
        npw_k = ngk(ik)
        evc_k_g(:) =  evc0(:,iband)
        evc_k_r(:,:) = ZERO
        CALL invfft_wave (npwx, npw_k, igk_k (:,ik), evc_k_g , evc_k_r )
        
        !! ... The wfc in R-space at k

        DO jband = 1, num_wann
          
          npw_kq = ngk_all(ikq)
          evc_kq_g (:)= evc0_kq(:,jband)
          evc_kq_r(:,:) = ZERO

          CALL invfft_wave (npwx, npw_kq, igk_k_all(:,ikq), evc_kq_g , evc_kq_r )
          
          ! ... The wfc in R-space at k' <-- k+q where k' = (k+q)-G_bar
          ! ... evc_k+q(r) = sum_G exp[iG r] c_(k+q+G) = sum_G exp[iG r] c_k'+G_bar+G 
          !            = exp[-iG_bar r] sum_G' exp[iG'r] c_k'+G' = exp[-iG_bar r] *evc_k'(r)
          ip =1 
          !DO ip = 1,npol  
          rhowann(:,iband,jband, 1) = rhowann(:,iband,jband, 1) + conjg(evc_k_r(:,ip))*evc_kq_r(:,ip)*phase(:)/(nkstot_eff)
              !*wg(iband,ik)
          !END DO 
          ! IF (nspin_mag==4) THEN
          !   rhowann(:,iband, jband, 2) = rhowann(:,iband,jband, 2) + (conjg(evc_k_r(:,1))*evc_kq_r(:,2)+conjg(evc_k_r(:,2)) &
          !           *evc_kq_r(:,1))*phase(:)/(nkstot_eff) !*wg(iband,ik)
          !   rhowann(:,iband, jband, 3) = rhowann(:,iband,jband, 3) + CMPLX(0.D0,1.D0, kind=DP) &
          !           *(conjg(evc_k_r(:,2))*evc_kq_r(:,1)-conjg(evc_k_r(:,1)) *evc_kq_r(:,2))*phase(:)/(nkstot_eff) !*wg(iband,ik)
          !   rhowann(:,iband, jband, 4) = rhowann(:,iband,jband, 4) + (conjg(evc_k_r(:,1))*evc_kq_r(:,1)-conjg(evc_k_r(:,2)) &
          !           *evc_kq_r(:,2))*phase(:)/(nkstot_eff) !*wg(iband,ik)
          ! END IF
          ! ... The periodic part of the wannier-orbital density in real space
          ! ... rho_q(r) = sum_k [ evc_k,v(r)* evc_k+q,v(r)] = sum_k [ evc_k,v(r)* evc_k',v(r) exp[-iG_bar r]]
          ! 
        ENDDO ! jband
      ENDDO ! ibands
      ! 
    ENDDO ! kpoints
    !
    CALL mp_sum( rhowann, inter_pool_comm )
    ! ... Sum up the results over k point in different pools
    !
    
    ! ... Deallocate the auxiliary wfns
    CALL stop_clock ('rho_of_q')
    !

  END SUBROUTINE rho_of_q_2ind
    
    
END MODULE two_body_int
  