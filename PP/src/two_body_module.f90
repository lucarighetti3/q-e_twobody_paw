MODULE two_body_integrals_paw
  
  USE kinds,              ONLY : DP
  USE noncollin_module,     ONLY : npol

  IMPLICIT NONE

    CONTAINS
        ! Procedures and functions go here
        ! Copyright (C) 2001-2021 Quantum ESPRESSO group
        ! This file is distributed under the terms of the
        ! GNU General Public License. See the file `License'
        ! in the root directory of the present distribution,
        ! or http://www.gnu.org/copyleft/gpl.txt .
    
    
        SUBROUTINE one_center_int(becpsi, a_bnd, b_bnd, c_bnd, d_bnd, one_center_integral)
            ! This subroutine calculates the one-center integral of the two-body system
            ! We calculate it in the KS or WF basis? 
    
            USE ions_base,          ONLY : nat, ityp, ntyp => nsp
            !! ityp( i ) : the type of i-th atom in stdin, nsp  : number of species
            USE uspp_param,         ONLY : nh, upf 
            !! nh: number of beta functions, with angular parts, per atomic type, upf : structure contains all info on atomic pseudopotential parameters
            USE uspp,               ONLY : nkb, ofsbeta  
            !! nkb: total number of beta functions, with struct.fact., ! ofsbeta: first beta (index in the solid) for each atom 
            USE io_global,          ONLY : stdout, ionode, ionode_id
            USE paw_variables,      ONLY : okpaw
            USE paw_exx,            ONLY : PAW_init_fock_kernel
            USE paw_onecenter,      ONLY: PAW_h_potential
            USE paw_exx,            ONLY: PAW_rho_lm_ij
    
            
            IMPLICIT NONE
    
            INTEGER, INTENT(IN) :: a_bnd, b_bnd, c_bnd, d_bnd
            !! band indexes
            TYPE(bec_type), INTENT(IN) :: becpsi
            !! \(\langle\beta|\phi\rangle\)
            
            COMPLEX(DP), INTENT(OUT):: one_center_integral
    
            ! ... local variables
            INTEGER :: num_bands
            INTEGER :: np, na
            INTEGER :: ih, jh, kh, lh
            INTEGER :: ikb, jkb, okb, ukb, ijkb0
        
            ! compute <beta_I|psi_j,k+q> for the entire 
            ! de-symmetrized k+q grid by rotating the ones from the irreducible wedge
            !NEEDED????
            CALL rotate_becxx( nkqs, index_xk, index_sym, xkq_collect )
            ! compute the integral of the all-electron wfns = K_ijlk : Eq. 33 Ref. 1 
            CALL PAW_init_fock_kernel() 
    
            IF(ionode) THEN
                !
                DO np = 1, ntyp
                  ONLY_FOR_PAW : &
                  IF ( upf(np)%tpawp ) THEN
                    DO na = 1, nat
                    IF (ityp(na)==np) THEN
                      ijkb0 = ofsbeta(na)
                      !
                      DO lh = 1, nh(np)
                        lkb = ijkb0 + lh
                        DO kh = 1, nh(np)
                          kkb = ijkb0 + kh
                          DO jh = 1, nh(np)
                            jkb = ijkb0 + jh
                            DO ih = 1, nh(np)
                              ikb = ijkb0 + ih
                              ! Eq. 32 and 42 Ref. 1  :
                              one_center_integral = one_center_integral + 0.5_dp * ke(np)%k(ih,jh,lh,kh) &
                                            * CONJG(becpsi(ikb,a_bnd)) * becpsi(kkb,b_bnd) & ! \rho_ik eq. 31 ref. 1
                                            * becphi(jkb,c_bnd) * CONJG(becphi(lkb,d_bnd))   ! \rho_lj eq. 31 ref. 1
                              !
                            ENDDO !ih, ukb
                          ENDDO !jh, okb
                        ENDDO !lh, jkb
                      ENDDO !kh, ikb
                      !
                    END IF
                    ENDDO ! nat
                  END IF &
                  ONLY_FOR_PAW 
                ENDDO
            
                ENDIF !ionode
    
    
        END SUBROUTINE one_center_int
        
        SUBROUTINE compute_becpsi(ik, becpsi)
            ! This subroutine computes the overlap between the projectors and the pseudo wavefunctions (PW part) : becpsi(nbeta,nbnd) for one k-point
    
            USE becmod,                 ONLY : bec_type, allocate_bec_type, &
                                               deallocate_bec_type, calbec
            USE uspp,                   ONLY : okvan,nkb,vkb
            !! nkb: total number of beta functions, vkb: all beta functions in reciprocal space
            USE uspp_init,              ONLY : init_us_2
            USE pw_restart_new,       ONLY : read_collected_wfc
            USE wvfct,                  ONLY : nbnd, npwx, wg, current_k
            ! nbnd: num of bands, npwx: maximum number of PW for wavefunctions, current_k: the index of k-point under consideration
            USE gvect,                  ONLY : gstart
            USE wavefunctions,          ONLY : evc
            USE lsda_mod,               ONLY : lsda, current_spin, isk
            USE klist,                  ONLY : ngk, nks, xk, igk_k
            ! ngk: number of plane waves for each k point, nks: number of k points in this pool, xk: coordinates of k points, igk_k index of G corresponding to a given index of k+G
    
            IMPLICIT NONE
            
            INTEGER, INTENT(IN) :: ik
            !! \(\langle\beta|\phi\rangle\) only for this kpoint and this band
            TYPE(bec_type), INTENT(OUT) :: becpsi 
            COMPLEX(DP):: psi(npwx*npol,nbnd)
            INTEGER :: npw, ibnd
    
            ! compute the overlap between the projectors and the pseudo wavefunctions (PW part) : becpsi
            
            CALL read_collected_wfc ( restart_dir(), ik, psi )
            npw = ngk(ik)
            ! prepare the |beta> function at k+q (?)
            CALL init_us_2( npw, igk_k(1,ik), xk(:,ik), vkb )
            ! compute <beta_I|psi_j> at this k+q point, for all band and all projectors
            CALL calbec( npw, vkb, psi, becpsi, nbnd )
    
               
        END SUBROUTINE compute_becpsi
        
        SUBROUTINE pw_int(a_bnd, b_bnd, c_bnd, d_bnd)     
            ! This subroutine calculates the plane wave integral of the two-body system
            ! We calculate it in the WF basis at R=0 
    
            USE kinds,       ONLY : DP
            USE control_kcw,          ONLY : nqstot, tmp_dir_save, num_wann, nrho
            USE control_kcw,          ONLY : iurho_wann, x_q, irvect_shifted
            USE control_kcw,          ONLY : spin_component, get_coulomb, num_R
            USE buffers,              ONLY : get_buffer 
            USE io_files,             ONLY : tmp_dir
            USE fft_base,             ONLY : dffts
            USE klist,                ONLY : nkstot
            USE gvecs,                ONLY : ngms
            USE read_unitary_matrix
            USE rotate_ks 
            USE rho_of_q      ONLY : rho_of_q


            IMPLICIT NONE
            INTEGER :: iq, nqs
            !! Counter for the k/q points in the BZ, 
            !! nqs: total number of q points 
            COMPLEX(DP) :: rhowann(dffts%nnr, num_wann,nrho), rhor(dffts%nnr,nrho) 
            !! The periodic part of the wannier orbital density

            REAL(DP) :: pw_integral

            !1) take rhowann in r-space
            !2) use rhowann in subroutine bare_pot to get rhog (wannier density in G-space) and delta_vg (perturbing potential in G-space)
            ! wait: remove the xc contribution the pot, also how to treat divergence at g=0 
            !3) multiply in G-space these two quantities to get V bare 

    
        END SUBROUTINE pw_int
    
    
    
END MODULE two_body_integrals_paw
! Add your declarations and definitions here
    