MODULE one_body_int 
    USE kinds, ONLY : DP
    IMPLICIT NONE

    COMPLEX (DP), ALLOCATABLE:: h_one_body(:,:)
    COMPLEX (DP), ALLOCATABLE:: v_hxc(:,:)
    COMPLEX(DP), ALLOCATABLE :: u_total(:,:,:)

CONTAINS  

    SUBROUTINE compute_one_body_matrix(num_bands)
        ! Compute one-body integral matrix elements in wannier basis 
        USE kinds,          ONLY : DP
        USE wvfct,          ONLY : npw, nbnd, et 
        USE klist,          ONLY : nkstot, wk, nks
        USE lsda_mod,       ONLY : isk, current_spin, lsda, nspin
        USE control_kcw,    ONLY : num_wann, unimatrx, unimatrx_opt, has_disentangle. &
                                   nkstot_eff, spin_component
        USE mp,             ONLY : mp_sum
        USE mp_pools,       ONLY : inter_pool_comm
 

        IMPLICIT NONE

        INTEGER, INTENT(IN) :: num_bands
        INTEGER :: i, j, n, ik
        INTEGER :: dim_ks
        COMPLEX(DP), ALLOCATABLE :: u_tmp(:,:)
        INTEGER, EXTERNAL :: global_kpoint_index
        !! The global index of k-points
        INTEGER :: ik_eff, global_ik

        num_wann = num_bands
        ALLOCATE(h_one_body(num_wann,num_wann))
        ALLOCATE(v_hxc(num_wann,num_wann))
        h_one_body = (0.D0, 0.D0)
        v_hxc = (0.D0, 0.D0)
        ALLOCATE(u_tmp(nbnd, num_wann))
        ALLOCATE(u_total(nbnd, num_wann, nkstot_eff))

        dim_ks = nbnd
        IF ( .NOT. has_disentangle) dim_ks = num_wann

        current_spin = 1 

        ! Compute the KS Hamiltonian matrix elements in the Wannier basis from KS eigenvalues
        DO ik = 1, nks
            ! With spin polarization, loop only on half k points (Wannier compute one spin at a time)
            IF ( lsda ) current_spin = isk(ik)
            ! This ensures that in LSDA calculations we consider only the ONE SPIN component
            IF ( lsda .AND. current_spin /= spin_component) CYCLE
            global_ik = global_kpoint_index (nkstot,ik)
            ! compute the correct index of the k-point (for spin-polarized calculation)
            ik_eff = global_ik - (spin_component -1) * nkstot_eff
            
            IF (ALLOCATED(unimatrx_opt) .AND. ALLOCATED(unimatrx)) THEN
               ! First multiply by unimatrx_opt (nbnd, num_wann) by unimatrx (num_wann, num_wann)
               CALL ZGEMM('N', 'N', dim_ks, num_wann, num_wann,(1.0_DP, 0.0_DP), &
               unimatrx_opt(:,:,ik_eff), dim_ks, &
               unimatrx(:,:,ik_eff), num_wann, &
               (0.0_DP, 0.0_DP), u_total(:,:,ik_eff), dim_ks)
            ELSE
               PRINT *, "Error: No unitary matrix allocated."
               STOP
            END IF
            ! Multiply by the KS eigenvalues: U_tmp(n,j) = E(n) * U(n,j)
            DO j = 1, num_wann
               u_tmp(:,j) = CMPLX(et(:,ik), 0.0_DP, kind=DP) * u_total(:,j,ik_eff)
            ENDDO

            ! Obtain the Wannier Hamiltonian : H_ks += wk * U^dagger * et * U 
            h_one_body = h_one_body + wk(ik) * MATMUL( CONJG(TRANSPOSE(u_total(:,:,ik_eff))), u_tmp )
        ENDDO
        ! ... Sum up the results over k point in different pools
        CALL mp_sum( h_one_body, inter_pool_comm )
        DEALLOCATE(u_tmp)
        


        !Compute hartree and xc potential in wannier basis
        CALL v_H_xc_wann()

        !Compute the one-body matrix elements in the Wannier basis

        h_one_body = h_one_body - v_hxc

        DEALLOCATE(v_hxc)
        DEALLOCATE(u_total)

    END SUBROUTINE compute_one_body_matrix

    SUBROUTINE v_H_xc_wann()
        ! Compute hartree and xc potential in Wannier basis 
        USE kinds,                 ONLY : DP
        USE fft_base,              ONLY : dffts, dfftp
        USE fft_interfaces,        ONLY : fft_interpolate
        USE dfunct,                ONLY : newq
        USE klist,                 ONLY : nkstot, ngk, igk_k, xk, nks, wk
        USE paw_variables,         ONLY : okpaw
        USE paw_onecenter,         ONLY : PAW_potential
        USE uspp,                  ONLY : okvan, nkb, ijtoh, ofsbeta
        USE ions_base,             ONLY : nat, ityp
        USE wvfct,                 ONLY : nbnd, npwx
        USE scf,                   ONLY : rho, rho_core, rhog_core, v
        USE ener,                  ONLY : etot, hwf_energy, ehart, &
                                          vtxc, etxc, etxcc, epaw, &
        USE extfield,             ONLY : tefield, etotefield
        USE ldaU,                 ONLY : eth
        USE uspp_param,           ONLY : nh, nhm, upf
        USE lsda_mod,             ONLY : nspin, lsda, isk, current_spin
        USE control_kcw,          ONLY : nkstot_eff, spin_component, num_wann
        USE io_files,             ONLY : nwordwfc
        USE units_lr,             ONLY : iuwfc
        USE noncollin_module,     ONLY: npol
        USE gvecs ,               ONLY: doublegrid
        USE two_body_mod,         ONLY: becphi
        USE mp,                   ONLY : mp_sum
        USE mp_pools,             ONLY : inter_pool_comm
                               

        IMPLICIT NONE
        INTEGER :: ia, nt, is
        INTEGER   :: npw
        !! number of pw of psi, hpsi
        REAL(DP), ALLOCATABLE :: v_smooth(:,:)
        ! Hartree + xc potential on the smooth grid 
        REAL(DP) :: charge  
        REAL(DP), ALLOCATABLE :: d_paw(:,:,:)  
         ! D: D^1_{ij} - \tilde{D}^1_{ij} (only Hxc part)
        REAL(DP) , ALLOCATABLE :: d_us(:,:,:,:) 
        ! the integral of V_eff and Q_{nm} 
        COMPLEX(DP)   :: psi(npwx*npol,nbnd) 
        !! the wavefunction
        COMPLEX(DP)   :: v_hxc_psi(npwx*npol,nbnd)
        !! Hamiltonian dot psi
        COMPLEX(DP) :: v_hxc_ks(nbnd,nbnd, nkstot_eff)
        !! Hartree + xc potential in KS basis
        COMPLEX(DP)  :: d_ks(nbnd,nbnd)
        !! Temporary matrix to store the sum of US and PAW contributions in KS basis
        COMPLEX(DP), ALLOCATABLE :: tmp_rot(:,:), tmp_res(:,:)
        INTEGER :: ik, global_ik, ik_eff
        INTEGER, EXTERNAL :: global_kpoint_index


        ALLOCATE( d_us(nhm,nhm,nat,nspin) )
        ALLOCATE( d_paw(nhm*(nhm+1)/2,nat,nspin) )
        ALLOCATE( tmp_rot(nbnd, num_wann) )
        ALLOCATE( tmp_res(num_wann, num_wann) )
        
        IF (.NOT. ALLOCATED(v)) THEN
              PRINT *, "Error: potential v not allocated in v_H_xc_wann"
              STOP
        END IF

        IF (.NOT. ALLOCATED(rho)) THEN
              PRINT *, "Error: density rho not allocated in v_H_xc_wann"
              STOP
        END IF

        !Pseudo wavefunction contribution to the potential
        CALL v_of_rho( rho, rho_core, rhog_core, &
                     ehart, etxc, vtxc, eth, etotefield, charge, v)

        ALLOCATE( v_smooth(dffts%nnr, nspin) )
        IF ( doublegrid ) THEN
            ! Interpolate v to the smooth grid, in general v is on the dense grid
           DO is = 1, nspin
              CALL fft_interpolate( dfftp, v%of_r(:,is), dffts, v_smooth(:,is) )
           ENDDO
        ELSE
           v_smooth(:,:) = v%of_r(:,:)
        ENDIF

        !Compute V_Hxc|psi> for all k-points
        DO ik = 1, nks
            npw = ngk(ik)
            IF (lsda) current_spin = isk(ik)
            IF ( lsda .AND. current_spin /= spin_component) CYCLE

            CALL get_buffer(psi, nwordwfc, iuwfc, ik )
            CALL vloc_psi_k_acc(npwx, npw, nbnd, psi, v_smooth(:,current_spin), v_hxc_psi )
            !Multiply vloc_psi by <psi| to get matrix elements in KS basis
            CALL ZGEMM('C', 'N', nbnd, nbnd, npw*npol, &
            (1.0D0, 0.0D0), psi, npw*npol, &
            v_hxc_psi, npw*npol, &
            (0.0D0, 0.0D0), v_hxc_ks(:, :, ik), nbnd)
        ENDDO
        
        !Integral of the potential with augmentation charges
        !no vltot is added when flag is true 
        IF (okvan) CALL newq (v%of_r, d_us, .TRUE.)

        !PAW contributions to the potential 
        !DO we need to symmetrize d_paw here?
        !CALL PAW_symmetrize_ddd( ddd_paw )
        !CALL compute_becsum()
        IF (okpaw) CALL PAW_potential(rho%bec, d_paw )
        
        ! Now add the US and PAW contributions and rotate in KS basis
        DO ik = 1, nks
            IF (lsda) current_spin = isk(ik)
            IF ( lsda .AND. current_spin /= spin_component) CYCLE
            
            CALL get_buffer(psi, nwordwfc, iuwfc, ik )
            global_ik = global_kpoint_index (nkstot,ik)
            ! compute the correct index of the k-point (for spin-polarized calculation)
            ik_eff = global_ik - (spin_component -1) * nkstot_eff

            IF (okvan .OR. okpaw) THEN
               !! compute becphi for k <beta|phi,k> for all band and beta 
                CALL compute_becpsi (npw, igk_k(:,ik), xk(:,ik), psi, becphi)
                CALL add_paw (d_us, d_paw, becphi%k, d_ks)
                !! Add the case without PAW contributions, only USPP
            END IF
            ! Now d_ks contains only the US and PAW contributions
            ! Add the pseudo part
            d_ks = d_ks + v_hxc_ks(:,:,ik)
            ! Now rotate to the Wannier basis
            ZGEMM('N', 'N', nbnd, nbnd, num_wann, (1.0D0, 0.0D0), &
                d_ks, nbnd, &
                u_total(:,:,ik_eff), nbnd, &
                (0.0D0, 0.0D0), &
                tmp_rot, nbnd) 

            ! 2. tmp_res = U^dagger * tmp_rot
            CALL ZGEMM('C', 'N', num_wann, num_wann, nbnd, (1.0D0, 0.0D0), &
                u_total(:,:,ik_eff), nbnd, &
                tmp_rot, nbnd, &
                (0.0D0, 0.0D0), &
                tmp_res, num_wann)
            
            v_hxc = v_hxc + wk(ik) * tmp_res
        
        ENDDO

        ! Sum up the results over k point in different pools
        CALL mp_sum(v_hxc, inter_pool_comm)

        DEALLOCATE( d_us )
        DEALLOCATE( d_paw )
        DEALLOCATE( v_smooth )
        DEALLOCATE( tmp_rot )
        DEALLOCATE( tmp_res )
                
    END SUBROUTINE v_H_xc_wann

    SUBROUTINE add_paw(d_us, d_paw, becphi, d_ks)
    ! Add PAW contributions to the US non-local elements in KS basis
    ! D_ij terms in eq.47 of Kresse et al. PRB 59, 1758 (1999)

    USE kinds, ONLY : DP
    USE uspp_param,            ONLY : nh
    USE uspp,                  ONLY : okvan, nkb, ijtoh, ofsbeta
    USE ions_base,             ONLY : nat, ityp
    USE wvfct,                 ONLY : nbnd

    IMPLICIT NONE
    INTEGER :: nt, ia, dim_ks, ijh, ih, jh
    
    COMPLEX(DP), INTENT(IN)    :: d_us(nhm,nhm,nat,nspin)
     ! the integral of V_eff and Q_{nm}
    COMPLEX(DP), INTENT(IN)    :: d_paw(nhm*(nhm+1)/2,nat,nspin)
     ! D: D^1_{ij} - \tilde{D}^1_{ij} (only Hxc part)
    COMPLEX(DP), INTENT(IN)    :: becphi(:, :) 
    COMPLEX(DP), INTENT(INOUT) :: d_ks(nbnd, nbnd)  ! The result matrix

    COMPLEX(DP), ALLOCATABLE :: d_aux(:,:)
    COMPLEX(DP), ALLOCATABLE :: d_tot(:,:)


    ALLOCATE(d_tot(nhm,nhm,nat,nspin))
    !TODO check spin in d_ks
    ALLOCATE(d_aux(nkb, nbnd))
    
    dim_ks = nbnd

    !loop over i and j to multiply by <psi|beta> the non-local part d_us and d_paw
    DO ia = 1, nat
        nt = ityp(ia)
        ijh=0
        DO ih=1,nh(nt)
           DO jh=ih,nh(nt)
              ijh=ijh+1
              d_tot(ih,jh, ia, 1:nspin) = d_us(ih,jh,ia,1:nspin) = d_us(ih,jh,ia,1:nspin) + &
                                        d_paw(ijh,ia,1:nspin)
              d_tot(jh,ih,ia,1:nspin) = d_tot(ih,jh,ia,1:nspin)
           ENDDO
        ENDDO        
          
    ! Multiply by <psi|beta> on both sides
    ! d_ks = conjg(<beta|psi>) d_tot <beta|psi>
    
    ! Step A: D_aux = D_tot * becpsi_block
    ! ---------------------------------------------------------
        CALL ZGEMM('N', 'N', nh(nt), dim_ks, nh(nt), (1.0d0, 0.0d0), &
            d_tot(:, :, ia, current_spin), nh(nt), &              ! Matrix A 
            becphi(ofsbeta(ia)+1,1), nkb, &           ! Matrix B 
            (0.0d0, 0.0d0), &
            d_aux, nkb)             ! store temporary result

    ! Step B: d_ks = d_ks + becpsi_block^H * D_aux  
    ! ---------------------------------------------------------
        CALL ZGEMM('C', 'N', dim_ks, dim_ks, nh(nt), (1.0d0, 0.0d0), &
        becphi(ofsbeta(ia)+1,1), nkb, &
        d_aux, nkb, &               
        (1.0d0, 0.0d0), &
        d_ks, dim_ks)             ! store final result
    ENDDO

    ! Cleanup
    DEALLOCATE(d_aux)
    DEALLOCATE(d_tot)

    END SUBROUTINE add_paw

END MODULE one_body_int
