MODULE one_body_int 
    USE kinds, ONLY : DP
    IMPLICIT NONE

    COMPLEX (DP), ALLOCATABLE:: h_one_body(:,:)
    ! One-body Hamiltonian matrix elements in Wannier basis
    COMPLEX (DP), ALLOCATABLE:: v_hxc(:,:)
    ! Hartree + XC potential matrix elements in Wannier basis
    COMPLEX(DP), ALLOCATABLE :: u_total(:,:,:)
    ! Total rotation matrix U_total = U_opt * U_wann

CONTAINS  


    SUBROUTINE compute_one_body_matrix(num_bands)
        ! Compute one-body integral matrix elements in wannier basis 
        USE kinds,          ONLY : DP
        USE wvfct,          ONLY : npw, nbnd, et 
        USE klist,          ONLY : nkstot, nks
        USE lsda_mod,       ONLY : isk, current_spin, lsda
        USE control_kcw,    ONLY : num_wann, unimatrx, unimatrx_opt, has_disentangle, &
                                   nkstot_eff, spin_component
        USE mp,             ONLY : mp_sum
        USE mp_pools,       ONLY : inter_pool_comm
        USE cell_base,            ONLY : omega

 
        IMPLICIT NONE

        INTEGER, INTENT(IN) :: num_bands
        REAL(DP) :: weight_q
        INTEGER :: j, ik, dim_ks
        COMPLEX(DP), ALLOCATABLE :: u_tmp(:,:)
        INTEGER, EXTERNAL :: global_kpoint_index
        INTEGER :: ik_eff, global_ik

        num_wann = num_bands
        weight_q = 1.0_DP / nkstot_eff
        ALLOCATE(h_one_body(num_wann,num_wann))
        ALLOCATE(v_hxc(num_wann,num_wann))
        h_one_body = (0.D0, 0.D0)
        v_hxc = (0.D0, 0.D0)
        
        ALLOCATE(u_tmp(nbnd, num_wann))
        ALLOCATE(u_total(nbnd, num_wann, nkstot_eff))
        u_total = (0.0_DP, 0.0_DP)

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
            
            ! Compute the correct index of the k-point (for spin-polarized calculation)
            ik_eff = global_ik - (spin_component - 1) * nkstot_eff
            
            IF (ALLOCATED(unimatrx_opt) .AND. ALLOCATED(unimatrx)) THEN
               ! Compute total rotation matrix: U_total = U_opt * U_wann
               ! unimatrx_opt (nbnd, num_wann) * unimatrx (num_wann, num_wann)
               CALL ZGEMM('N', 'N', dim_ks, num_wann, num_wann,(1.0_DP, 0.0_DP), &
               unimatrx_opt(:,:,ik_eff), dim_ks, &
               unimatrx(:,:,ik_eff), num_wann, &
               (0.0_DP, 0.0_DP), u_total(:,:,ik_eff), dim_ks)
            ELSE
               CALL errore('compute_one_body_matrix', 'No unitary matrix allocated', 1)
            END IF
            
            ! Multiply by the KS eigenvalues: U_tmp(n,j) = E(n) * U(n,j)
            ! This scales the rotation matrix by the energies
            DO j = 1, num_wann
               u_tmp(:,j) = CMPLX(et(:,ik), 0.0_DP, kind=DP) * u_total(:,j,ik_eff)
            ENDDO
            
            !WRITE(*,*) 'utemp for k-point', ik, u_tmp(:,1), u_tmp(:,2)
            ! Obtain the Wannier Hamiltonian : H_ks += 1/Nk * U^dagger * et * U 
            h_one_body = h_one_body + MATMUL( CONJG(TRANSPOSE(u_total(:,:,ik_eff))), u_tmp ) * weight_q
                                                                            
        ENDDO
        
        ! Sum up the results over k point in different pools
        CALL mp_sum( h_one_body, inter_pool_comm )
        DEALLOCATE(u_tmp)

        ! Compute hartree and xc potential in wannier basis
        CALL v_H_xc_wann()

        ! Subtract V_Hxc to get the one-body Hamiltonian (Kinetic + V_local_psp)
        ! H_0 = H_KS - V_Hxc
        h_one_body = (h_one_body - v_hxc)

        !DEALLOCATE(v_hxc)
        DEALLOCATE(u_total)

    END SUBROUTINE compute_one_body_matrix

    SUBROUTINE v_H_xc_wann()
        ! Compute Hartree and XC potential in Wannier basis 
        USE kinds,                 ONLY : DP
        USE io_global,            ONLY : stdout
        USE fft_base,              ONLY : dffts, dfftp
        USE fft_interfaces,        ONLY : fft_interpolate
        USE dfunct,                ONLY : newq
        USE klist,                 ONLY : nkstot, ngk, igk_k, xk, nks
        USE paw_variables,         ONLY : okpaw
        USE paw_onecenter,         ONLY : PAW_potential
        USE uspp,                  ONLY : okvan, nkb, ijtoh, ofsbeta
        USE ions_base,             ONLY : nat, ityp
        USE wvfct,                 ONLY : nbnd, npwx, current_k
        USE scf,                   ONLY : rho, rho_core, rhog_core, v
        USE ener,                  ONLY : etot, hwf_energy, ehart, &
                                          vtxc, etxc, etxcc, epaw
        USE extfield,             ONLY : tefield, etotefield
        USE ldaU,                 ONLY : eth
        USE wavefunctions,          ONLY : psic
        USE uspp_param,           ONLY : nh, nhm, upf
        USE lsda_mod,             ONLY : nspin, lsda, isk, current_spin
        USE control_kcw,          ONLY : nkstot_eff, spin_component, num_wann
        USE io_files,             ONLY : nwordwfc
        USE units_lr,             ONLY : iuwfc
        USE noncollin_module,     ONLY: npol
        USE gvecs ,               ONLY: doublegrid
        USE buffers,              ONLY: get_buffer
        USE two_body_int,         ONLY: becphi, compute_becpsi
        USE mp,                   ONLY : mp_sum
        USE mp_pools,             ONLY : inter_pool_comm
        USE mp_bands,             ONLY : intra_bgrp_comm
        USE cell_base,          ONLY : omega
        USE fft_wave, ONLY : invfft_wave
        USE fft_interfaces, ONLY : invfft


                    
        IMPLICIT NONE
        INTEGER :: is
        INTEGER   :: npw
        !! number of pw of psi, hpsi
        REAL(DP) :: weight_q
         ! k-point weight for summation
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
        !! V_Hxc applied to psi
        COMPLEX(DP)  :: d_ks(nbnd,nbnd)
        !! Matrix elements in KS basis (pseudo + US/PAW contributions)
        COMPLEX(DP), ALLOCATABLE :: tmp_rot(:,:), tmp_res(:,:)
        INTEGER :: ik, global_ik, ik_eff
        INTEGER, EXTERNAL :: global_kpoint_index
        ! Workspace arrays for add_paw to avoid per-call allocation
        COMPLEX(DP), ALLOCATABLE :: d_aux(:,:)
        COMPLEX(DP), ALLOCATABLE :: d_tot(:,:)
        
        INTEGER :: iband, jband, ig, ir 
        COMPLEX(DP), ALLOCATABLE :: psi_r_i(:,:), psi_i(:)
         ! Wavefunction in r-space for interpolation
        COMPLEX(DP), ALLOCATABLE :: psi_r_j(:,:), psi_j(:)
         ! Wavefunction in r-space for interpolation
        COMPLEX(DP), ALLOCATABLE :: psic2(:)
         ! Wavefunction in r-space for interpolation

        ALLOCATE( d_us(nhm,nhm,nat,nspin) )
        ALLOCATE( d_paw(nhm*(nhm+1)/2,nat,nspin) )
        d_us = 0.0_DP
        d_paw = 0.0_DP
        ALLOCATE( tmp_rot(nbnd, num_wann) )
        ALLOCATE( tmp_res(num_wann, num_wann) )
        
        ALLOCATE(d_aux(nhm, nbnd))
        ALLOCATE(d_tot(nhm, nhm))
        weight_q = 1.0_DP / nkstot_eff
        
        IF (.NOT. ALLOCATED(v%of_r)) CALL errore('v_H_xc_wann', 'potential v not allocated', 1)
        IF (.NOT. ALLOCATED(rho%of_r)) CALL errore('v_H_xc_wann', 'density rho not allocated', 1)

        ! Pseudo wavefunction contribution to the potential (Local part)
        ! The Hartree and XC potential is already initialized in read_file () from scf calculation 
        ! CALL v_of_rho( rho, rho_core, rhog_core, &
        !              ehart, etxc, vtxc, eth, etotefield, charge, v)

        ALLOCATE( v_smooth(dffts%nnr, nspin) )
        ALLOCATE(psi_r_i(dffts%nnr, npol))
        ALLOCATE(psi_r_j(dffts%nnr, npol))
        ALLOCATE(psi_i(npwx*npol))
        ALLOCATE(psi_j(npwx*npol))
        ALLOCATE(psic2(dfftp%nnr))
    

        IF ( doublegrid ) THEN
            ! Interpolate v to the smooth grid, in general v is on the dense grid
           DO is = 1, nspin
              CALL fft_interpolate( dfftp, v%of_r(:,is), dffts, v_smooth(:,is) )
           ENDDO
        ELSE
            v_smooth(:,:) = v%of_r (:,:)
        ENDIF

        ! Integral of the potential with augmentation charges (Non-local USPP part)
        ! no vltot is added when flag is true 
        IF (okvan) CALL newq (v%of_r, d_us, .TRUE.)

        !PAW contributions to the potential 
        !TOCHECK: DO we need to symmetrize d_paw here?
        !CALL PAW_symmetrize_ddd( ddd_paw )
        !CALL compute_becsum()
        IF (okpaw) CALL PAW_potential(rho%bec, d_paw )

        ! Compute V_Hxc matrix elements in Wannier basis for all k-points
        v_hxc_psi = (0.0D0, 0.0D0)
        !CALL bcast_wfc ( igk_k_all, ngk_all )

        DO ik = 1, nks
            npw = ngk(ik)
            current_k = ik
            current_spin = 1
            IF (lsda) current_spin = isk(ik)
            IF (lsda .AND. current_spin /= spin_component) CYCLE

            global_ik = global_kpoint_index (nkstot,ik)
            ik_eff = global_ik - (spin_component -1) * nkstot_eff

            ! Read wavefunction once per k-point
            CALL get_buffer(psi, nwordwfc, iuwfc, ik )
            ! WRITE(stdout, *), 'Read wavefunction for k-point', ik
            ! This loop gives the same result as vloc_psi_k_acc
            ! DO jband = 1, nbnd
            !     psic(:) = (0.0D0, 0.0D0)
            !     DO ig = 1, npw
            !         psic(dfftp%nl(igk_k(ig,ik)))  = psi(ig,jband)
            !     ENDDO

            !     CALL invfft ('Rho', psic, dfftp)
            !     DO iband=1, nbnd
            !         psic2(:) = (0.0D0, 0.0D0)
            !         DO ig = 1, npw
            !             psic2(dfftp%nl(igk_k(ig,ik)))  = psi(ig,iband)
            !         ENDDO
            !         CALL invfft ('Rho', psic2, dfftp)
            !         d_ks(iband, jband) = (0.0D0, 0.0D0)
            !         DO ir = 1, dfftp%nnr
            !             d_ks(iband, jband) = d_ks(iband, jband) + v%of_r(ir,current_spin) * &
            !                 CONJG(psic2(ir)) * psic(ir)
            !         ENDDO
            !     d_ks(iband, jband) = d_ks(iband, jband) / (dfftp%nr1*dfftp%nr2*dfftp%nr3)  ! Normalize by the number of grid points
            !     ENDDO
            ! !     psi_j(:) = psi(:,jband)
            ! !     CALL invfft_wave (npwx, npw, igk_k(:,ik), psi_j , psi_r_j )
            ! !     DO iband = 1, nbnd
            ! !         psi_i(:) = psi(:,iband)
            ! !        CALL invfft_wave (npwx, npw, igk_k(:,ik), psi_i , psi_r_i )
            ! !        d_ks (iband,jband)= DOT_PRODUCT(psi_r_i(:,1), v_smooth(:,current_spin) * psi_r_j(:,1))
            ! !        d_ks (iband,jband)= d_ks (iband,jband) / (dffts%nr1*dffts%nr2*dffts%nr3)  ! Normalize by the number of grid points
            ! !     ENDDO
            ! ENDDO


            ! Compute V_Hxc|psi> (pseudo part)
            CALL vloc_psi_k_acc(npwx*npol, npw, nbnd, psi, v_smooth(:,current_spin), v_hxc_psi )
            
            ! Get matrix elements in KS basis: <psi|V_Hxc|psi>
            ! d_ks = psi^dagger * (V_local * psi)
            CALL ZGEMM('C', 'N', nbnd, nbnd, npw*npol, &
                (1.0D0, 0.0D0), psi, npwx*npol, &
                v_hxc_psi, npwx*npol, &
                (0.0D0, 0.0D0), d_ks, nbnd)

            CALL mp_sum( d_ks, intra_bgrp_comm )

            WRITE(stdout, *), 'Computed local V_Hxc matrix elements in KS basis for k-point', ik_eff, d_ks(1,1), d_ks(2,2)
                                                                        
            ! Add US and PAW contributions
            IF (okvan .OR. okpaw) THEN
                ! compute becphi for k <beta|phi,k> for all bands and beta 
                CALL compute_becpsi (npw, igk_k(:,ik), xk(:,ik), psi, becphi)
                CALL add_paw (d_us, d_paw, becphi%k, d_ks, d_aux, d_tot)
            END IF
            
            WRITE(stdout, *), 'Computed local V_Hxc in KS basis + PAW', d_ks(1,1), d_ks(2,2)
                                                                            
           ! Rotate to the Wannier basis: V_wann = U^dagger * V_ks * U
            
            ! tmp_rot = d_ks * U
            CALL ZGEMM('N', 'N', nbnd, num_wann, nbnd, (1.0D0, 0.0D0), &
                d_ks, nbnd, &
                u_total(:,:,ik_eff), nbnd, &
                (0.0D0, 0.0D0), &
                tmp_rot, nbnd) 
                                                                          
            CALL ZGEMM('C', 'N', num_wann, num_wann, nbnd, (1.0D0, 0.0D0), &
                u_total(:,:,ik_eff), nbnd, &
                tmp_rot, nbnd, &
                (0.0D0, 0.0D0), &
                tmp_res, num_wann)
            
            WRITE(stdout, *), 'Computed local V_Hxc WF basis for k-point', ik_eff, tmp_res(1,1), tmp_res(2,2)
                                                                          
            ! Accumulate with k-point weight
            v_hxc = v_hxc + weight_q * tmp_res
        
        ENDDO

        ! Sum up the results over k point in different pools
        CALL mp_sum(v_hxc, inter_pool_comm)

        DEALLOCATE( d_us )
        DEALLOCATE( d_paw )
        DEALLOCATE( v_smooth )
        DEALLOCATE( tmp_rot )
        DEALLOCATE( tmp_res )
        DEALLOCATE( d_aux )
        DEALLOCATE( d_tot )
                
    END SUBROUTINE v_H_xc_wann

    SUBROUTINE add_paw(d_us, d_paw, becphi, d_ks, d_aux, d_tot)
    ! Add PAW contributions to the US non-local elements in KS basis
    ! D_ij terms in eq.47 of Kresse et al. PRB 59, 1758 (1999)

    USE kinds, ONLY : DP
    USE uspp_param,            ONLY : nh, nhm, upf
    USE uspp,                  ONLY : okvan, nkb, ijtoh, ofsbeta
    USE ions_base,             ONLY : nat, ityp
    USE wvfct,                 ONLY : nbnd
    USE lsda_mod,              ONLY : nspin, current_spin
    USE paw_variables,         ONLY : okpaw


    IMPLICIT NONE
    INTEGER :: nt, ia, dim_ks, ijh, ih, jh
    
    REAL(DP), INTENT(IN)       :: d_us(:,:,:,:)
     ! the integral of V_eff and Q_{nm}
    REAL(DP), INTENT(IN)       :: d_paw(:,:,:)
     ! D: D^1_{ij} - \tilde{D}^1_{ij} (only Hxc part)
    COMPLEX(DP), INTENT(IN)    :: becphi(:, :) 
    COMPLEX(DP), INTENT(INOUT) :: d_ks(nbnd, nbnd)  
    ! The result matrix in KS basis
    COMPLEX(DP), INTENT(INOUT) :: d_aux(nhm, nbnd)
    ! Workspace for partial multiplication
    COMPLEX(DP), INTENT(INOUT) :: d_tot(nhm, nhm)
    ! Workspace for total D matrix
    
    dim_ks = nbnd

    DO ia = 1, nat
        nt = ityp(ia)
        ! Skip atoms without US/PAW augmentation
        IF (.NOT. upf(nt)%tvanp) CYCLE
        
        ijh=0
        ! Construct D_tot = D_us + D_paw
        DO ih=1,nh(nt)
           DO jh=ih,nh(nt)
              ijh=ijh+1
              IF (okpaw) THEN
                d_tot(ih,jh) = d_us(ih,jh,ia,current_spin) + d_paw(ijh,ia,current_spin)
                d_tot(jh,ih) = d_tot(ih,jh)
              ELSE
                d_tot(ih,jh) = d_us(ih,jh,ia,current_spin)
                d_tot(jh,ih) = d_tot(ih,jh)
              END IF
           ENDDO
        ENDDO        

        ! Multiply by <psi|beta> on both sides
        ! d_ks = conjg(<beta|psi>) D_tot <beta|psi>
        ! Note: becphi stores <beta|psi> 

        ! Step 1: d_aux = D_tot * becphi_block
        ! d_tot is (nh, nh), becphi_block is (nh, nbnd) -> d_aux is (nh, nbnd)
        CALL ZGEMM('N', 'N', nh(nt), dim_ks, nh(nt), (1.0d0, 0.0d0), &
            d_tot, nhm, &              
            becphi(ofsbeta(ia)+1,1), nkb, &            
            (0.0d0, 0.0d0), &
            d_aux, nhm)             

        ! Step 2: d_ks = d_ks + becphi_block^H * d_aux 
        ! becphi_block^H is (nbnd, nh), d_aux is (nh, nbnd) -> d_ks update is (nbnd, nbnd)
        CALL ZGEMM('C', 'N', dim_ks, dim_ks, nh(nt), (1.0d0, 0.0d0), &
            becphi(ofsbeta(ia)+1,1), nkb, &
            d_aux, nhm, &               
            (1.0d0, 0.0d0), &
            d_ks, dim_ks)             
    ENDDO

    END SUBROUTINE add_paw

    SUBROUTINE write_one_body(num_bands)
    USE kinds,                ONLY : DP
    USE io_global,            ONLY : ionode
    !
    IMPLICIT NONE
    !
    INTEGER              ::    iun_onebody
    INTEGER, INTENT(IN)  ::    num_bands
    CHARACTER(len=1024)  ::    filename  
    INTEGER              ::    i_bnd, j_bnd
    
    !
    ! Only ionode writes the output file
    IF (.NOT. ionode) RETURN
    !
    filename = 'H_one_body.txt'
    iun_onebody = 239 
    OPEN (iun_onebody, file = filename)
    !
    ! Write header with number of bands
    WRITE(iun_onebody, '(A, I5)') '# One-body matrix elements h_ij, num_bands = ', num_bands
    WRITE(iun_onebody, '(A)') '# i_bnd  j_bnd       Re(h_ij)              Im(h_ij)'
    !
    ! Write the h_one_body matrix elements
    DO j_bnd = 1, num_bands
      DO i_bnd = 1, num_bands
        WRITE(iun_onebody, '(2I5, 3X, 2ES24.16)') i_bnd, j_bnd, &
              REAL(h_one_body(i_bnd, j_bnd)), AIMAG(h_one_body(i_bnd, j_bnd))
      END DO ! i_bnd
    END DO ! j_bnd

    ! now write v_hxc matrix elements
    WRITE(iun_onebody, '(A, I5)') '# Hartree + XC potential matrix elements v_hxc_ij, num_bands = ', num_bands
    WRITE(iun_onebody, '(A)') '# i_bnd  j_bnd       Re(v_hxc_ij)          Im(v_hxc_ij)' 

    DO j_bnd = 1, num_bands
      DO i_bnd = 1, num_bands
        WRITE(iun_onebody, '(2I5, 3X, 2ES24.16)') i_bnd, j_bnd, &
              REAL(v_hxc(i_bnd, j_bnd)), AIMAG(v_hxc(i_bnd, j_bnd))
      END DO ! i_bnd
    END DO ! j_bnd
    !
    CLOSE(iun_onebody)
    !
  END SUBROUTINE write_one_body

END MODULE one_body_int
