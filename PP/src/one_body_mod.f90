MODULE one_body_int 
    USE kinds, ONLY : DP
    IMPLICIT NONE

    COMPLEX (DP), ALLOCATABLE:: h_one_body(:,:)
CONTAINS  

    SUBROUTINE compute_one_body_matrix()
        ! Compute one-body integral matrix elements in wannier basis 
        USE kinds, ONLY : DP
        USE wvfct, ONLY : npw, nbnd, et 
        USE control_kcw, ONLY : num_wann, unimatrx, unimatrx_opt



        IMPLICIT NONE
        INTEGER, INTENT(IN) :: n_orb
        INTEGER :: i,j
        COMPLEX(DP), ALLOCATABLE :: pp(:,:,:)

        !CHANGE allocate the one-body Hamiltonian matrix in main program (two_body.f90)
        ALLOCATE(h_one_body(n_orb,n_orb))
        h_one_body = (0.D0, 0.D0)

        ALLOCATE (pp(num_wann, num_wann, nkstot))
        !in case unimatrx_opt = .true. we use the optimized unimatrx
        
        ! Compute the KS Hamiltonian matrix elements in the Wannier basis from KS eigenvalues
        DO ik =1 ,nkstot
            DO i = 1, num_wann
                DO j = 1, num_wann
                    DO n = 1, nbnd
                    ! Here we would compute the matrix element <i|H|j>
                    ! For demonstration, we use a simple formula involving unimatrx
                    h_one_body(i,j) = h_one_body(i,j) + U(i,n) *cmplx(et(n,ik),0.d0,kind=DP)*conjg(U(j,n))*wk(ik)
                    ENDDO
                ENDDO
            ENDDO
        ENDDO

        

        !Compute hartree and xc potential in wannier basis
        CALL v_H_xc_wannier()

        !Compute the one-body matrix elements in the Wannier basis


    END SUBROUTINE compute_one_body_matrix

    SUBROUTINE v_H_xc_wannier()
        ! Compute hartree and xc potential in wannier basis
        USE kinds,                 ONLY : DP
        USE dfunct,                ONLY : newq
        USE paw_variables,         ONLY : okpaw
        USE paw_onecenter,         ONLY : PAW_potential
        USE scf ,                  ONLY : rho, rho_core, rhog_core, v
        USE uspp_param,            ONLY : nh
        USE uspp,                  ONLY : okvan, nkb, ijtoh, ofsbeta
        USE ions_base,             ONLY : nat, ityp
        USE wvfct,                 ONLY : nbnd


        IMPLICIT NONE
        INTEGER :: nks, ia, nt

        nks = nbnd

        !Pseudo wavefunction contribution to the potential
        CALL v_of_rho( rho, rho_core, rhog_core, &
                     ehart, etxc, vtxc, eth, etotefield, charge, v)

        !Compute the matrix elements of the hartree and xc potential in the KS basis

                     
        !PAW contributions to the potential 
        CALL PAW_potential(rho%bec, ddd_paw, e_paw, e_cmp)
        
        !Integral of the potential with augmentation charges
        CALL newq (v%of_r, deeq, .TRUE.)

        CALL add_paw (deeq, ddd_paw, becpsi, d_ks)

        
        !Rotation in the Wannier basis
        
    END SUBROUTINE v_H_xc_wannier

    SUBROUTINE add_paw(deeq, ddd_paw, becpsi, d_ks)
    ! Use standard BLAS/LAPACK types
    USE kinds, ONLY : DP
    USE uspp_param,            ONLY : nh
    USE uspp,                  ONLY : okvan, nkb, ijtoh, ofsbeta
    USE ions_base,             ONLY : nat, ityp
    USE wvfct,                 ONLY : nbnd

    IMPLICIT NONE
    INTEGER :: nt, ia, 
    
    COMPLEX(DP), INTENT(IN)    :: deeq(:,:)
    COMPLEX(DP), INTENT(IN)    :: ddd_paw(:, :)
    COMPLEX(DP), INTENT(IN)    :: becpsi(:, :) 
    COMPLEX(DP), INTENT(INOUT) :: d_ks(:, :)  ! The result matrix

    COMPLEX(DP), ALLOCATABLE :: d_aux(:,:)
    COMPLEX(DP), ALLOCATABLE :: d_tot(:,:)


    ALLOCATE(d_tot(,))
    ALLOCATE(d_aux(,))
    

    !loop over i and j to multiply by <psi|beta> the non-local part deeq and ddd_paw
    DO ia = 1, nat
        !
        nt = ityp(ia)
        d_tot(:,:) = CMPLX(deeq(1:nh(nt),1:nh(nt),na,current_spin) + ddd_paw(1:nh(nt),1:nh(nt),na,current_spin),&
                                0.0_dp, KIND=dp )
          !check if it is PAW
        !   DO ih = 1, nh(nt)
            ! ikb = ofsbeta(ia) + ih
            ! DO jh = 1, nh(nt)
            !   jkb = ofsbeta(ia) + jh
        !         d_ks(m,n) = CONJG(becpsi%k(i, mband)) *(deeq(i,j) + ddd_paw(i,j)) * becpsi%k(j, nband)
    
        !     ENDDO
        !   ENDDO
          
          
    ! Multiply by <psi|beta> on both sides
    ! d_ks = conjg(<beta|psi>) d_tot <beta|psi>
    
    ! Step A: Work = D_tot * becpsi_block
    ! ---------------------------------------------------------
        CALL ZGEMM('N', 'N', nh(nt), nks, nh(nt), (1.0d0, 0.0d0), &
            d_tot, nh(nt), &              ! Matrix A 
            becpsi%k(ofsbeta(ia)+1,1), nkb, &           ! Matrix B 
            (0.0d0, 0.0d0), &
            d_aux, nkb)             ! store temporary result

    ! Step B: d_ks = d_ks + becpsi_block^H * Work
    ! ---------------------------------------------------------
        CALL ZGEMM('C', 'N', nks, nks, nh(nt), (1.0d0, 0.0d0), &
        becpsi%k(ofsbeta(ia)+1,1), nkb, &
        d_aux, nkb, &               
        (1.0d0, 0.0d0), &
        d_ks, nks)             ! store final result
    ENDDO

    ! Cleanup
    DEALLOCATE(d_aux)
    DEALLOCATE(d_tot)

    END SUBROUTINE add_paw

END MODULE one_body_int
