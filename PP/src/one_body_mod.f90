!
! Copyright (C) 2001-2021 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!

MODULE one_body_int
  !! One-body matrix elements in the Wannier basis.
  !! Computes the KS Hamiltonian rotated to Wannier functions,
  !! the Hartree + XC potential matrix elements, and their difference
  !! (kinetic + local pseudopotential).

  USE kinds, ONLY : DP

  IMPLICIT NONE

  COMPLEX(DP), ALLOCATABLE :: h_one_body(:,:)
  !! One-body Hamiltonian: H_0 = H_KS - V_Hxc  (kinetic + local psp)

  COMPLEX(DP), ALLOCATABLE :: v_hxc(:,:)
  !! Hartree + XC potential matrix elements in Wannier basis

  COMPLEX(DP), ALLOCATABLE :: u_total(:,:,:)
  !! Total rotation matrix: U_total = U_opt * U_wann

CONTAINS

  ! ===========================================================================
  !  Main driver: compute one-body Hamiltonian in the Wannier basis
  ! ===========================================================================

  SUBROUTINE compute_one_body_matrix(num_bands)
    !! Computes the one-body matrix elements in the Wannier basis:
    !!   H_0 = H_KS - V_Hxc
    !! where H_KS is built from KS eigenvalues and V_Hxc from the
    !! self-consistent potential.

    USE wvfct,       ONLY : npw, nbnd, et
    USE klist,       ONLY : nkstot, nks
    USE lsda_mod,    ONLY : isk, current_spin, lsda
    USE control_kcw, ONLY : num_wann, unimatrx, unimatrx_opt, has_disentangle, &
                            nkstot_eff, spin_component, read_unitary_matrix
    USE mp,          ONLY : mp_sum
    USE mp_pools,    ONLY : inter_pool_comm
    USE cell_base,   ONLY : omega
    USE scf,         ONLY : v_of_0
    USE io_global,   ONLY : stdout


    IMPLICIT NONE

    INTEGER, INTENT(IN) :: num_bands

    REAL(DP) :: weight_q
    INTEGER  :: i, j, ik, dim_ks, ik_eff, global_ik
    COMPLEX(DP), ALLOCATABLE :: u_tmp(:,:)
    INTEGER, EXTERNAL :: global_kpoint_index

    num_wann = num_bands
    weight_q = 1.0_DP / nkstot_eff

    IF (ALLOCATED(h_one_body)) DEALLOCATE(h_one_body)
    IF (ALLOCATED(v_hxc))      DEALLOCATE(v_hxc)
    ALLOCATE(h_one_body(num_wann, num_wann))
    ALLOCATE(v_hxc(num_wann, num_wann))
    h_one_body = (0.D0, 0.D0)
    v_hxc      = (0.D0, 0.D0)

    ALLOCATE(u_tmp(nbnd, num_wann))
    IF (ALLOCATED(u_total)) DEALLOCATE(u_total)
    ALLOCATE(u_total(nbnd, num_wann, nkstot_eff))
    u_total = (0.0_DP, 0.0_DP)

    dim_ks = nbnd
    IF (.NOT. has_disentangle) dim_ks = num_wann

    current_spin = 1


    ! -----------------------------------------------------------------------
    ! Build H_KS in the Wannier basis from KS eigenvalues
    ! -----------------------------------------------------------------------
    DO ik = 1, nks
      IF (lsda) current_spin = isk(ik)
      IF (lsda .AND. current_spin /= spin_component) CYCLE

      global_ik = global_kpoint_index(nkstot, ik)
      ik_eff    = global_ik - (spin_component - 1) * nkstot_eff

      ! Compute total rotation matrix: U_total = U_opt * U_wann
      IF (read_unitary_matrix) THEN
        IF (ALLOCATED(unimatrx_opt) .AND. ALLOCATED(unimatrx)) THEN
          CALL ZGEMM('N', 'N', dim_ks, num_wann, num_wann, (1.0_DP, 0.0_DP), &
                      unimatrx_opt(:,:, ik_eff), dim_ks,                        &
                      unimatrx(:,:, ik_eff), num_wann,                          &
                      (0.0_DP, 0.0_DP), u_total(:,:, ik_eff), dim_ks)
        ELSE
          CALL errore('compute_one_body_matrix', 'No unitary matrix allocated', 1)
        END IF
      ELSE
        u_total(:,:, ik_eff) = (0.0_DP, 0.0_DP)
        DO i = 1, dim_ks
          u_total(i, i, ik_eff) = (1.0_DP, 0.0_DP)
        END DO
      END IF
      

      ! Scale rotation matrix by KS eigenvalues: u_tmp(n,j) = E(n) * U(n,j)
      DO j = 1, num_wann
        u_tmp(:, j) = CMPLX(et(:, ik), 0.0_DP, kind=DP) * u_total(:, j, ik_eff)
      END DO

      ! Accumulate: H_KS += (1/Nk) * U^dag * diag(E) * U
      h_one_body = h_one_body &
          + MATMUL(CONJG(TRANSPOSE(u_total(:,:, ik_eff))), u_tmp) * weight_q
    END DO

    CALL mp_sum(h_one_body, inter_pool_comm)
    DEALLOCATE(u_tmp)

    ! -----------------------------------------------------------------------
    ! Compute V_Hxc in the Wannier basis and subtract from H_KS
    ! -----------------------------------------------------------------------
    CALL v_H_xc_wann()

    WRITE(stdout, *) 'Computed KS matrix in wannier basis', h_one_body

    h_one_body = h_one_body - v_hxc

    DEALLOCATE(u_total)

  END SUBROUTINE compute_one_body_matrix


  ! ===========================================================================
  !  Hartree + XC potential in the Wannier basis
  ! ===========================================================================

  SUBROUTINE v_H_xc_wann()
    !! Computes the Hartree + exchange-correlation potential matrix elements
    !! in the Wannier basis, including US/PAW non-local contributions.

    USE io_global,        ONLY : stdout
    USE fft_base,         ONLY : dffts, dfftp
    USE fft_interfaces,   ONLY : fft_interpolate
    USE dfunct,           ONLY : newq
    USE klist,            ONLY : nkstot, ngk, igk_k, xk, nks
    USE paw_variables,    ONLY : okpaw
    USE paw_onecenter,    ONLY : PAW_potential
    USE uspp,             ONLY : okvan, nkb, ijtoh, ofsbeta
    USE ions_base,        ONLY : nat, ityp
    USE wvfct,            ONLY : nbnd, npwx, current_k
    USE scf,              ONLY : rho, rho_core, rhog_core, v, vrs, vltot, kedtau
    USE uspp_param,       ONLY : nh, nhm, upf
    USE lsda_mod,         ONLY : nspin, lsda, isk, current_spin
    USE control_kcw,      ONLY : nkstot_eff, spin_component, num_wann
    USE io_files,         ONLY : nwordwfc
    USE units_lr,         ONLY : iuwfc
    USE noncollin_module, ONLY : npol
    USE gvecs,            ONLY : doublegrid
    USE buffers,          ONLY : get_buffer
    USE two_body_int,     ONLY : becphi, compute_becpsi
    USE mp,               ONLY : mp_sum
    USE mp_pools,         ONLY : inter_pool_comm
    USE mp_bands,         ONLY : intra_bgrp_comm
    USE cell_base,        ONLY : omega
    USE ener,             ONLY : ehart, etxc, vtxc
    USE ldaU,             ONLY : eth
    USE extfield,         ONLY : etotefield
   
    IMPLICIT NONE

    INTEGER  :: is, npw, ik, global_ik, ik_eff
    REAL(DP) :: weight_q, us_norm, paw_norm
    INTEGER, EXTERNAL :: global_kpoint_index

    REAL(DP) :: charge
    REAL(DP), ALLOCATABLE :: v_smooth(:,:)
    !! Hartree + xc potential on the smooth grid
    REAL(DP), ALLOCATABLE :: d_paw(:,:,:)
    !! D^1_{ij} - \tilde{D}^1_{ij} (Hxc part only)
    REAL(DP), ALLOCATABLE :: d_us(:,:,:,:)
    !! Integral of V_eff and Q_{nm}
    COMPLEX(DP) :: psi(npwx * npol, nbnd)
    COMPLEX(DP) :: v_hxc_psi(npwx * npol, nbnd)
    COMPLEX(DP) :: d_ks(nbnd, nbnd)
    !! Matrix elements in KS basis (pseudo + US/PAW contributions)
    COMPLEX(DP), ALLOCATABLE :: tmp_rot(:,:), tmp_res(:,:)
    COMPLEX(DP), ALLOCATABLE :: d_aux(:,:), d_tot(:,:)

    ! -----------------------------------------------------------------------
    ! Allocate workspace
    ! -----------------------------------------------------------------------
    ALLOCATE(d_us(nhm, nhm, nat, nspin))
    ALLOCATE(d_paw(nhm * (nhm + 1) / 2, nat, nspin))
    ALLOCATE(tmp_rot(nbnd, num_wann))
    ALLOCATE(tmp_res(num_wann, num_wann))
    ALLOCATE(d_aux(nhm, nbnd))
    ALLOCATE(d_tot(nhm, nhm))
    ALLOCATE(v_smooth(dffts%nnr, nspin))

    d_us  = 0.0_DP
    d_paw = 0.0_DP
    weight_q = 1.0_DP / nkstot_eff

    IF (.NOT. ALLOCATED(v%of_r))   CALL errore('v_H_xc_wann', 'potential v not allocated', 1)
    IF (.NOT. ALLOCATED(rho%of_r)) CALL errore('v_H_xc_wann', 'density rho not allocated', 1)
    IF (okpaw .AND. .NOT. ALLOCATED(rho%bec)) &
        CALL errore('v_H_xc_wann', 'PAW enabled but rho%bec is not allocated', 1)
    IF (okpaw .AND. .NOT. okvan) &
        CALL errore('v_H_xc_wann', 'okpaw=.true. but okvan=.false.: missing US Q_ij contribution', 1)

    ! -----------------------------------------------------------------------
    ! Interpolate V_Hxc to the smooth grid if necessary
    ! -----------------------------------------------------------------------
    IF (doublegrid) THEN
      DO is = 1, nspin
        CALL fft_interpolate(dfftp, v%of_r(:, is), dffts, v_smooth(:, is))
      END DO
    ELSE
      v_smooth(:,:) = v%of_r(:,:)
    END IF

    ! CALL set_vrs( vrs, vltot, v%of_r, kedtau, v%kin_r, dfftp%nnr, &
    !                      nspin, doublegrid )

    ! -----------------------------------------------------------------------
    ! Non-local US/PAW contributions
    ! -----------------------------------------------------------------------
    IF (okvan) CALL newq(v%of_r, d_us, .TRUE.)
    IF (okpaw) CALL PAW_potential(rho%bec, d_paw)


    ! -----------------------------------------------------------------------
    ! Loop over k-points: build V_Hxc matrix and rotate to Wannier basis
    ! -----------------------------------------------------------------------
    v_hxc_psi = (0.0D0, 0.0D0)

    DO ik = 1, nks
      npw       = ngk(ik)
      current_k = ik
      current_spin = 1
      IF (lsda) current_spin = isk(ik)
      IF (lsda .AND. current_spin /= spin_component) CYCLE

      global_ik = global_kpoint_index(nkstot, ik)
      ik_eff    = global_ik - (spin_component - 1) * nkstot_eff

      CALL get_buffer(psi, nwordwfc, iuwfc, ik)
        
      ! Local (pseudo) contribution: V_Hxc |psi>
      v_hxc_psi = (0.0D0, 0.0D0)
      CALL vloc_psi_k_acc(npwx * npol, npw, nbnd, psi, v_smooth(:, current_spin), v_hxc_psi)

      ! KS-basis matrix elements: d_ks = <psi | V_Hxc | psi>
      CALL ZGEMM('C', 'N', nbnd, nbnd, npw * npol,   &
                  (1.0D0, 0.0D0), psi, npwx * npol,   &
                  v_hxc_psi, npwx * npol,              &
                  (0.0D0, 0.0D0), d_ks, nbnd)

      CALL mp_sum(d_ks, intra_bgrp_comm)

      WRITE(stdout, *) 'Computed local V_Hxc matrix elements in KS basis for k-point', &
          ik_eff, d_ks(1, 1), d_ks(2, 2)

      ! Add US / PAW non-local contributions
      IF (okvan .OR. okpaw) THEN
        CALL compute_becpsi(npw, igk_k(:, ik), xk(:, ik), psi, becphi)
        CALL add_paw(d_us, d_paw, becphi%k, d_ks, d_aux, d_tot)
      END IF

      WRITE(stdout, *) 'Computed local V_Hxc in KS basis + PAW', d_ks(1, 1), d_ks(2, 2), d_ks(1, 2)

      ! Rotate to Wannier basis: V_wann = U^dag * V_ks * U
      CALL ZGEMM('N', 'N', nbnd, num_wann, nbnd, (1.0D0, 0.0D0), &
                  d_ks, nbnd,                                       &
                  u_total(:,:, ik_eff), nbnd,                       &
                  (0.0D0, 0.0D0), tmp_rot, nbnd)

      CALL ZGEMM('C', 'N', num_wann, num_wann, nbnd, (1.0D0, 0.0D0), &
                  u_total(:,:, ik_eff), nbnd,                           &
                  tmp_rot, nbnd,                                        &
                  (0.0D0, 0.0D0), tmp_res, num_wann)

      WRITE(stdout, *) 'Computed local V_Hxc WF basis for k-point', &
          ik_eff, tmp_res(1, 1), tmp_res(2, 2), tmp_res(1, 2)

      v_hxc = v_hxc + weight_q * tmp_res
    END DO

    CALL mp_sum(v_hxc, inter_pool_comm)

    ! -----------------------------------------------------------------------
    ! Clean up
    ! -----------------------------------------------------------------------
    DEALLOCATE(d_us, d_paw, v_smooth, tmp_rot, tmp_res, d_aux, d_tot)

  END SUBROUTINE v_H_xc_wann


  ! ===========================================================================
  !  US / PAW non-local D-matrix contribution
  ! ===========================================================================

  SUBROUTINE add_paw(d_us, d_paw, becphi, d_ks, d_aux, d_tot)
    !! Adds US/PAW non-local contributions (D_ij terms) to the KS-basis matrix.
    !! See Eq. 47 of Kresse et al., PRB 59, 1758 (1999).

    USE uspp_param,    ONLY : nh, nhm, upf
    USE uspp,          ONLY : okvan, nkb, ijtoh, ofsbeta
    USE ions_base,     ONLY : nat, ityp
    USE wvfct,         ONLY : nbnd
    USE lsda_mod,      ONLY : nspin, current_spin
    USE paw_variables, ONLY : okpaw

    IMPLICIT NONE

    REAL(DP),    INTENT(IN)    :: d_us(:,:,:,:)
    !! Integral of V_eff and Q_{nm}
    REAL(DP),    INTENT(IN)    :: d_paw(:,:,:)
    !! D^1_{ij} - \tilde{D}^1_{ij} (Hxc part only)
    COMPLEX(DP), INTENT(IN)    :: becphi(:,:)
    COMPLEX(DP), INTENT(INOUT) :: d_ks(nbnd, nbnd)
    !! Result matrix in KS basis
    COMPLEX(DP), INTENT(INOUT) :: d_aux(nhm, nbnd)
    !! Workspace for partial multiplication
    COMPLEX(DP), INTENT(INOUT) :: d_tot(nhm, nhm)
    !! Workspace for total D matrix

    INTEGER :: nt, ia, dim_ks, ijh, ih, jh

    dim_ks = nbnd

    DO ia = 1, nat
      nt = ityp(ia)
      IF (.NOT. upf(nt)%tvanp) CYCLE

      ! Build D_tot = D_us + D_paw (symmetric in ih, jh)
      ijh = 0
      DO ih = 1, nh(nt)
        DO jh = ih, nh(nt)
          ijh = ijh + 1
          IF (okpaw) THEN
            d_tot(ih, jh) = d_us(ih, jh, ia, current_spin) + d_paw(ijh, ia, current_spin)
          ELSE
            d_tot(ih, jh) = d_us(ih, jh, ia, current_spin)
          END IF
          d_tot(jh, ih) = d_tot(ih, jh)
        END DO
      END DO

      ! d_ks += <psi|beta> D_tot <beta|psi>
      ! Step 1: d_aux = D_tot * becphi_block
      CALL ZGEMM('N', 'N', nh(nt), dim_ks, nh(nt), (1.0D0, 0.0D0), &
                  d_tot, nhm,                                          &
                  becphi(ofsbeta(ia) + 1, 1), nkb,                     &
                  (0.0D0, 0.0D0), d_aux, nhm)

      ! Step 2: d_ks += becphi_block^H * d_aux
      CALL ZGEMM('C', 'N', dim_ks, dim_ks, nh(nt), (1.0D0, 0.0D0), &
                  becphi(ofsbeta(ia) + 1, 1), nkb,                    &
                  d_aux, nhm,                                          &
                  (1.0D0, 0.0D0), d_ks, dim_ks)
    END DO

  END SUBROUTINE add_paw


  ! ===========================================================================
  !  Output: one-body matrix element file
  ! ===========================================================================

  SUBROUTINE write_one_body(num_bands)
    !! Writes the one-body Hamiltonian and V_Hxc matrix elements to H_one_body.txt.

    USE io_global, ONLY : ionode
    USE scf,       ONLY : vrs, v
    USE fft_base,  ONLY : dfftp

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: num_bands

    INTEGER             :: iun_onebody, i_bnd, j_bnd, ir
    CHARACTER(LEN=1024) :: filename

    IF (.NOT. ionode) RETURN

    filename    = 'H_one_body.txt'
    iun_onebody = 239
    OPEN(iun_onebody, FILE=filename)

    ! --- h_one_body ---
    WRITE(iun_onebody, '(A, I5)') &
        '# One-body matrix elements h_ij, num_bands = ', num_bands
    WRITE(iun_onebody, '(A)') &
        '# i_bnd  j_bnd       Re(h_ij)              Im(h_ij)'

    DO j_bnd = 1, num_bands
      DO i_bnd = 1, num_bands
        WRITE(iun_onebody, '(2I5, 3X, 2ES24.16)') i_bnd, j_bnd, &
            REAL(h_one_body(i_bnd, j_bnd)), AIMAG(h_one_body(i_bnd, j_bnd))
      END DO
    END DO

    ! --- v_hxc ---
    WRITE(iun_onebody, '(A, I5)') &
        '# Hartree + XC potential matrix elements v_hxc_ij, num_bands = ', num_bands
    WRITE(iun_onebody, '(A)') &
        '# i_bnd  j_bnd       Re(v_hxc_ij)          Im(v_hxc_ij)'

    DO j_bnd = 1, num_bands
      DO i_bnd = 1, num_bands
        WRITE(iun_onebody, '(2I5, 3X, 2ES24.16)') i_bnd, j_bnd, &
            REAL(v_hxc(i_bnd, j_bnd)), AIMAG(v_hxc(i_bnd, j_bnd))
      END DO
    END DO

    !Write the hartree and exchange potential in the real space
    WRITE(iun_onebody, '(5X, "Writing hartree and exchange potential in the real space")')
    
    DO ir = 1, dfftp%nr1
      WRITE(iun_onebody, '(5X, I10, 1ES24.16)') ir, v%of_r(ir, 1)
    END DO

    DO ir = 1, dfftp%nr1
      WRITE(iun_onebody, '(5X, I10, 1ES24.16)') ir, vrs(ir, 1)
    END DO
    
    CLOSE(iun_onebody)

  END SUBROUTINE write_one_body

END MODULE one_body_int
