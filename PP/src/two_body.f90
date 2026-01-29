!
! Copyright (C) 2001-2013 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!

PROGRAM two_body
  ! This is the program that calculates the total integral of the two-body system
  ! We calculate it in the WF basis 

  USE kinds,              ONLY : DP
  USE io_global,          ONLY : stdout, ionode, ionode_id
  USE becmod,             ONLY : allocate_bec_type, deallocate_bec_type, bec_type
  USE control_kcw,        ONLY : num_wann, nkstot_eff, nrho, evc0, occ_mat, isq, x_q, iuwfc_wann, &
                                  iuwfc_wann_allk, nqstot, read_unitary_matrix
  USE units_lr,           ONLY : iuwfc
  USE uspp,               ONLY : okvan,nkb
  USE wvfct,              ONLY : nbnd, wg, npwx
  USE noncollin_module,   ONLY : npol
  USE paw_variables,      ONLY : okpaw
  USE io_files,           ONLY : prefix, tmp_dir
  USE buffers,            ONLY : open_buffer, close_buffer
  USE environment,        ONLY : environment_start, environment_end
  USE mp_global,          ONLY : mp_startup
  USE mp_bands,           ONLY : intra_bgrp_comm
  USE mp,                 ONLY : mp_sum
  USE klist,              ONLY : nkstot
  USE fft_base,           ONLY : dfftp,dffts
  USE paw_exx,            ONLY : PAW_init_fock_kernel
  USE lsda_mod,           ONLY : nspin
  USE two_body_int,       ONLY : one_center_int, pw_int, build_rhowann, rhowann, write_coulomb, &
                                 becpsi_init, allocate_bec_var, becpsi, becphi, rho_bec, rho_ks, &
                                 rhowann_opt, allocate_pw_vars, calc_potential_jb, calc_rhog_ia, integrate_pw
  USE one_body_int,      ONLY : compute_one_body_matrix, write_one_body
  
  IMPLICIT NONE
  !TYPE(bec_type) :: becpsi  
  INTEGER :: i_bnd, j_bnd, a_bnd, b_bnd, i_ind, j_ind, a_ind, b_ind
  LOGICAL :: do_band, setup_pw
  LOGICAL :: one_body
  !If true compute also the one-body matrix elements in the wannier basis

  COMPLEX(DP):: one_center_integral(2), pw_integral(2)
  INTEGER, ALLOCATABLE :: band_indexes(:)
  INTEGER :: iq, nqs, num_bands,i
  
  COMPLEX(DP), ALLOCATABLE:: total_integral(:,:,:,:,:), Vintegral(:,:,:,:,:)
  
  setup_pw = .FALSE.
  ! initialise environment
  !
#if defined(__MPI)
  CALL mp_startup ( )
#endif
  !
  CALL environment_start ( 'TWO_BODY_INT' )

  !
  CALL setup_two_body(num_bands, one_body)
  ! read the variables from the input file
  ! and setup all the PW and KCW variables needed for the calculation

  ALLOCATE(band_indexes(num_bands))
  DO i = 1, num_bands
    band_indexes(i) = i
  END DO
  ! TODO: allow this to be specified in the input file

  !non collinear not implemented yet
  nrho = 1
  ALLOCATE(rhowann(dfftp%nnr, num_bands, num_bands, nrho))
  rhowann = CMPLX(0.D0, 0.D0, kind=DP)
  !allocate the rotated density only if needed
  IF (read_unitary_matrix) THEN
    ALLOCATE(rhowann_opt(dfftp%nnr, num_bands, num_bands, nrho))
    rhowann_opt = CMPLX(0.D0, 0.D0, kind=DP)
  END IF
  ALLOCATE(rho_ks(dfftp%nnr, nbnd, nbnd, nrho))
  

  ! Allocate the overlap becpsi
  IF (okpaw .or. okvan) THEN
    ! allocate becpsi,becphi, rho_bec 
    CALL allocate_bec_var (num_bands)
  ENDIF

  CALL allocate_pw_vars()

  IF (okpaw) THEN 
    ! compute the integral of the all-electron wfns = K_ijlk : Eq. 33 Ref. 1 
    CALL PAW_init_fock_kernel() 
  ENDIF 

  ! open streaming output files (only the master will write)
  ! iun_vpw = 237
  ! iun_vtot = 238
  ! IF (ionode) THEN
  !   OPEN (iun_vpw, file = 'Vcoulomb.txt')
  !   OPEN (iun_vtot, file = 'Vcoulomb_PAW.txt')
  ! END IF

  ALLOCATE(total_integral(2,num_bands,num_bands,num_bands,num_bands)) 
  ALLOCATE(Vintegral(2,num_bands,num_bands,num_bands,num_bands))  
  total_integral = CMPLX(0.D0, 0.D0, kind=DP)
  Vintegral = CMPLX(0.D0, 0.D0, kind=DP)
  
  ! Initialize one_center_integral for non-PAW cases safely
  one_center_integral = CMPLX(0.D0, 0.D0, kind=DP)

  nqstot = nkstot_eff
  nqs = nqstot
  

  !for DEBUGGING: create a list of becpsi for all k-points and for k+q 
  ! Printing the rotated becpsi (if NO symmetry involved NO change!)
  ! IF (okpaw .or. okvan) THEN
  !   CALL becpsi_init ()
  ! ENDIF
  
  IF (one_body) THEN
    ! Compute the one-body matrix elements in the Wannier basis
    CALL compute_one_body_matrix(num_bands)
    CALL write_one_body(num_bands)
  END IF


  
  ! loop over the q-points
  DO iq = 1, nqs
    !not sure if these 2 are needed (#TODO try without)
    !CALL kcw_prepare_q ( do_band, setup_pw, iq ) 
    CALL kcw_allocate_q ( ) 
    
    CALL build_rhowann(iq, num_bands)
    !WRITE(stdout,*) 'iq=', iq, 'sum_rhowann=', SUM([(SUM(rhowann(:, i, i, :)), i=1,num_bands)])

     WRITE(stdout, '(5x,A,I4,A,I4)') 'computing 4 indexes integral for q=', iq 
    ! loop over the band indexes 
    ! Reordered loops for performance: b,j first to reuse potential (requires O(N^2) potential calcs vs O(N^4))
    DO b_ind = 1, num_bands
      b_bnd = band_indexes(b_ind)
      DO j_ind = 1, num_bands
        j_bnd = band_indexes(j_ind)
        
        ! Precompute potential for pair (j,b)
        ! This involves FFT and bare_pot kernel application
        CALL calc_potential_jb(iq, j_bnd, b_bnd)

        DO a_ind = 1, num_bands
          a_bnd = band_indexes(a_ind)
          DO i_ind = 1, num_bands
            i_bnd = band_indexes(i_ind)
            
            ! compute the one center integral of the two-body system: Vˆ1_ijab - \tilde{V}ˆ1_ijab
            IF (okpaw) THEN
              CALL one_center_int(iq, i_bnd, j_bnd, a_bnd, b_bnd, num_bands, one_center_integral)
            ENDIF 
            
            ! compute the plane wave integral of the two-body system 
            ! 1. Density for (i,a) - involves FFT
            CALL calc_rhog_ia(i_bnd, a_bnd)
            ! 2. Integrate using precomputed potential
            CALL integrate_pw(num_bands, pw_integral)

             ! compute the total integral of the two-body system by adding the one center and the plane wave integral
            Vintegral(:,i_bnd, j_bnd, a_bnd, b_bnd) = Vintegral(:,i_bnd, j_bnd, a_bnd, b_bnd) + pw_integral(:)
            total_integral (:,i_bnd, j_bnd, a_bnd, b_bnd) = total_integral(:,i_bnd, j_bnd, a_bnd, b_bnd) + pw_integral(:) &
                                                            + one_center_integral(:)
            
          END DO
        END DO
      END DO
    END DO
    CALL kcw_deallocate_q ()
  END DO
 
  
  ! deallocate all
  IF (okpaw .OR. okvan) THEN
    CALL deallocate_bec_type(becpsi)
    CALL deallocate_bec_type(becphi)
  END IF
  DEALLOCATE(rhowann)
  !DEALLOCATE(rho_bec)
  IF (ALLOCATED(rhowann_opt)) DEALLOCATE(rhowann_opt)
  IF (ALLOCATED(rho_bec)) DEALLOCATE(rho_bec)

  CALL write_coulomb(Vintegral, total_integral, num_bands)

  !close all the opened buffers 
  WRITE(stdout,'(/,5X, "INFO: Closing buffers")')
  
  CALL close_buffer  (iuwfc, 'delete')
  CALL close_buffer  (iuwfc_wann_allk,'delete')
  CALL close_buffer  (iuwfc_wann,'delete')


  CALL environment_end ( 'TWO_BODY_INT' )
  !
  CALL stop_pp

END PROGRAM two_body


SUBROUTINE setup_two_body(num_bands, one_body)
  ! This subroutine initializes and read the variables used in the program
  !It also opens the wfn buffer 
  ! It is called at the beginning of the program
  USE kinds,              ONLY : DP
  USE io_global,          ONLY : stdout, ionode, ionode_id
  USE io_files,           ONLY : prefix, tmp_dir
  USE control_flags,      ONLY : iverbosity
  USE mp_global,          ONLY : intra_image_comm
  USE mp_pools,           ONLY : npool, intra_pool_comm
  USE mp,                 ONLY : mp_bcast
  USE control_lr,         ONLY : lrpa
  USE input_parameters,   ONLY : assume_isolated
  USE units_lr,           ONLY : iuwfc
  USE uspp,               ONLY : okvan
  USE paw_variables,      ONLY : okpaw
  USE exx_base,           ONLY : exx_mp_init, exx_grid_init
  USE mp_exx,             ONLY : mp_start_exx
  USE control_kcw         
  USE control_flags,      ONLY : io_level
  USE martyna_tuckerman,  ONLY : do_comp_mt
  USE buffers,            ONLY : open_buffer, close_buffer
  USE klist,              ONLY : nelec, nelup, neldw, nkstot, xk
  USE lsda_mod,           ONLY : nspin, isk, lsda
  USE wvfct,              ONLY : nbnd, npwx
  USE noncollin_module,   ONLY : npol
USE command_line_options, ONLY : nband_, ntg_  

  IMPLICIT NONE 
  
  INTEGER, INTENT(OUT) :: num_bands
  LOGICAL, INTENT(OUT) :: one_body
  CHARACTER(LEN=256), EXTERNAL :: trimcheck
  INTEGER             :: ios, iq,ik 
  CHARACTER (LEN=256) :: outdir
  LOGICAL :: needwf = .TRUE.
  INTEGER   :: lrwfc, iun_qlist
  INTEGER   :: nqs
  LOGICAL   :: exst, exst_mem
  LOGICAL             :: do_comp_mt_kcw


  ! define namelist, which contains the input from file
  NAMELIST / two_body_int / outdir, prefix, num_bands, read_unitary_matrix, &
                            kcw_iverbosity,l_vcut, assume_isolated, spin_component, & 
                            mp1, mp2, mp3, lrpa, io_sp, io_real_space, irr_bz, use_wct, get_coulomb, &
                            one_body

  NAMELIST / wannier /  num_wann_occ, num_wann_emp, have_empty, has_disentangle, &
                            seedname, check_ks, l_unique_manifold
!

  !! outdir          : directory where input, output, temporary files reside 
  !! prefix          : the prefix of files produced by pwscf
  !! read_unitary_matrix  : if true the unitary matrix relating KS to localized orbital is read
  !! kcw_iverbosity  : level of verbosity. Form 0 (only relevant infos) to 2 (almost everything) 
  !! l_vcut          : IF true the Gygi-Baldereschi scheme is used to deal with the q->0 divergence in the Coulomb integrals
  !! assume_isolated : scheme to deal with the long rage of Coulomnb for isolated systems (as in PWscf)
  !! spin_component  : set the spin component we are looking at (same as the one from Wannier90) 
  !! mp*             : Monhkost-Pack grid, need to be consistent with PW and W90
  !! lrpa            : If true the response of the system is evaluated at the RPA level (no xc contribution) 
  !! get_coulomb     : TRUE triggers the calculation of the HXC kernel matrix elements. 
  !! irr_bz          : Use the symmetries to calculate screening coefficients and koopmans hamiltonian
  !! use_wct         : When irr_bz=.true., it allows to check a symmetry is respected upon a translation into a unit cell  with R=/0
  !! io_sp           : write/read wannier orbital densities in single precision to save disk space
  !! io_real_space   : write/read wannier orbital densities in real space (space consuming but more robust when restart)

  !### WANNIER 
  !! seedname        : seedname for the Wannier calculation
  !! num_wann_occ    : number of occupied wannier
  !! num_wann_emp    : number of empty wannier
  !! have_empty      : TRUE if want to compute empty states 
  !! has_disentangle : TRUE if Wannier functions are generated after a disentangle procedure 
  !! l_unique_manifold : TRUE if a unique wannierization was performed for occupied and empty states (use with caution). 
  !! check_ks        : if TRUE a check of the KS hamiltonian build on the Wannier representation is performed (eigenvalues
  !!                   are compared to the original one from PW.
  !

  CALL get_environment_variable( 'ESPRESSO_TMPDIR', outdir )
  IF ( trim( outdir ) == ' ' ) outdir = './'
  prefix              = 'pwscf'
  lrpa                =.FALSE.
  homo_only           =.FALSE.
  read_unitary_matrix =.FALSE.
  kcw_iverbosity       = 1
  spin_component      = 1
  mp1                 = -1
  mp2                 = -1
  mp3                 = -1
  get_coulomb         = .FALSE.
  l_vcut              = .FALSE.
  assume_isolated     = 'none'
  io_sp               = .FALSE.
  io_real_space       = .FALSE.
  irr_bz              = .FALSE.
  use_wct             = .FALSE.
  have_empty          =.FALSE.
  has_disentangle     =.FALSE.
  seedname            = 'wann'
  num_wann_occ        = 0
  num_wann_emp        = 0
  check_ks            = .FALSE.
  l_unique_manifold   = .TRUE.
  one_body            = .TRUE.

  !
  !
  IF ( ionode )  THEN
     !
     CALL input_from_file ( )
     !
     READ (5, two_body_int, iostat = ios)
     !
     tmp_dir = trimcheck (outdir)
     
  ENDIF
  
  CALL mp_bcast (ios, ionode_id, intra_image_comm )
  IF (ios /= 0) CALL errore ('total_integral_paw', 'reading two_body_int namelist', abs (ios) )
  !
  !
  IF (ionode ) READ( 5, WANNIER, IOSTAT = ios )
  CALL mp_bcast(ios, ionode_id, intra_image_comm)
  CALL errore( 'kcw_readin', 'reading WANNIER namelist', ABS( ios ) )

   !
   ! ... Broadcast variables
   !
  CALL mp_bcast( tmp_dir, ionode_id, intra_image_comm )
  CALL mp_bcast( prefix, ionode_id, intra_image_comm )
  CALL mp_bcast( outdir,ionode_id, intra_image_comm )
  CALL mp_bcast( num_bands,ionode_id, intra_image_comm )
  CALL mp_bcast( read_unitary_matrix, ionode_id, intra_image_comm )
  CALL mp_bcast( kcw_iverbosity, ionode_id, intra_image_comm )
  CALL mp_bcast( l_vcut, ionode_id, intra_image_comm )
  CALL mp_bcast( assume_isolated, ionode_id, intra_image_comm )
  CALL mp_bcast( spin_component, ionode_id, intra_image_comm )
  CALL mp_bcast( mp1, ionode_id, intra_image_comm )
  CALL mp_bcast( mp2, ionode_id, intra_image_comm )
  CALL mp_bcast( mp3, ionode_id, intra_image_comm ) 
  CALL mp_bcast( lrpa, ionode_id, intra_image_comm )
  CALL mp_bcast( io_sp, ionode_id, intra_image_comm )
  CALL mp_bcast( io_real_space, ionode_id, intra_image_comm )
  CALL mp_bcast( irr_bz, ionode_id, intra_image_comm )
  CALL mp_bcast( use_wct, ionode_id, intra_image_comm )
  CALL mp_bcast( get_coulomb, ionode_id, intra_image_comm )
  CALL mp_bcast( seedname, ionode_id, intra_image_comm )
  CALL mp_bcast( num_wann_occ, ionode_id, intra_image_comm )
  CALL mp_bcast( num_wann_emp, ionode_id, intra_image_comm )
  CALL mp_bcast( have_empty, ionode_id, intra_image_comm )  
  CALL mp_bcast( has_disentangle, ionode_id, intra_image_comm )
  CALL mp_bcast( l_unique_manifold, ionode_id, intra_image_comm )
  CALL mp_bcast( check_ks, ionode_id, intra_image_comm )
  CALL mp_bcast( one_body, ionode_id, intra_image_comm )
  !

  
  !INTIALIZATION of variables
  ! Reads xml data file produced by pw.x, performs initializations related to the contents of the xml file
  ! If needwf=.true performs wavefunction-related initialization as well
  CALL read_file ( needwf )

  !... Open buffers for the KS and eventualy the minimizing WFCs 
  iuwfc = 20; lrwfc = nbnd * npwx * npol; io_level = 1
  CALL open_buffer (iuwfc, 'wfc', lrwfc, io_level, exst_mem, exst, tmp_dir)
  !
  IF (.NOT.exst.AND..NOT.exst_mem) &
        CALL errore ('kcw_setup', 'file '//trim(prefix)//'.wfc not found', 1)
  !
  if (kcw_iverbosity .gt. 1) &
        WRITE(stdout,'(/,5X, "INFO: Buffer for KS wfcs, OPENED")')
  
  IF (trim( assume_isolated ) == 'mt' .OR. trim( assume_isolated ) == 'm-t' .OR. trim(assume_isolated) == 'martyna-tuckerman' ) THEN 
    do_comp_mt_kcw =.true. 
  ELSE IF ( trim(assume_isolated) == 'none' ) THEN
    do_comp_mt_kcw = .false.
  ELSE 
    CALL errore('kcw_readin', ' "assume isolated" not recognized', 1)
  ENDIF

  IF (do_comp_mt .neqv. do_comp_mt_kcw) THEN 
     WRITE(stdout, '(/, 5X, "WARNING: assume_isolated from input differs from value read from file")')
     WRITE(stdout, '(   5X, "WARNING: Going to overwrite value from file")') 
     do_comp_mt = do_comp_mt_kcw
  ENDIF

  IF (l_vcut .AND. do_comp_mt ) THEN
     CALL infomsg('kcw_readin','WARNING: "l_vcut" set to FALSE since do_comp_mt=.TRUE.')
     l_vcut = .false.
  ENDIF
  
  ! Read the wannier unitary rotation matrix
  IF (read_unitary_matrix) THEN 
    !
    CALL read_wannier ( )
    IF (kcw_iverbosity .gt. 1) WRITE(stdout,'(/,5X, "INFO: Unitary matrix, READ from file")')
    !
  ELSE
    !
    !In this case we use KS states for integrals, unitary rotation matrix is identity
    ! We assume the number of KS states in the nscf calculation is defining the indexes of the integrals 
    num_wann = nbnd
    IF (nbnd /= num_bands) &
      CALL errore('two_body_setup', 'num_bands should be equal to nbnd in nscf', 1)

    num_wann_occ = nint (nelec)/2 ! spin upolarized
    IF (nspin==2) THEN 
      num_wann_occ = nint (nelup) ! Assuming insulating
      IF (spin_component == 2) num_wann_occ = nint (neldw) ! Assuming insulating
    END IF
    
    ! nkstot_eff = nkstot/nspin
    ! ALLOCATE ( unimatrx( num_bands, num_bands, nkstot_eff) )
    ! ALLOCATE (unimatrx_opt(num_bands,num_bands,nkstot_eff))
    ! !
    ! unimatrx = CMPLX(1.D0, 0.D0, kind=DP)
    ! unimatrx_opt = CMPLX(1.D0, 0.D0, kind=DP)
    !
  ENDIF

  num_wann = nbnd
  ! ... Open a new buffer to store the KS states in the WANNIER gauge
  !
  iuwfc_wann = 21
  io_level = 1
  lrwfc = num_wann * npwx * npol
  CALL open_buffer ( iuwfc_wann, 'wfc_wann', lrwfc, io_level, exst )
  if (kcw_iverbosity .gt. 1) WRITE(stdout,'(/,5X, "INFO: Buffer for WFs, OPENED")')
  !
  ! ... Open an other buffer for the KS states in the WANNIER gauge which contains
  !     all the k points (not just the one in this pool). This is needed for each k-point 
  !     to have access to all the other k-points. MEMORY INTENSE
  !
  iuwfc_wann_allk = 210
  io_level = 1
  lrwfc = num_wann * npwx * npol
  CALL open_buffer ( iuwfc_wann_allk, 'wfc_wann_allk', lrwfc, io_level, exst )
  !
  if (kcw_iverbosity .gt. 1) WRITE(stdout,'(/,5X, "INFO: Buffer for WFs ALL-k, OPENED")')
  ! ... Rotate the KS state to the localized gauge nd save on a buffer
  
  ALLOCATE ( occ_mat (num_wann, num_wann, nkstot) )
  ! needed for not crashing KCW, but not used
  occ_mat= 0.0_DP

  ALLOCATE (evc0(npwx*npol, num_wann) )
  
  IF (nspin == 4) THEN
    ! Non collinear case not implemented yet
    CALL errore('output_two_body', 'non-collinear not implemented &
          for coulomb matrix elements.', 1)
    !nkstot_eff = nkstot
  ELSE
      nkstot_eff = nkstot/nspin
  ENDIF
  
  nqs = nkstot_eff
  
  iun_qlist = 127
  tmp_dir_kcw= TRIM (tmp_dir) // 'kcw' //'/'

  !OPEN (iun_qlist, file = TRIM(tmp_dir_kcw)//'qlist.txt')

  ALLOCATE (x_q (3, nqs), isq(nqs) )

  iq=1
  IF (ionode) THEN 
     !WRITE(iun_qlist,'(i5)') nkstot_eff
     DO ik = 1, nkstot
       IF (lsda .AND. isk(ik) /= spin_component) CYCLE
       !WRITE(iun_qlist, '(3f12.8)') xk(:,ik)
       x_q(:,iq) = xk(:,ik)  
       isq(iq) = isk(ik) 
       iq = iq + 1
     ENDDO 
  ENDIF

  CALL mp_bcast (x_q, ionode_id, intra_image_comm)
  CALL mp_bcast (isq, ionode_id, intra_image_comm)

  IF (okvan .or. okpaw) THEN 
  ! initialize grid for k+q in becpsi
  ! Not needed !!!! use the kcw grid 
    CALL mp_start_exx ( nband_, ntg_, intra_pool_comm )
    CALL exx_grid_init()
    CALL exx_mp_init()
    !CALL exx_div_check()
  ENDIF
  !
  !CALL rotate_ks () 
      
END SUBROUTINE setup_two_body
